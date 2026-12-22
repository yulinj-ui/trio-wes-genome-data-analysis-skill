#!/usr/bin/env python3
"""CNV 证据状态门控（临床辅助定位）。

输入：$RESULTDIR/cnv/cnv_candidates.tsv
输出：
  cnv_gate_results.tsv          每行加上 gate_decision/gate_reason
  cnv_confirmed_for_acmg.tsv    仅 confirmed_by_orthogonal，可交给 CNV 五段式评级
  cnv_professional_pending.tsv  仅 screen_positive_unconfirmed，只可在专业版列为待验证候选
  cnv_gate_summary.json        计数与 policy，不含病例明细

这个脚本不产生 CNV 信号、不计算剂量评分，也不替代 CMA/CNV-seq/MLPA/qPCR。
没有同批次正常对照的 WES 深度筛查只可输出 screen_positive_unconfirmed；
它绝不能凭一个 ratio 阈值进入正式 ACMG/CNV 判读。
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


EXPECTED_COLUMNS = [
    "cnv_id",
    "case_id",
    "family_mode",
    "assay",
    "genome_build",
    "chrom",
    "start",
    "end",
    "cnv_type",
    "genes",
    "evidence_status",
    "confirmation_method",
    "confirmation_evidence",
    "source_tool",
]

FAMILY_MODES = {"trio", "quad", "singleton"}
ASSAYS = {"WES", "WGS"}
CNV_TYPES = {"DEL", "DUP"}

STATUS_TO_DECISION = {
    "confirmed_by_orthogonal": "acmg_handoff_confirmed",
    "screen_positive_unconfirmed": "professional_pending_confirmation_only",
    "not_callable": "not_callable_do_not_report_as_negative",
    "no_screen_signal_under_limitations": "limited_no_screen_signal_not_negative",
    "refuted_by_orthogonal": "excluded_by_orthogonal_validation",
}

STATUS_DEFINITIONS = {
    "confirmed_by_orthogonal": "有正交方法确认的 CNV；才可进入正式 CNV 评分。",
    "screen_positive_unconfirmed": "WES/WGS 筛查有信号但还没有正交确认；仅专业版待验证候选。",
    "not_callable": "目标区域覆盖/可比对性不足，不能评估；不能写成阴性。",
    "no_screen_signal_under_limitations": "在限定条件下没有筛出信号；不能写成无 CNV 或已排除。",
    "refuted_by_orthogonal": "曾被筛查提示、正交方法未确认；保留否定记录，不进入正式评分。",
}

REQUIRED_NONEMPTY = [
    "cnv_id",
    "case_id",
    "family_mode",
    "assay",
    "genome_build",
    "chrom",
    "start",
    "end",
    "cnv_type",
    "genes",
    "evidence_status",
    "source_tool",
]


class GateError(ValueError):
    """输入表不可用于门控。"""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Gate CNV evidence for clinical auxiliary reporting.")
    parser.add_argument("--input", required=True, type=Path, help="cnv_candidates.tsv")
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory under $RESULTDIR/cnv")
    return parser.parse_args(argv)


def load_rows(path: Path) -> tuple[list[str], list[tuple[int, dict[str, str]]]]:
    if not path.is_file():
        raise GateError(f"找不到输入文件: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise GateError("输入表没有 header。")
        fieldnames = [name.strip() if name else "" for name in reader.fieldnames]
        missing = [name for name in EXPECTED_COLUMNS if name not in fieldnames]
        if missing:
            raise GateError(f"输入表缺必需列: {', '.join(missing)}")

        rows: list[tuple[int, dict[str, str]]] = []
        for raw in reader:
            if None in raw:
                raise GateError(f"第 {reader.line_num} 行有额外未命名字段（疑似多按了 Tab）。")
            if not any((value or "").strip() for value in raw.values()):
                continue
            clean = {name: (raw.get(name) or "").strip() for name in fieldnames}
            rows.append((reader.line_num, clean))
    return fieldnames, rows


def validate_rows(rows: list[tuple[int, dict[str, str]]]) -> list[dict[str, str]]:
    errors: list[str] = []
    seen_ids: set[str] = set()
    case_ids: set[str] = set()
    family_modes: set[str] = set()
    clean_rows: list[dict[str, str]] = []

    for line_no, row in rows:
        for field in REQUIRED_NONEMPTY:
            if not row.get(field, ""):
                errors.append(f"第 {line_no} 行: {field} 为空")

        cnv_id = row.get("cnv_id", "")
        if cnv_id:
            if cnv_id in seen_ids:
                errors.append(f"第 {line_no} 行: cnv_id 重复: {cnv_id}")
            seen_ids.add(cnv_id)
        if row.get("case_id"):
            case_ids.add(row["case_id"])
        if row.get("family_mode"):
            family_modes.add(row["family_mode"])

        if row.get("family_mode") and row["family_mode"] not in FAMILY_MODES:
            errors.append(f"第 {line_no} 行: family_mode 非法: {row['family_mode']}")
        if row.get("assay") and row["assay"] not in ASSAYS:
            errors.append(f"第 {line_no} 行: assay 应为 WES/WGS: {row['assay']}")
        if row.get("genome_build") and row["genome_build"] != "GRCh38":
            errors.append(f"第 {line_no} 行: genome_build 必须为 GRCh38，实际 {row['genome_build']}")
        if row.get("cnv_type") and row["cnv_type"] not in CNV_TYPES:
            errors.append(f"第 {line_no} 行: 本门控只接受 CNV 类型 DEL/DUP，实际 {row['cnv_type']}")

        start, end = row.get("start", ""), row.get("end", "")
        try:
            start_i, end_i = int(start), int(end)
            if start_i <= 0 or end_i < start_i:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(f"第 {line_no} 行: start/end 必须是正整数且 end >= start，实际 {start}/{end}")

        status = row.get("evidence_status", "")
        if status and status not in STATUS_TO_DECISION:
            errors.append(f"第 {line_no} 行: evidence_status 未定义: {status}")
        if status == "confirmed_by_orthogonal":
            if not row.get("confirmation_method"):
                errors.append(f"第 {line_no} 行: confirmed_by_orthogonal 必须写 confirmation_method")
            if not row.get("confirmation_evidence"):
                errors.append(f"第 {line_no} 行: confirmed_by_orthogonal 必须写 confirmation_evidence")

        clean_rows.append(dict(row))

    if len(case_ids) > 1:
        errors.append(f"同一张 CNV 表混了多个 case_id: {sorted(case_ids)}")
    if len(family_modes) > 1:
        errors.append(f"同一张 CNV 表混了多个 family_mode: {sorted(family_modes)}")

    if errors:
        raise GateError("输入表校验失败:\n- " + "\n- ".join(errors))
    return clean_rows


def add_gate_fields(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    out["gate_decision"] = STATUS_TO_DECISION[row["evidence_status"]]
    out["gate_reason"] = STATUS_DEFINITIONS[row["evidence_status"]]
    return out


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(input_path: Path, outdir: Path) -> int:
    fieldnames, raw_rows = load_rows(input_path)
    rows = validate_rows(raw_rows)
    outdir.mkdir(parents=True, exist_ok=True)

    output_fields = fieldnames + ["gate_decision", "gate_reason"]
    gated = [add_gate_fields(row) for row in rows]
    confirmed = [row for row in gated if row["gate_decision"] == "acmg_handoff_confirmed"]
    pending = [
        row
        for row in gated
        if row["gate_decision"] == "professional_pending_confirmation_only"
    ]
    excluded_by_validation = [
        row for row in gated if row["gate_decision"] == "excluded_by_orthogonal_validation"
    ]

    write_tsv(outdir / "cnv_gate_results.tsv", output_fields, gated)
    write_tsv(outdir / "cnv_confirmed_for_acmg.tsv", output_fields, confirmed)
    write_tsv(outdir / "cnv_professional_pending.tsv", output_fields, pending)
    write_tsv(outdir / "cnv_excluded_by_validation.tsv", output_fields, excluded_by_validation)

    status_counts = Counter(row["evidence_status"] for row in rows)
    decision_counts = Counter(row["gate_decision"] for row in gated)
    summary = {
        "schema_version": "1.0",
        "scope": "clinical_auxiliary_cnv_evidence_gate",
        "input": str(input_path),
        "row_count": len(rows),
        "evidence_status_definitions": STATUS_DEFINITIONS,
        "status_counts": {key: status_counts.get(key, 0) for key in STATUS_DEFINITIONS},
        "gate_decision_counts": {key: decision_counts.get(key, 0) for key in STATUS_TO_DECISION.values()},
        "acmg_handoff_rows": len(confirmed),
        "professional_pending_rows": len(pending),
        "excluded_by_orthogonal_rows": len(excluded_by_validation),
        "policy": {
            "acmg_handoff_allowed": "confirmed_by_orthogonal only",
            "unconfirmed_professional_report": "pending candidate only; no ACMG CNV classification",
            "patient_report": "do not present unconfirmed screen signal as diagnosis; wait for orthogonal confirmation",
            "negative_wording": "no_screen_signal_under_limitations/not_callable must not be written as CNV excluded",
            "alpha_genome": "not part of the clinical reporting evidence chain (research-only if ever enabled)",
        },
    }
    (outdir / "cnv_gate_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    print(
        f"[cnv-gate] {len(rows)} 行；可进入正式 ACMG/CNV 判读 {len(confirmed)} 行；"
        f"仅专业版待验证 {len(pending)} 行；已排除 {len(excluded_by_validation)} 行。"
    )
    if not confirmed:
        print("[cnv-gate] 没有 confirmed_by_orthogonal 的 CNV；不得启动正式 CNV 五段式评分。", file=sys.stderr)
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        return run(args.input, args.outdir)
    except GateError as exc:
        print(f"❌ [cnv-gate] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
