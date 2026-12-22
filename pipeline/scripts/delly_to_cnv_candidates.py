#!/usr/bin/env python3
"""Convert filtered Delly BCF/query output to human-review candidate tables.

These rows are discovery prompts only: evidence_status is ALWAYS
screen_positive_unconfirmed, never orthogonal-confirmed. DEL/DUP rows are written
in the CNV gate input contract; other SV types stay in the SV review table and
must not be sent to the CNV five-tier scorer.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


QUERY_FORMAT = "%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%QUAL\t%FILTER[\t%GT]\n"
SOURCES = ("delly_sr", "delly_cnv")

CNV_FIELDS = [
    "cnv_id", "case_id", "family_mode", "assay", "genome_build", "chrom", "start",
    "end", "cnv_type", "genes", "evidence_status", "confirmation_method",
    "confirmation_evidence", "source_tool", "qual", "filter", "carriers", "genotypes",
]
SV_FIELDS = [
    "sv_id", "case_id", "family_mode", "assay", "chrom", "start", "end", "svtype",
    "qual", "filter", "carriers", "genotypes", "genes", "source_tool",
]


class ConvertError(ValueError):
    """Delly output does not meet the conversion contract."""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case-id", required=True)
    p.add_argument("--family-mode", required=True, choices=("trio", "quad", "singleton"))
    p.add_argument("--input", action="append", required=True, metavar="SOURCE=PATH",
                   help="可重复；SOURCE 为 delly_sr 或 delly_cnv")
    p.add_argument("--refgene", type=Path, help="ANNOVAR hg38_refGeneWithVer.txt，用于基因重叠")
    p.add_argument("--outdir", required=True, type=Path)
    return p.parse_args(argv)


def _is_autosome(chrom: str) -> bool:
    raw = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return raw.isdigit() and 1 <= int(raw) <= 22


def _bcftools_query(args: list[str]) -> str:
    proc = subprocess.run(["bcftools", *args], capture_output=True, text=True, encoding="utf-8", check=False)
    if proc.returncode != 0:
        raise ConvertError(f"bcftools {' '.join(args[:3])} 失败: {proc.stderr.strip()}")
    return proc.stdout


def _load_genes(path: Path | None) -> dict[str, list[tuple[int, int, str]]]:
    if path is None:
        return {}
    if not path.is_file():
        raise ConvertError(f"找不到 refGene: {path}")
    spans: dict[tuple[str, str], list[int]] = {}
    for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 16:
            raise ConvertError(f"refGene 第 {line_no} 行不足 16 列")
        try:
            start, end = int(f[4]), int(f[5])
        except ValueError as exc:
            raise ConvertError(f"refGene 第 {line_no} 行坐标非整数") from exc
        gene = f[12].strip()
        chrom = f[2].strip()
        if not gene or not chrom:
            continue
        key = (chrom, gene)
        if key not in spans:
            spans[key] = [start, end]
        else:
            spans[key][0] = min(spans[key][0], start)
            spans[key][1] = max(spans[key][1], end)
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for (chrom, gene), (start, end) in spans.items():
        by_chr[chrom].append((start, end, gene))
    for vals in by_chr.values():
        vals.sort()
    return by_chr


def _genes_overlapping(by_chr: dict[str, list[tuple[int, int, str]]], chrom: str,
                       start: int, end: int) -> str:
    if not by_chr:
        return "UNANNOTATED"
    hits = sorted({g for s, e, g in by_chr.get(chrom, []) if s <= end and e >= start})
    return ",".join(hits) if hits else "INTERGENIC"


def _is_carrier(gt: str) -> bool:
    if not gt or gt in (".", "./.", ".|."):
        return False
    return any(a not in ("0", ".") for a in gt.replace("|", "/").split("/"))


def _parse_inputs(raw: list[str]) -> list[tuple[str, Path]]:
    parsed: list[tuple[str, Path]] = []
    for item in raw:
        source, sep, path = item.partition("=")
        if not sep or source not in SOURCES or not path:
            raise ConvertError(f"--input 必须是 source=path，source∈{SOURCES}: {item}")
        p = Path(path)
        if not p.is_file():
            raise ConvertError(f"找不到 Delly 结果文件: {p}")
        parsed.append((source, p))
    return parsed


def convert(args: argparse.Namespace) -> int:
    inputs = _parse_inputs(args.input)
    gene_index = _load_genes(args.refgene)
    counts: Counter[str] = Counter()
    sv_rows: list[dict[str, str]] = []
    cnv_rows: list[dict[str, str]] = []

    for source, path in inputs:
        sample_text = _bcftools_query(["query", "-l", str(path)])
        samples = [x for x in sample_text.splitlines() if x]
        if not samples:
            raise ConvertError(f"{path} 没有样本列（bcftools query -l 为空）")
        raw = _bcftools_query(["query", "-f", QUERY_FORMAT, str(path)])
        for line_no, line in enumerate(raw.splitlines(), 1):
            if not line.strip():
                continue
            f = line.split("\t")
            expected = 6 + len(samples)
            if len(f) != expected:
                raise ConvertError(f"{path.name}:{line_no}: 应为 {expected} 列，实际 {len(f)}")
            chrom, pos_s, end_s, svtype, qual, filt = f[:6]
            gts = f[6:]
            try:
                pos, end = int(pos_s), int(end_s if end_s not in ("", ".") else pos_s)
            except ValueError as exc:
                raise ConvertError(f"{path.name}:{line_no}: POS/END 非整数") from exc
            if pos <= 0 or end < pos:
                raise ConvertError(f"{path.name}:{line_no}: 坐标非法 {pos}/{end}")
            if filt != "PASS":
                counts["skipped_non_pass"] += 1
                continue
            carriers = [samples[i] for i, gt in enumerate(gts) if _is_carrier(gt)]
            counts["records_pass"] += 1
            if not carriers:
                counts["skipped_no_alt_carrier"] += 1
                continue

            genes = _genes_overlapping(gene_index, chrom, pos, end)
            genotype_text = ";".join(f"{sid}={gt}" for sid, gt in zip(samples, gts))
            row_sv = {
                "case_id": args.case_id, "family_mode": args.family_mode,
                "assay": "WGS", "chrom": chrom, "start": str(pos), "end": str(end),
                "svtype": svtype, "qual": qual, "filter": filt,
                "carriers": ",".join(carriers), "genotypes": genotype_text,
                "genes": genes, "source_tool": source,
            }
            sv_rows.append(row_sv)
            if source == "delly_cnv" and not _is_autosome(chrom):
                counts["skipped_cnv_non_autosomal"] += 1
                continue
            if svtype not in ("DEL", "DUP") or not _is_autosome(chrom):
                counts["skipped_not_cnv_or_non_autosomal"] += 1
                continue
            cnv_rows.append({
                "cnv_id": "", "case_id": args.case_id, "family_mode": args.family_mode,
                "assay": "WGS", "genome_build": "GRCh38", "chrom": chrom,
                "start": str(pos), "end": str(end), "cnv_type": svtype, "genes": genes,
                "evidence_status": "screen_positive_unconfirmed",
                "confirmation_method": "", "confirmation_evidence": "",
                "source_tool": source, "qual": qual, "filter": filt,
                "carriers": ",".join(carriers), "genotypes": genotype_text,
            })

    sv_rows.sort(key=lambda r: (r["chrom"], int(r["start"]), r["svtype"], r["source_tool"]))
    cnv_rows.sort(key=lambda r: (r["chrom"], int(r["start"]), r["cnv_type"], r["source_tool"]))
    for i, r in enumerate(sv_rows, 1):
        r["sv_id"] = f"WGS_DELLY_SV_{i:04d}"
    for i, r in enumerate(cnv_rows, 1):
        r["cnv_id"] = f"WGS_DELLY_CNV_{i:04d}"

    args.outdir.mkdir(parents=True, exist_ok=True)
    with (args.outdir / "wgs_delly_sv_candidates.tsv").open("w", encoding="utf-8", newline="") as h:
        wr = csv.DictWriter(h, fieldnames=SV_FIELDS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(sv_rows)
    with (args.outdir / "wgs_delly_cnv_candidates.tsv").open("w", encoding="utf-8", newline="") as h:
        wr = csv.DictWriter(h, fieldnames=CNV_FIELDS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(cnv_rows)

    summary = {
        "schema_version": "1.0",
        "tool": "delly_to_cnv_candidates.py",
        "case_id": args.case_id, "family_mode": args.family_mode, "assay": "WGS",
        "inputs": [{"source": s, "path": str(p)} for s, p in inputs],
        "counts": {
            "records_pass": counts["records_pass"],
            "sv_candidates": len(sv_rows),
            "cnv_candidates_screen_unconfirmed": len(cnv_rows),
            "skipped_non_pass": counts["skipped_non_pass"],
            "skipped_no_alt_carrier": counts["skipped_no_alt_carrier"],
            "skipped_not_cnv_or_non_autosomal": counts["skipped_not_cnv_or_non_autosomal"] + counts["skipped_cnv_non_autosomal"],
        },
        "policy": {
            "evidence_status": "all CNV rows are screen_positive_unconfirmed; never confirmed_by_orthogonal",
            "acmg_gate": "must pass cnv_evidence_gate.py; only orthogonal confirmation may produce confirmed_by_orthogonal",
            "sex_chromosomes": "excluded from Delly CNV candidate table in this version; requires sex-aware follow-up",
            "gene_annotation": str(args.refgene) if args.refgene else "UNANNOTATED/none supplied",
        },
    }
    (args.outdir / "wgs_delly_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"[delly-to-candidates] SV {len(sv_rows)} 行；CNV gate 待验证 {len(cnv_rows)} 行（均未确认）。")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        return convert(args)
    except ConvertError as exc:
        print(f"❌ [delly-to-candidates] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
