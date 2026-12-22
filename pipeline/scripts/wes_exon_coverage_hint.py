#!/usr/bin/env python3
"""WES 候选基因外显子覆盖提示（只产生未确认的筛查线索）。

这不是 CNV caller，也不输出“CNV 阴性”。典型单个家系 WES 没有同批次 PoN：
本工具只在一个候选基因内部比较外显子覆盖，找连续多外显子的低/高覆盖，
写 `screen_positive_unconfirmed` 候选，随后仍必须过 cnv_evidence_gate.py
并由 CMA/CNV-seq/MLPA/qPCR 正交确认。

两个子命令：
  prepare  从 ANNOVAR refGene 注释选候选基因的外显子，写 mosdepth --by BED
  scan     读取各样本 mosdepth .regions.bed.gz，输出 exon metrics、gene summary
           和可交给 cnv_evidence_gate.py 的 wes_cnv_candidates.tsv
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path


class HintError(ValueError):
    """输入不满足覆盖提示的契约。"""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    prep = sub.add_parser("prepare", help="从 refGene 选候选基因外显子并写 4 列 BED")
    prep.add_argument("--refgene", required=True, type=Path)
    genes = prep.add_mutually_exclusive_group(required=True)
    genes.add_argument("--genes", help="逗号分隔的候选基因，如 GENE_A,GENE_B")
    genes.add_argument("--genes-file", type=Path, help="每行一个候选基因；# 开头忽略")
    prep.add_argument("--out-bed", required=True, type=Path)
    prep.add_argument("--metadata-out", type=Path)

    scan = sub.add_parser("scan", help="分析各样本的候选基因外显子 mosdepth coverage")
    scan.add_argument("--case-id", required=True)
    scan.add_argument("--family-mode", required=True, choices=("trio", "quad", "singleton"))
    scan.add_argument("--coverage-dir", required=True, type=Path,
                      help="目录中放 <样本ID>.regions.bed.gz 或 .regions.bed")
    scan.add_argument("--proband", required=True, help="先证者样本 ID")
    scan.add_argument("--mother")
    scan.add_argument("--father")
    scan.add_argument("--sibling", help="仅 Quad 的第二子代样本 ID")
    scan.add_argument("--exon-metadata", type=Path,
                      help="prepare --metadata-out 生成的文件；用于带出 transcript")
    scan.add_argument("--outdir", required=True, type=Path)
    scan.add_argument("--screen-low", type=float, default=0.65,
                      help="未校准筛查参数；仅为找连续低覆盖，不是临床 cutoff")
    scan.add_argument("--screen-high", type=float, default=1.35,
                      help="未校准筛查参数；仅为找连续高覆盖，不是临床 cutoff")
    scan.add_argument("--min-exons", type=int, default=2,
                      help="至少多少个连续外显子同向达阈值才给候选（默认 2）")
    scan.add_argument("--min-exon-mean-depth", type=float, default=20.0,
                      help="低于此均值的外显子视为不可评估（默认 20）")
    scan.add_argument("--min-exon-length", type=int, default=20,
                      help="短于此长度的外显子视为不可评估（默认 20 bp）")
    return parser.parse_args(argv)


def _chrom_key(chrom: str) -> tuple[int, str, int, str]:
    raw = chrom[3:] if chrom.lower().startswith("chr") else chrom
    if raw.isdigit():
        return (0, "", int(raw), chrom)
    return (1, raw.upper(), 0, chrom)


def _is_autosome(chrom: str) -> bool:
    raw = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return raw.isdigit() and 1 <= int(raw) <= 22


def _read_genes(args: argparse.Namespace) -> list[str]:
    if args.genes:
        raw = [x.strip() for x in args.genes.split(",")]
    else:
        raw = []
        for line in args.genes_file.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s and not s.startswith("#"):
                raw.append(s.split("\t")[0].strip())
    genes = sorted({g.upper() for g in raw if g})
    if not genes:
        raise HintError("候选基因清单为空。")
    return genes


def _read_refgene(path: Path) -> list[dict]:
    """Read ANNOVAR refGeneWithVer.txt (16-column refGene-like TSV, no header)."""
    selected: dict[str, dict] = {}
    for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 16:
            raise HintError(f"refGene 第 {line_no} 行不足 16 列: {path}")
        try:
            tx_start, tx_end = int(f[4]), int(f[5])
            cds_start, cds_end = int(f[6]), int(f[7])
            n_exon = int(f[8])
            starts = [int(x) for x in f[9].rstrip(",").split(",") if x]
            ends = [int(x) for x in f[10].rstrip(",").split(",") if x]
        except ValueError as exc:
            raise HintError(f"refGene 第 {line_no} 行数值解析失败: {path}") from exc
        if len(starts) != n_exon or len(ends) != n_exon:
            raise HintError(f"refGene 第 {line_no} 行 exonCount 与坐标数组长度不符")
        if tx_end <= tx_start or cds_end < cds_start:
            raise HintError(f"refGene 第 {line_no} 行 tx/cds 坐标非法")
        if any(e <= s for s, e in zip(starts, ends)):
            raise HintError(f"refGene 第 {line_no} 行有 end <= start 的外显子")
        gene = f[12].strip().upper()
        if not gene:
            continue
        rec = {
            "gene": gene, "transcript": f[1].strip(), "chrom": f[2].strip(),
            "tx_start": tx_start, "tx_end": tx_end,
            "cds_len": max(0, cds_end - cds_start),
            "exon_count": n_exon, "starts": starts, "ends": ends,
            "total_exon_len": sum(e - s for s, e in zip(starts, ends)),
        }
        prev = selected.get(gene)
        # 每个基因取 CDS 最长、再取外显子总长最长、再取外显子数最多的转录本。
        score = (rec["cds_len"], rec["total_exon_len"], rec["exon_count"], rec["transcript"])
        if prev is None or score > prev[0]:
            selected[gene] = (score, rec)
    return [x[1] for x in selected.values()]


def prepare_bed(args: argparse.Namespace) -> int:
    if not args.refgene.is_file():
        raise HintError(f"找不到 refGene 注释: {args.refgene}")
    wanted = set(_read_genes(args))
    all_records = _read_refgene(args.refgene)
    chosen = [r for r in all_records if r["gene"] in wanted]
    missing = sorted(wanted - {r["gene"] for r in chosen})
    if missing:
        raise HintError("refGene 中找不到候选基因: " + ", ".join(missing))

    bed_lines: list[str] = []
    meta_rows: list[dict[str, str]] = []
    for rec in sorted(chosen, key=lambda r: r["gene"]):
        merged: list[list[int]] = []
        for s, e in sorted(zip(rec["starts"], rec["ends"])):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        gene, chrom, tx = rec["gene"], rec["chrom"], rec["transcript"]
        for idx, (s, e) in enumerate(merged, 1):
            exon_id = f"E{idx:03d}"
            region = f"{gene}|{exon_id}"
            bed_lines.append(f"{chrom}\t{s}\t{e}\t{region}")
            meta_rows.append({
                "region_id": region, "gene": gene, "transcript": tx,
                "chrom": chrom, "start": str(s), "end": str(e),
                "exon_number": str(idx), "exon_length": str(e - s),
            })
    if not bed_lines:
        raise HintError("没有可写的候选基因外显子。")

    args.out_bed.parent.mkdir(parents=True, exist_ok=True)
    args.out_bed.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
    meta_out = args.metadata_out or args.out_bed.with_name(args.out_bed.name + ".metadata.tsv")
    with meta_out.open("w", encoding="utf-8", newline="") as handle:
        fields = ["region_id", "gene", "transcript", "chrom", "start", "end", "exon_number", "exon_length"]
        wr = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(meta_rows)
    print(f"[wes-hint] prepare: {len(chosen)} genes, {len(bed_lines)} exon regions -> {args.out_bed}", file=sys.stderr)
    print(f"[wes-hint] metadata -> {meta_out}", file=sys.stderr)
    return 0


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.name.endswith(".gz") else path.open("r", encoding="utf-8")


def _read_regions(path: Path) -> dict[str, dict]:
    if not path.is_file():
        raise HintError(f"找不到覆盖率文件: {path}")
    out: dict[str, dict] = {}
    with _open_text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                raise HintError(
                    f"{path.name}:{line_no}: 应为 mosdepth 5 列 (chrom start end region mean)；"
                    "需用 prepare 生成的 4 列 BED 作为 --by。"
                )
            chrom, s, e, region, depth = f[0], f[1], f[2], f[3], f[4]
            if region in out:
                raise HintError(f"{path.name}:{line_no}: region 重复: {region}")
            try:
                start, end, mean = int(s), int(e), float(depth)
            except ValueError as exc:
                raise HintError(f"{path.name}:{line_no}: region 坐标/深度非数值") from exc
            if start < 0 or end <= start or mean < 0:
                raise HintError(f"{path.name}:{line_no}: region 坐标/深度非法")
            out[region] = {
                "chrom": chrom, "start": start, "end": end,
                "region": region, "mean_depth": mean,
            }
    if not out:
        raise HintError(f"覆盖率文件无 region 记录: {path}")
    return out


def _find_coverage(coverage_dir: Path, sample_id: str) -> Path:
    for name in (f"{sample_id}.regions.bed.gz", f"{sample_id}.regions.bed"):
        p = coverage_dir / name
        if p.is_file():
            return p
    raise HintError(f"{coverage_dir} 下找不到 {sample_id}.regions.bed[.gz]")


def _find_runs(rows: list[dict], direction: str, min_exons: int) -> list[list[dict]]:
    runs: list[list[dict]] = []
    cur: list[dict] = []
    for r in sorted(rows, key=lambda x: (x["start"], x["end"])):
        if r["callable"] and r["direction"] == direction:
            cur.append(r)
        else:
            if len(cur) >= min_exons:
                runs.append(cur)
            cur = []
    if len(cur) >= min_exons:
        runs.append(cur)
    return runs


def _block_ratio(rows: list[dict], exon_ids: set[str]) -> float | None:
    vals = [r["normalized_ratio"] for r in rows if r["region"] in exon_ids and r["callable"]]
    return statistics.median(vals) if vals else None


def scan(args: argparse.Namespace) -> int:
    roles: dict[str, str] = {"proband": args.proband}
    if args.family_mode == "trio":
        if not (args.mother and args.father) or args.sibling:
            raise HintError("trio 需要 --proband --mother --father，且不要给 --sibling。")
        roles.update({"mother": args.mother, "father": args.father})
    elif args.family_mode == "quad":
        if not (args.mother and args.father and args.sibling):
            raise HintError("quad 需要 --proband --mother --father --sibling。")
        roles.update({"mother": args.mother, "father": args.father, "sibling": args.sibling})
    else:
        if args.mother or args.father or args.sibling:
            raise HintError("singleton 只允许 --proband；父母/ sib 槽位不能有样本。")
    if len(set(roles.values())) != len(roles):
        raise HintError("不同角色的样本 ID 不能相同。")
    if args.min_exons < 1:
        raise HintError("--min-exons 必须 ≥1。")
    if not (0 < args.screen_low < 1 < args.screen_high):
        raise HintError("--screen-low/--screen-high 必须满足 0 < low < 1 < high。")
    if args.min_exon_mean_depth < 0 or args.min_exon_length < 1:
        raise HintError("覆盖/长度阈值非法。")

    coverage_by_role: dict[str, dict[str, dict]] = {}
    for role, sid in roles.items():
        coverage_by_role[role] = _read_regions(_find_coverage(args.coverage_dir, sid))
    region_sets = {role: set(v) for role, v in coverage_by_role.items()}
    expected = set(next(iter(coverage_by_role.values())))
    if any(rs != expected for rs in region_sets.values()):
        raise HintError("各样本的 region 集合不一致；不能把不同 BED/mosdepth 输出混在一起。")
    if any("|" not in r for r in expected):
        raise HintError("region 名不是 prepare 约定的 GENE|E### 形式。")

    meta: dict[str, dict] = {}
    if args.exon_metadata:
        with args.exon_metadata.open("r", encoding="utf-8", newline="") as handle:
            meta = {r["region_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
        if set(meta) != expected:
            raise HintError("--exon-metadata 的 region 与覆盖率文件不一致。")

    sample_base: dict[str, float] = {}
    for role, regions in coverage_by_role.items():
        auto_depths = [
            r["mean_depth"] for r in regions.values()
            if _is_autosome(r["chrom"]) and r["end"] - r["start"] >= args.min_exon_length
        ]
        if not auto_depths:
            raise HintError(f"{role} 没有可用的常染色体候选外显子用于内部归一化。")
        med = statistics.median(auto_depths)
        if med <= 0:
            raise HintError(f"{role} 的常染色体外显子中位深度 <= 0，无法归一化。")
        sample_base[role] = med

    metrics: list[dict] = []
    by_sample_gene: dict[str, dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    for role, regions in coverage_by_role.items():
        for region, rec in regions.items():
            chrom, start, end = rec["chrom"], rec["start"], rec["end"]
            region_auto = _is_autosome(chrom)
            length_ok = end - start >= args.min_exon_length
            depth_ok = rec["mean_depth"] >= args.min_exon_mean_depth
            callable_ = bool(region_auto and length_ok and depth_ok)
            ratio = rec["mean_depth"] / sample_base[role]
            gene, exon_id = region.rsplit("|", 1)
            direction = ""
            if callable_ and ratio <= args.screen_low:
                direction = "low"
            elif callable_ and ratio >= args.screen_high:
                direction = "high"
            mr = meta.get(region, {})
            row = {
                "sample_role": role, "sample_id": roles[role], "region": region,
                "gene": gene, "exon_id": exon_id, "transcript": mr.get("transcript", ""),
                "chrom": chrom, "start": str(start), "end": str(end),
                "exon_length": str(end - start), "mean_depth": f"{rec['mean_depth']:.4f}",
                "normalized_ratio": f"{ratio:.4f}", "callable": "true" if callable_ else "false",
                "direction": direction,
            }
            metrics.append(row)
            by_sample_gene[role][gene].append({**row, "start": start, "end": end,
                                                "normalized_ratio": ratio, "callable": callable_,
                                                "direction": direction, "mean_depth": rec["mean_depth"]})

    candidates: list[dict] = []
    gene_summary: list[dict] = []
    all_proband = by_sample_gene["proband"]
    for gene in sorted(all_proband):
        prows = all_proband[gene]
        callable_n = sum(1 for r in prows if r["callable"])
        auto_n = sum(1 for r in prows if _is_autosome(r["chrom"]))
        if auto_n == 0:
            status, reason = "not_callable", "sex_or_nonautosomal_not_evaluated"
        elif callable_n < args.min_exons:
            status, reason = "not_callable", "insufficient_callable_exons"
        else:
            status, reason = "no_screen_signal_under_limitations", "no_consecutive_threshold_exceedance"

        for direction, cnv_type in (("low", "DEL"), ("high", "DUP")):
            for block in _find_runs(prows, direction, args.min_exons):
                ids = {r["region"] for r in block}
                starts = [r["start"] for r in block]
                ends = [r["end"] for r in block]
                ratios = [r["normalized_ratio"] for r in block]
                fam_parts = []
                for role in roles:
                    val = _block_ratio(by_sample_gene[role].get(gene, []), ids)
                    if val is None:
                        fam_parts.append(f"{role}=not_callable")
                    elif direction == "low":
                        fam_parts.append(f"{role}={'same_direction' if val <= args.screen_low else 'not_seen'}")
                    else:
                        fam_parts.append(f"{role}={'same_direction' if val >= args.screen_high else 'not_seen'}")
                candidates.append({
                    "cnv_id": "",  # filled after deterministic sort
                    "case_id": args.case_id, "family_mode": args.family_mode,
                    "assay": "WES", "genome_build": "GRCh38",
                    "chrom": sorted({r["chrom"] for r in block})[0],
                    "start": str(min(starts)), "end": str(max(ends)),
                    "cnv_type": cnv_type, "genes": gene,
                    "evidence_status": "screen_positive_unconfirmed",
                    "confirmation_method": "", "confirmation_evidence": "",
                    "source_tool": "wes_exon_coverage_hint.py",
                    "transcript": block[0]["transcript"],
                    "exon_names": ",".join(r["region"] for r in block),
                    "exon_count": str(len(block)),
                    "median_ratio": f"{statistics.median(ratios):.4f}",
                    "min_ratio": f"{min(ratios):.4f}", "max_ratio": f"{max(ratios):.4f}",
                    "family_observation": "; ".join(fam_parts),
                    "screen_heuristic": (
                        f"continuous_{direction};low={args.screen_low};high={args.screen_high};"
                        "uncalibrated;not_clinical"
                    ),
                })
                status, reason = "screen_positive_unconfirmed", f"{cnv_type}_block_meets_screening_heuristic"
        gene_summary.append({
            "gene": gene, "transcript": prows[0]["transcript"],
            "chrom": prows[0]["chrom"], "start": str(min(r["start"] for r in prows)),
            "end": str(max(r["end"] for r in prows)), "exons_total": str(len(prows)),
            "exons_callable_proband": str(callable_n),
            "screen_status": status, "reason": reason,
        })

    candidates.sort(key=lambda r: (r["genes"], r["cnv_type"], int(r["start"]), int(r["end"])))
    for i, r in enumerate(candidates, 1):
        r["cnv_id"] = f"WES_HINT_{i:04d}"

    args.outdir.mkdir(parents=True, exist_ok=True)
    metric_fields = [
        "sample_role", "sample_id", "region", "gene", "exon_id", "transcript",
        "chrom", "start", "end", "exon_length", "mean_depth", "normalized_ratio",
        "callable", "direction",
    ]
    with (args.outdir / "wes_exon_metrics.tsv").open("w", encoding="utf-8", newline="") as h:
        wr = csv.DictWriter(h, fieldnames=metric_fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(metrics)

    summary_fields = [
        "gene", "transcript", "chrom", "start", "end", "exons_total",
        "exons_callable_proband", "screen_status", "reason",
    ]
    with (args.outdir / "wes_gene_summary.tsv").open("w", encoding="utf-8", newline="") as h:
        wr = csv.DictWriter(h, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(gene_summary)

    gate_fields = [
        "cnv_id", "case_id", "family_mode", "assay", "genome_build", "chrom", "start",
        "end", "cnv_type", "genes", "evidence_status", "confirmation_method",
        "confirmation_evidence", "source_tool", "transcript", "exon_names", "exon_count",
        "median_ratio", "min_ratio", "max_ratio", "family_observation", "screen_heuristic",
    ]
    with (args.outdir / "wes_cnv_candidates.tsv").open("w", encoding="utf-8", newline="") as h:
        wr = csv.DictWriter(h, fieldnames=gate_fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(candidates)

    status_counts = defaultdict(int)
    for r in gene_summary:
        status_counts[r["screen_status"]] += 1
    summary = {
        "schema_version": "1.0",
        "tool": "wes_exon_coverage_hint.py",
        "case_id": args.case_id, "family_mode": args.family_mode, "assay": "WES",
        "genome_build": "GRCh38", "samples": roles,
        "parameters": {
            "screen_low": args.screen_low, "screen_high": args.screen_high,
            "min_exons": args.min_exons, "min_exon_mean_depth": args.min_exon_mean_depth,
            "min_exon_length": args.min_exon_length,
            "sex_or_nonautosomal_evaluated": False,
        },
        "counts": {
            "genes_total": len(gene_summary),
            "candidate_blocks": len(candidates),
            **{k: status_counts.get(k, 0) for k in
               ("screen_positive_unconfirmed", "no_screen_signal_under_limitations", "not_callable")},
        },
        "threshold_warning": "screen_low/screen_high 是未校准的筛查参数，不是临床 cutoff",
        "limitations": [
            "no same-batch normal control / PoN; sample-internal normalization only",
            "single-exon events below min_exons are not called screen-positive",
            "sex/nonautosomal chromosomes are not evaluated",
            "coverage is exon mean depth; breadth/GC/mappability/pseudogene artifacts not fully assessed",
            "every screen_positive_unconfirmed requires orthogonal confirmation before ACMG/clinical use",
        ],
    }
    (args.outdir / "wes_hint_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        f"[wes-hint] {len(gene_summary)} genes；候选块 {len(candidates)}；"
        f"no_screen {status_counts.get('no_screen_signal_under_limitations', 0)}；"
        f"not_callable {status_counts.get('not_callable', 0)}。所有候选为 screen_positive_unconfirmed。"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        if args.command == "prepare":
            return prepare_bed(args)
        return scan(args)
    except HintError as exc:
        print(f"❌ [wes-hint] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
