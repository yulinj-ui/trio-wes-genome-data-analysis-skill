#!/usr/bin/env python3
"""Contract tests for the WES candidate-gene exon coverage hint."""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "pipeline" / "scripts"
HINT = SCRIPTS / "wes_exon_coverage_hint.py"
GATE = SCRIPTS / "cnv_evidence_gate.py"


def refgene_line(*, name: str, gene: str, chrom: str, exons: list[tuple[int, int]],
                 cds: tuple[int, int]) -> str:
    starts = ",".join(str(s) for s, _ in exons) + ","
    ends = ",".join(str(e) for _, e in exons) + ","
    fields = [
        "0", name, chrom, "+", str(exons[0][0]), str(exons[-1][1]),
        str(cds[0]), str(cds[1]), str(len(exons)), starts, ends, "0", gene,
        "cmpl", "cmpl", ",".join(["-1"] * len(exons)),
    ]
    return "\t".join(fields)


class WesExonCoverageHintTests(unittest.TestCase):
    maxDiff = None

    def setUp(self) -> None:
        td = tempfile.TemporaryDirectory(prefix="dsh_wes_hint_")
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)

    def run_py(self, script: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["python3", str(script), *args],
            cwd=self.root, capture_output=True, encoding="utf-8", errors="replace",
            timeout=60, check=False,
        )

    def test_prepare_selects_longest_cds_transcript_and_writes_bed(self) -> None:
        annotation = self.root / "refgene.txt"
        annotation.write_text(
            "\n".join([
                refgene_line(name="NM_SHORT", gene="GENE_A", chrom="chr1",
                             exons=[(100, 200)], cds=(100, 200)),
                refgene_line(name="NM_LONG", gene="GENE_A", chrom="chr1",
                             exons=[(100, 200), (300, 400), (500, 600)], cds=(100, 600)),
                refgene_line(name="NM_B", gene="GENE_B", chrom="chr2",
                             exons=[(1000, 1100), (1200, 1300)], cds=(1000, 1300)),
            ]) + "\n",
            encoding="utf-8",
        )
        bed = self.root / "targets.bed"
        meta = self.root / "targets.meta.tsv"
        proc = self.run_py(HINT, [
            "prepare", "--refgene", str(annotation), "--genes", "GENE_A,GENE_B",
            "--out-bed", str(bed), "--metadata-out", str(meta),
        ])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        bed_rows = [line.split("\t") for line in bed.read_text(encoding="utf-8").splitlines()]
        self.assertEqual(bed_rows[0], ["chr1", "100", "200", "GENE_A|E001"])
        self.assertEqual(bed_rows[1], ["chr1", "300", "400", "GENE_A|E002"])
        self.assertEqual(bed_rows[2], ["chr1", "500", "600", "GENE_A|E003"])
        self.assertEqual(len(bed_rows), 5)
        with meta.open("r", encoding="utf-8", newline="") as h:
            metarows = list(csv.DictReader(h, delimiter="\t"))
        self.assertEqual(metarows[0]["transcript"], "NM_LONG")
        self.assertEqual(metarows[-1]["gene"], "GENE_B")

        missing = self.run_py(HINT, [
            "prepare", "--refgene", str(annotation), "--genes", "NOT_IN_REFGENE",
            "--out-bed", str(self.root / "missing.bed"),
        ])
        self.assertEqual(missing.returncode, 2)
        self.assertIn("找不到候选基因", missing.stderr)

    GENE_DEFS = {
        "GENE_DEL": ("chr1", [(1000 + i * 200, 1100 + i * 200) for i in range(4)]),
        "GENE_DUP": ("chr2", [(1000 + i * 200, 1100 + i * 200) for i in range(4)]),
        "GENE_NORMAL": ("chr3", [(1000 + i * 200, 1100 + i * 200) for i in range(4)]),
        "GENE_NOCALL": ("chr4", [(1000 + i * 200, 1100 + i * 200) for i in range(3)]),
        "GENE_SINGLE": ("chr5", [(1000 + i * 200, 1100 + i * 200) for i in range(3)]),
    }

    def write_coverage_fixture(self, family_mode: str) -> tuple[Path, Path]:
        roles = {"proband": "P1_PROBAND"}
        if family_mode in ("trio", "quad"):
            roles.update({"mother": "P2_MOTHER", "father": "P3_FATHER"})
        if family_mode == "quad":
            roles["sibling"] = "P4_SIBLING"
        covdir = self.root / "coverage"
        covdir.mkdir()
        for role, sid in roles.items():
            rows: list[list[str]] = []
            for gene, (chrom, exons) in self.GENE_DEFS.items():
                for idx, (start, end) in enumerate(exons, 1):
                    depth = 100.0
                    if gene == "GENE_DEL" and idx in (1, 2):
                        depth = 20.0
                        if role in ("father", "sibling"):
                            depth = 100.0
                    elif gene == "GENE_DUP" and idx in (2, 3):
                        depth = 200.0
                    elif gene == "GENE_NOCALL":
                        depth = 1.0
                    elif gene == "GENE_SINGLE" and idx == 1:
                        depth = 30.0
                    rows.append([chrom, str(start), str(end), f"{gene}|E{idx:03d}", str(depth)])
            path = covdir / f"{sid}.regions.bed.gz"
            with gzip.open(path, "wt", encoding="utf-8") as h:
                for r in rows:
                    h.write("\t".join(r) + "\n")
        meta = self.root / "meta.tsv"
        with meta.open("w", encoding="utf-8", newline="") as h:
            fields = ["region_id", "gene", "transcript", "chrom", "start", "end", "exon_number", "exon_length"]
            w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for gene, (chrom, exons) in self.GENE_DEFS.items():
                for idx, (start, end) in enumerate(exons, 1):
                    w.writerow({"region_id": f"{gene}|E{idx:03d}", "gene": gene,
                                "transcript": f"TX_{gene}", "chrom": chrom, "start": str(start),
                                "end": str(end), "exon_number": str(idx),
                                "exon_length": str(end - start)})
        return covdir, meta

    def scan_args(self, family_mode: str, covdir: Path, meta: Path, outdir: Path) -> list[str]:
        args = [
            "scan", "--case-id", "SYNTH_CASE", "--family-mode", family_mode,
            "--coverage-dir", str(covdir), "--proband", "P1_PROBAND",
            "--exon-metadata", str(meta), "--outdir", str(outdir),
        ]
        if family_mode in ("trio", "quad"):
            args += ["--mother", "P2_MOTHER", "--father", "P3_FATHER"]
        if family_mode == "quad":
            args += ["--sibling", "P4_SIBLING"]
        return args

    def read_tsv(self, path: Path) -> list[dict[str, str]]:
        with path.open("r", encoding="utf-8", newline="") as h:
            return list(csv.DictReader(h, delimiter="\t"))

    def test_trio_scan_finds_del_and_dup_but_marks_them_unconfirmed(self) -> None:
        covdir, meta = self.write_coverage_fixture("trio")
        outdir = self.root / "hint_out"
        proc = self.run_py(HINT, self.scan_args("trio", covdir, meta, outdir))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        candidates = self.read_tsv(outdir / "wes_cnv_candidates.tsv")
        self.assertEqual({(r["genes"], r["cnv_type"]) for r in candidates},
                         {("GENE_DEL", "DEL"), ("GENE_DUP", "DUP")})
        self.assertTrue(all(r["evidence_status"] == "screen_positive_unconfirmed" for r in candidates))
        self.assertTrue(all(r["confirmation_method"] == "" for r in candidates))
        summary = self.read_tsv(outdir / "wes_gene_summary.tsv")
        status = {r["gene"]: r["screen_status"] for r in summary}
        self.assertEqual(status["GENE_DEL"], "screen_positive_unconfirmed")
        self.assertEqual(status["GENE_DUP"], "screen_positive_unconfirmed")
        self.assertEqual(status["GENE_NORMAL"], "no_screen_signal_under_limitations")
        self.assertEqual(status["GENE_NOCALL"], "not_callable")
        self.assertEqual(status["GENE_SINGLE"], "no_screen_signal_under_limitations")
        del_row = next(r for r in candidates if r["genes"] == "GENE_DEL")
        self.assertEqual(del_row["exon_names"], "GENE_DEL|E001,GENE_DEL|E002")
        self.assertEqual(del_row["family_observation"],
                         "proband=same_direction; mother=same_direction; father=not_seen")
        self.assertEqual(del_row["transcript"], "TX_GENE_DEL")
        self.assertIn("uncalibrated;not_clinical", del_row["screen_heuristic"])

        gate_out = self.root / "gate"
        g = self.run_py(GATE, ["--input", str(outdir / "wes_cnv_candidates.tsv"), "--outdir", str(gate_out)])
        self.assertEqual(g.returncode, 0, g.stderr)
        self.assertEqual(len(self.read_tsv(gate_out / "cnv_confirmed_for_acmg.tsv")), 0)
        self.assertEqual(len(self.read_tsv(gate_out / "cnv_professional_pending.tsv")), 2)

    def test_singleton_scan_has_no_parental_observation(self) -> None:
        covdir, meta = self.write_coverage_fixture("singleton")
        outdir = self.root / "hint_singleton"
        proc = self.run_py(HINT, self.scan_args("singleton", covdir, meta, outdir))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = self.read_tsv(outdir / "wes_cnv_candidates.tsv")
        self.assertEqual(len(rows), 2)
        self.assertTrue(all("proband=same_direction" in r["family_observation"] for r in rows))
        self.assertTrue(all("mother" not in r["family_observation"] for r in rows))
        s = json.loads((outdir / "wes_hint_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(s["samples"], {"proband": "P1_PROBAND"})
        self.assertFalse(s["parameters"]["sex_or_nonautosomal_evaluated"])

    def test_quad_scan_includes_sibling_without_treating_depth_as_confirmation(self) -> None:
        covdir, meta = self.write_coverage_fixture("quad")
        outdir = self.root / "hint_quad"
        proc = self.run_py(HINT, self.scan_args("quad", covdir, meta, outdir))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = self.read_tsv(outdir / "wes_cnv_candidates.tsv")
        self.assertEqual(len(rows), 2)
        del_row = next(r for r in rows if r["genes"] == "GENE_DEL")
        self.assertEqual(
            del_row["family_observation"],
            "proband=same_direction; mother=same_direction; father=not_seen; sibling=not_seen",
        )
        self.assertTrue(all(r["evidence_status"] == "screen_positive_unconfirmed" for r in rows))

    def test_scan_rejects_missing_parent_for_trio_and_extra_parent_for_singleton(self) -> None:
        covdir, meta = self.write_coverage_fixture("singleton")
        bad_trio = self.run_py(HINT, [
            "scan", "--case-id", "C", "--family-mode", "trio", "--coverage-dir", str(covdir),
            "--proband", "P1_PROBAND", "--outdir", str(self.root / "bad_trio"),
        ])
        self.assertEqual(bad_trio.returncode, 2)
        self.assertIn("trio 需要", bad_trio.stderr)

        bad_singleton = self.run_py(HINT, [
            "scan", "--case-id", "C", "--family-mode", "singleton", "--coverage-dir", str(covdir),
            "--proband", "P1_PROBAND", "--mother", "P2_MOTHER", "--outdir", str(self.root / "bad_single"),
        ])
        self.assertEqual(bad_singleton.returncode, 2)
        self.assertIn("singleton 只允许", bad_singleton.stderr)
if __name__ == "__main__":
    unittest.main()
