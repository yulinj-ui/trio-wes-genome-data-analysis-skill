#!/usr/bin/env python3
"""Contract tests for the clinical-auxiliary CNV evidence gate."""

from __future__ import annotations

import csv
import json
import subprocess
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "pipeline" / "scripts" / "cnv_evidence_gate.py"

COLUMNS = [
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
EXTRA_COLUMNS = ["depth_ratio", "zscore"]


def row(**overrides: str) -> dict[str, str]:
    base = {
        "cnv_id": "CNV-001",
        "case_id": "SYNTH_CASE",
        "family_mode": "trio",
        "assay": "WES",
        "genome_build": "GRCh38",
        "chrom": "chr7",
        "start": "1000",
        "end": "2000",
        "cnv_type": "DEL",
        "genes": "GENE_A",
        "evidence_status": "screen_positive_unconfirmed",
        "confirmation_method": "",
        "confirmation_evidence": "",
        "source_tool": "mosdepth",
        "depth_ratio": "0.42",
        "zscore": "-3.5",
    }
    base.update(overrides)
    return base


class CnvEvidenceGateTests(unittest.TestCase):
    maxDiff = None

    def setUp(self) -> None:
        td = tempfile.TemporaryDirectory(prefix="dsh_cnv_gate_")
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)
        self.input = self.root / "cnv_candidates.tsv"
        self.outdir = self.root / "out"

    def write_rows(self, rows: list[dict[str, str]], columns: list[str] | None = None) -> None:
        columns = columns or (COLUMNS + EXTRA_COLUMNS)
        with self.input.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore"
            )
            writer.writeheader()
            writer.writerows(rows)

    def run_gate(self) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["python3", str(SCRIPT), "--input", str(self.input), "--outdir", str(self.outdir)],
            cwd=self.root,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            timeout=30,
            check=False,
        )

    def read_tsv(self, name: str) -> list[dict[str, str]]:
        with (self.outdir / name).open("r", encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_only_confirmed_goes_to_acmg_and_extra_metrics_are_preserved(self) -> None:
        self.write_rows(
            [
                row(
                    cnv_id="CNV-CONFIRMED",
                    evidence_status="confirmed_by_orthogonal",
                    confirmation_method="MLPA",
                    confirmation_evidence="deidentified_lab_report_007; probe set P123",
                ),
                row(
                    cnv_id="CNV-SCREEN",
                    genes="GENE_A,GENE_B",
                    evidence_status="screen_positive_unconfirmed",
                ),
                row(
                    cnv_id="CNV-NOCALL",
                    genes="GENE_C",
                    evidence_status="not_callable",
                    depth_ratio="NA",
                    zscore="NA",
                ),
                row(
                    cnv_id="CNV-NOSIGNAL",
                    genes=".",
                    evidence_status="no_screen_signal_under_limitations",
                ),
                row(
                    cnv_id="CNV-REFUTED",
                    evidence_status="refuted_by_orthogonal",
                    confirmation_method="qPCR",
                    confirmation_evidence="negative orthogonal result; deidentified only",
                ),
            ]
        )
        proc = self.run_gate()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("正式 ACMG/CNV 判读 1 行", proc.stdout)

        confirmed = self.read_tsv("cnv_confirmed_for_acmg.tsv")
        pending = self.read_tsv("cnv_professional_pending.tsv")
        excluded = self.read_tsv("cnv_excluded_by_validation.tsv")
        all_rows = self.read_tsv("cnv_gate_results.tsv")
        self.assertEqual([r["cnv_id"] for r in confirmed], ["CNV-CONFIRMED"])
        self.assertEqual([r["cnv_id"] for r in pending], ["CNV-SCREEN"])
        self.assertEqual([r["cnv_id"] for r in excluded], ["CNV-REFUTED"])
        self.assertEqual(len(all_rows), 5)
        self.assertEqual(all_rows[0]["depth_ratio"], "0.42")
        self.assertEqual(all_rows[0]["gate_decision"], "acmg_handoff_confirmed")
        self.assertNotIn("CNV-SCREEN", {r["cnv_id"] for r in confirmed})
        self.assertNotIn("CNV-NOCALL", {r["cnv_id"] for r in confirmed})
        self.assertNotIn("CNV-NOSIGNAL", {r["cnv_id"] for r in confirmed})
        self.assertEqual(
            set(r["gate_decision"] for r in all_rows),
            {
                "acmg_handoff_confirmed",
                "professional_pending_confirmation_only",
                "not_callable_do_not_report_as_negative",
                "limited_no_screen_signal_not_negative",
                "excluded_by_orthogonal_validation",
            },
        )

        summary = json.loads((self.outdir / "cnv_gate_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["row_count"], 5)
        self.assertEqual(summary["acmg_handoff_rows"], 1)
        self.assertEqual(summary["professional_pending_rows"], 1)
        self.assertEqual(summary["excluded_by_orthogonal_rows"], 1)
        self.assertEqual(
            summary["policy"]["alpha_genome"],
            "not part of the clinical reporting evidence chain (research-only if ever enabled)",
        )

    def test_confirmed_requires_orthogonal_method_and_evidence(self) -> None:
        for missing_field in ("confirmation_method", "confirmation_evidence"):
            with self.subTest(missing_field=missing_field):
                self.setUp()
                confirmed = row(
                    evidence_status="confirmed_by_orthogonal",
                    confirmation_method="CMA",
                    confirmation_evidence="orthogonal_report_ref",
                )
                confirmed[missing_field] = ""
                self.write_rows([confirmed])
                proc = self.run_gate()
                self.assertEqual(proc.returncode, 2)
                self.assertIn(missing_field, proc.stderr)
                self.assertFalse(self.outdir.exists())

    def test_screen_only_is_valid_but_never_handoff(self) -> None:
        self.write_rows(
            [
                row(
                    family_mode="singleton",
                    assay="WES",
                    evidence_status="screen_positive_unconfirmed",
                    genes="GENE_A,GENE_B",
                )
            ]
        )
        proc = self.run_gate()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("没有 confirmed_by_orthogonal", proc.stderr)
        self.assertEqual(len(self.read_tsv("cnv_confirmed_for_acmg.tsv")), 0)
        self.assertEqual(len(self.read_tsv("cnv_professional_pending.tsv")), 1)

    def test_invalid_status_coordinates_build_or_mode_are_rejected(self) -> None:
        cases = [
            ({"evidence_status": "wes_cnv_positive"}, "evidence_status 未定义"),
            ({"start": "9000", "end": "8000"}, "end >= start"),
            ({"genome_build": "GRCh37"}, "genome_build 必须为 GRCh38"),
            ({"family_mode": "duo"}, "family_mode 非法"),
            ({"cnv_type": "BND"}, "只接受 CNV 类型 DEL/DUP"),
        ]
        for overrides, expected in cases:
            with self.subTest(overrides=overrides):
                self.setUp()
                self.write_rows([row(**overrides)])
                proc = self.run_gate()
                self.assertEqual(proc.returncode, 2)
                self.assertIn(expected, proc.stderr)

    def test_duplicate_id_or_mixed_case_is_rejected(self) -> None:
        self.write_rows([row(cnv_id="DUP"), row(cnv_id="DUP")])
        proc = self.run_gate()
        self.assertEqual(proc.returncode, 2)
        self.assertIn("cnv_id 重复", proc.stderr)

        self.setUp()
        self.write_rows([row(cnv_id="A", case_id="CASE_A"), row(cnv_id="B", case_id="CASE_B")])
        proc = self.run_gate()
        self.assertEqual(proc.returncode, 2)
        self.assertIn("混了多个 case_id", proc.stderr)

    def test_missing_required_column_is_rejected(self) -> None:
        self.write_rows([row()], columns=[c for c in COLUMNS if c != "evidence_status"])
        proc = self.run_gate()
        self.assertEqual(proc.returncode, 2)
        self.assertIn("evidence_status", proc.stderr)


if __name__ == "__main__":
    unittest.main()
