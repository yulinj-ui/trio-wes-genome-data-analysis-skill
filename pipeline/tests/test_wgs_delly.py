#!/usr/bin/env python3
"""Contract tests for Delly conversion and the WGS Delly wrapper."""

from __future__ import annotations

import csv
import json
import os
import shlex
import shutil
import subprocess
import tempfile
import textwrap
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "pipeline" / "scripts"
CONVERT = SCRIPTS / "delly_to_cnv_candidates.py"
WRAPPER = SCRIPTS / "wgs_delly_wrapper.sh"


def refgene_line(gene: str, chrom: str, start: int, end: int) -> str:
    return "\t".join([
        "0", "NM_TEST", chrom, "+", str(start), str(end), str(start), str(end), "1",
        f"{start},", f"{end},", "0", gene, "cmpl", "cmpl", "-1",
    ])


class WgsDellyTests(unittest.TestCase):
    maxDiff = None

    def setUp(self) -> None:
        td = tempfile.TemporaryDirectory(prefix="dsh_wgs_delly_")
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)
        self.bin_dir = self.root / "bin"
        self.bin_dir.mkdir()
        self.bcftools_log = self.root / "bcftools_args.jsonl"
        self._write_fake_bcftools()

    def _write_fake_bcftools(self) -> None:
        p = self.bin_dir / "bcftools"
        p.write_text(textwrap.dedent("""\
            #!/usr/bin/env python3
            import json, os, sys
            from pathlib import Path
            args = sys.argv[1:]
            log = os.environ.get("BCFTOOLS_TEST_LOG")
            if log:
                with open(log, "a", encoding="utf-8") as h:
                    h.write(json.dumps(args) + "\\n")
            if args and args[0] == "query" and args[-1].endswith(".bcf"):
                p = Path(args[-1])
                if "-l" in args:
                    sys.stdout.write((p.with_name(p.name + ".samples")).read_text(encoding="utf-8"))
                    raise SystemExit(0)
                if "-f" in args:
                    sys.stdout.write((p.with_name(p.name + ".events")).read_text(encoding="utf-8"))
                    raise SystemExit(0)
            print(f"unexpected fake bcftools call: {args}", file=sys.stderr)
            raise SystemExit(2)
        """), encoding="utf-8")
        p.chmod(0o755)

    def make_bcf(self, name: str, samples: list[str], events: list[list[str]]) -> Path:
        p = self.root / name
        p.write_bytes(b"not a real BCF; fake bcftools reads sidecars\n")
        p.with_name(p.name + ".samples").write_text("\n".join(samples) + "\n", encoding="utf-8")
        p.with_name(p.name + ".events").write_text(
            "".join("\t".join(row) + "\n" for row in events), encoding="utf-8"
        )
        return p

    def run_converter(self, args: list[str]) -> subprocess.CompletedProcess[str]:
        env = os.environ.copy()
        env["PATH"] = str(self.bin_dir) + os.pathsep + env.get("PATH", "")
        env["BCFTOOLS_TEST_LOG"] = str(self.bcftools_log)
        return subprocess.run(
            ["python3", str(CONVERT), *args], cwd=self.root, env=env,
            capture_output=True, encoding="utf-8", errors="replace", timeout=60, check=False,
        )

    def read_tsv(self, path: Path) -> list[dict[str, str]]:
        with path.open("r", encoding="utf-8", newline="") as h:
            return list(csv.DictReader(h, delimiter="\t"))

    def test_converter_keeps_delly_rows_unconfirmed_and_gates_only_del_dup(self) -> None:
        refgene = self.root / "refgene.txt"
        refgene.write_text("\n".join([
            refgene_line("GENE1", "chr1", 500, 2500),
            refgene_line("GENE2", "chr2", 500, 2500),
            refgene_line("GENE4", "chr4", 500, 2500),
            refgene_line("GENE5", "chr5", 500, 5500),
        ]) + "\n", encoding="utf-8")
        sr = self.make_bcf("sr.bcf", ["SR_P1", "SR_P2", "SR_P3"], [
            ["chr1", "1000", "2000", "DEL", "50", "PASS", "0/1", "0/0", "0/0"],
            ["chr1", "3000", "4000", "INS", "50", "PASS", "0/0", "0/1", "0/0"],
            ["chr2", "1000", "2000", "DUP", "50", "PASS", "0/0", "0/1", "0/0"],
            ["chrX", "100", "200", "DEL", "50", "PASS", "0/1", "0/0", "0/0"],
            ["chr3", "100", "200", "INV", "30", "PASS", "0/1", "0/0", "0/0"],
            ["chr1", "5000", "6000", "DEL", "30", "LowQual", "0/1", "0/0", "0/0"],
            ["chr1", "7000", "8000", "DEL", "30", "PASS", "0/0", "0/0", "./."],
        ])
        cnv = self.make_bcf("P1.bcf", ["CNV_P1"], [
            ["chr4", "1000", "2000", "DEL", "45", "PASS", "0/1"],
            ["chr5", "3000", "5000", "DUP", "55", "PASS", "1/1"],
            ["chrX", "1000", "2000", "DUP", "55", "PASS", "0/1"],
            ["chr6", "1000", "2000", "DUP", "55", "PASS", "0/0"],
        ])
        outdir = self.root / "out"
        proc = self.run_converter([
            "--case-id", "SYNTH_WGS", "--family-mode", "trio", "--refgene", str(refgene),
            "--outdir", str(outdir),
            "--input", f"delly_sr={sr}", "--input", f"delly_cnv={cnv}",
        ])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        sv = self.read_tsv(outdir / "wgs_delly_sv_candidates.tsv")
        cnv_rows = self.read_tsv(outdir / "wgs_delly_cnv_candidates.tsv")
        self.assertEqual(len(sv), 8)
        self.assertEqual(len(cnv_rows), 4)
        self.assertEqual(
            [(r["source_tool"], r["cnv_type"], r["chrom"]) for r in cnv_rows],
            [("delly_sr", "DEL", "chr1"), ("delly_sr", "DUP", "chr2"),
             ("delly_cnv", "DEL", "chr4"), ("delly_cnv", "DUP", "chr5")],
        )
        self.assertTrue(all(r["evidence_status"] == "screen_positive_unconfirmed" for r in cnv_rows))
        self.assertTrue(all(r["confirmation_method"] == "" for r in cnv_rows))
        self.assertTrue(all(r["confirmation_evidence"] == "" for r in cnv_rows))
        self.assertEqual(len({r["cnv_id"] for r in cnv_rows}), 4)
        self.assertEqual(cnv_rows[0]["genes"], "GENE1")
        intergenic = next(r for r in sv if r["svtype"] == "INS")
        self.assertEqual(intergenic["genes"], "INTERGENIC")
        self.assertEqual(next(r for r in cnv_rows if r["source_tool"] == "delly_cnv"
                              and r["cnv_type"] == "DUP")["carriers"], "CNV_P1")
        summary = json.loads((outdir / "wgs_delly_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["counts"]["sv_candidates"], 8)
        self.assertEqual(summary["counts"]["cnv_candidates_screen_unconfirmed"], 4)
        self.assertEqual(summary["counts"]["records_pass"], 10)
        self.assertEqual(summary["counts"]["skipped_non_pass"], 1)
        self.assertEqual(summary["counts"]["skipped_no_alt_carrier"], 2)
        self.assertEqual(summary["counts"]["skipped_not_cnv_or_non_autosomal"], 4)
        # bcftools query format really asked Delly SVTYPE/END and all sample GTs.
        logged = [json.loads(line) for line in self.bcftools_log.read_text(encoding="utf-8").splitlines()]
        formats = [a[a.index("-f") + 1] for a in logged if "-f" in a]
        self.assertTrue(formats and all("%INFO/SVTYPE" in f and "%INFO/END" in f and "%GT" in f for f in formats))

    def test_converter_rejects_missing_input_and_does_not_invent_confirmations(self) -> None:
        outdir = self.root / "out"
        proc = self.run_converter([
            "--case-id", "C", "--family-mode", "singleton",
            "--input", f"delly_sr={self.root / 'missing.bcf'}", "--outdir", str(outdir),
        ])
        self.assertEqual(proc.returncode, 2)
        self.assertIn("找不到 Delly 结果文件", proc.stderr)
        self.assertFalse(outdir.exists())

    def _write_wrapper_config(self, family_mode: str, assay: str = "WGS") -> tuple[Path, list[str]]:
        if family_mode == "singleton":
            ids = ["P1_PROBAND"]
        else:
            ids = ["P1_PROBAND", "P2_MOTHER", "P3_FATHER"]
            if family_mode == "quad":
                ids.append("P4_SIBLING")
        work = self.root / "work"
        results = self.root / "results"
        logs = self.root / "logs"
        refdir = self.root / "refs"
        for d in (work, results, logs, refdir):
            d.mkdir(parents=True, exist_ok=True)
        ref = self.root / "ref.fa"
        ref.write_text(">chr1\nACGT\n", encoding="utf-8")
        for sid in ids:
            d = work / sid
            d.mkdir(parents=True, exist_ok=True)
            (d / f"{sid}.final.cram").write_bytes(b"fake cram")
            (d / f"{sid}.final.cram.crai").write_bytes(b"fake index")
        fake_bcf = self.bin_dir / "bcftools"
        self.assertTrue(fake_bcf.is_file())
        cfg = self.root / "config.sh"
        vals = {
            "CASE_ID": "SYNTH_WGS", "FAMILY_MODE": family_mode, "ASSAY": assay,
            "RESULTDIR": str(results), "WORKDIR": str(work), "LOGDIR": str(logs),
            "REFDIR": str(refdir), "REF_FASTA": str(ref), "THREADS": "2",
            "DELLY_BIN": "/bin/echo",
        }
        lines = ["#!/usr/bin/env bash"]
        lines += [f"export {k}={shlex.quote(v)}" for k, v in vals.items()]
        lines += [
            f'export PATH="{self.bin_dir}:$PATH"',
            "activate_env(){ :; }",
            "all_sample_ids(){",
            "  printf '%s\\n' " + " ".join(shlex.quote(x) for x in ids),
            "}",
        ]
        cfg.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return cfg, ids

    def run_wrapper(self, cfg: Path, mode: str = "all") -> subprocess.CompletedProcess[str]:
        env = os.environ.copy()
        env["CONFIG_FILE"] = str(cfg)
        env["DRY_RUN"] = "1"
        return subprocess.run(
            ["/bin/bash", str(WRAPPER), mode], cwd=self.root, env=env,
            capture_output=True, encoding="utf-8", errors="replace", timeout=60, check=False,
        )

    def test_wrapper_builds_v26_sr_and_cnv_commands_for_trio_dry_run(self) -> None:
        cfg, ids = self._write_wrapper_config("trio")
        proc = self.run_wrapper(cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = [l for l in proc.stdout.splitlines() if l.startswith("[dry-run]")]
        sr_lines = [l for l in lines if " sr " in l]
        cnv_lines = [l for l in lines if " cnv " in l]
        self.assertEqual(len(sr_lines), 1)
        self.assertEqual(len(cnv_lines), 3)
        for sid in ids:
            self.assertIn(f"{sid}.final.cram", sr_lines[0])
            self.assertTrue(any(f"{sid}.final.cram" in l for l in cnv_lines))
        self.assertFalse(any(" call " in l for l in lines))
        self.assertTrue(any(" filter -f germline -p " in l for l in lines))
        self.assertEqual(sum(" -m germline " in l for l in lines), 3)

    def test_wrapper_quad_passes_four_crams_and_singleton_one(self) -> None:
        cfg, ids = self._write_wrapper_config("quad")
        proc = self.run_wrapper(cfg, "cnv")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = [l for l in proc.stdout.splitlines() if l.startswith("[dry-run]") and " cnv " in l]
        self.assertEqual(len(lines), 4)
        for sid in ids:
            self.assertTrue(any(f"{sid}.final.cram" in l for l in lines))

        self.setUp()
        cfg, _ = self._write_wrapper_config("singleton")
        proc = self.run_wrapper(cfg, "all")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        cnv_lines = [l for l in proc.stdout.splitlines() if l.startswith("[dry-run]") and " cnv " in l]
        self.assertEqual(len(cnv_lines), 1)

    def test_wrapper_rejects_wes_and_missing_cram(self) -> None:
        cfg, _ = self._write_wrapper_config("trio", assay="WES")
        proc = self.run_wrapper(cfg)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("仅用于 WGS", proc.stderr)

        self.setUp()
        cfg, _ = self._write_wrapper_config("trio")
        (self.root / "work" / "P1_PROBAND" / "P1_PROBAND.final.cram").unlink()
        proc = self.run_wrapper(cfg)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("找不到 WGS CRAM", proc.stderr)


if __name__ == "__main__":
    unittest.main()
