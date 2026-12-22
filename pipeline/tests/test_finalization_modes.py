#!/usr/bin/env python3
"""Synthetic contract tests for 98_sanity_check.sh and 99_manifest.sh.

这些测试不读取任何真实病例数据、不调用 GATK/bwa，只使用临时目录里的合成文件、
假的 bcftools 和工具版本桩。目的是锁住 Trio / Quad / Singleton 的收口契约：
哪个 VCF、多少样本、哪组 somalier pairs、哪些 MCC 字段、哪些候选表才是合法的。
"""

from __future__ import annotations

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
SOURCE_SCRIPTS = REPO_ROOT / "pipeline" / "scripts"

PROBAND = "P1_PROBAND"
MOTHER = "P2_MOTHER"
FATHER = "P3_FATHER"
SIBLING = "P4_SIBLING"
PANEL_N = 5001
CANDIDATE_N = 120
VARIANT_N = 20005
WGS_VARIANT_N = 3_100_000


def _write_executable(path: Path, text: str) -> None:
    path.write_text(textwrap.dedent(text).lstrip(), encoding="utf-8")
    path.chmod(0o755)


class FinalizationModeTests(unittest.TestCase):
    maxDiff = None

    def setUp(self) -> None:
        td = tempfile.TemporaryDirectory(prefix="dsh_trio_finalization_")
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)
        self.scripts = self.root / "scripts"
        self.bin_dir = self.root / "bin"
        self.result = self.root / "result"
        self.work = self.root / "work"
        self.logs = self.root / "logs"
        for d in (self.scripts, self.bin_dir, self.result, self.work, self.logs):
            d.mkdir(parents=True, exist_ok=True)

        for name in ("98_sanity_check.sh", "99_manifest.sh"):
            shutil.copy2(SOURCE_SCRIPTS / name, self.scripts / name)

        _write_executable(
            self.bin_dir / "bcftools",
            """
            #!/usr/bin/env python3
            import os
            import sys
            args = sys.argv[1:]
            if "--version" in args:
                print("bcftools 1.99-test")
                raise SystemExit(0)
            phase = args[0] if args else ""
            target = args[-1] if args else ""
            try:
                lines = open(target, encoding="utf-8").read().splitlines()
            except OSError as exc:
                print(f"bcftools stub: {exc}", file=sys.stderr)
                raise SystemExit(1)
            if phase == "query" and "-l" in args:
                header = next((x for x in lines if x.startswith("#CHROM")), "")
                cols = header.split("\\t")[9:]
                print("\\n".join(cols))
            elif phase == "view" and "-h" in args:
                print("\\n".join(x for x in lines if x.startswith("#")))
            elif phase == "view" and "-H" in args:
                logical = os.environ.get("FINALIZATION_LOGICAL_ROWS")
                if logical:
                    # 用紧凑的计数模拟 310 万条 WGS 记录，避免夹具真的写几百 MB。
                    n = int(logical)
                    chrom_line = next((x for x in lines if x.startswith("#CHROM")), "")
                    ns = len(chrom_line.split("\\t")) - 9
                    annotated = any(x.startswith("##INFO=<ID=REVEL_score") for x in lines)
                    gt = "\\t".join(["0/1"] * ns)
                    if annotated:
                        hi_n = min(n, int(os.environ.get("FINALIZATION_HICONF_ROWS", "0")))
                        base_info = (
                            "ANN=GENE0001|missense_variant|MODERATE|GENE0001|transcript|"
                            "protein_coding|1|A>G|.;CLNSIG=Benign;"
                            "SpliceAI=GENE0001|0.01|0.01|0.01|0.01"
                        )
                        line = f"chr1\\t1\\t.\\tA\\tG\\t.\\tPASS\\t{base_info}\\tGT\\t{gt}\\n"
                        hi_line = (
                            f"chr1\\t1\\t.\\tA\\tG\\t.\\tPASS\\t{base_info};hiConfDeNovo=hiConf"
                            f"\\tGT\\t{gt}\\n"
                        )
                        sys.stdout.write(hi_line * hi_n)
                        remaining = n - hi_n
                    else:
                        line = f"chr1\\t1\\t.\\tA\\tG\\t.\\tPASS\\t.\\tGT\\t{gt}\\n"
                        remaining = n
                    chunk = line * 1000
                    q, r = divmod(remaining, 1000)
                    for _ in range(q):
                        sys.stdout.write(chunk)
                    sys.stdout.write(line * r)
                else:
                    print("\\n".join(x for x in lines if not x.startswith("#")))
            else:
                print(f"unexpected bcftools stub call: {args}", file=sys.stderr)
                raise SystemExit(2)
            """,
        )

        versions = {
            "bwa-mem2": "bwa-mem2 2.99-test",
            "samtools": "samtools 1.99-test",
            "gatk": "The Genome Analysis Toolkit (GATK) v4.99-test",
            "snpEff": "snpEff version 99.test",
            "slivar": "slivar version: 0.99-test",
            "somalier": "somalier version: 0.99-test",
        }
        for name, line in versions.items():
            _write_executable(self.bin_dir / name, "#!/bin/sh\nprintf '%s\\n' " + shlex.quote(line) + "\n")

        self._write_panel()
        self._write_common_candidates()

    def _write_panel(self) -> None:
        self.panel_file = self.root / "panel_ALLGENES.txt"
        self.panel_file.write_text(
            "".join(f"GENE{i:04d}\n" for i in range(1, PANEL_N + 1)),
            encoding="utf-8",
        )

    def _write_common_candidates(self) -> None:
        os.makedirs(self.result / "candidates", exist_ok=True)
        rows = ["CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tIMPACT\tCLNSIG\tMODEL"]
        for i in range(1, CANDIDATE_N + 1):
            rows.append(f"chr1\t{i}\tA\tG\tGENE{i:04d}\tmissense_variant\tMODERATE\tBenign\tAD?")
        table_text = "\n".join(rows) + "\n"

        (self.result / "candidates" / "tier1_panel_hits.tsv").write_text(table_text, encoding="utf-8")
        (self.result / "candidates" / "tier1_pheno_hits.tsv").write_text(table_text, encoding="utf-8")
        (self.result / "candidates" / "candidates.tsv").write_text(table_text, encoding="utf-8")
        (self.result / "candidates" / "candidates_singleton.tsv").write_text(table_text, encoding="utf-8")

        shared = "\n".join(
            ["CHROM\tPOS\tREF\tALT\tGENE"] + [f"chr1\t{1000+i}\tA\tG\tGENE{i:04d}" for i in range(1, 11)]
        ) + "\n"
        (self.result / "candidates" / "quad_shared.tsv").write_text(shared, encoding="utf-8")

    def _write_vcf(
        self,
        path: Path,
        sample_ids: list[str],
        annotated: bool,
        hi_conf_count: int,
        assay: str = "WES",
    ) -> None:
        header = [
            "##fileformat=VCFv4.2",
            '##INFO=<ID=REVEL_score,Number=A,Type=String,Description="synthetic">',
            '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="synthetic">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_ids),
        ]
        if assay == "WGS":
            # 实际参考性质的行数由 fake bcftools 按 FINALIZATION_LOGICAL_ROWS 流式生成。
            path.write_text("\n".join(header) + "\n", encoding="utf-8")
            return
        rows = []
        for i in range(1, VARIANT_N + 1):
            info = "."
            if annotated:
                info = "ANN=GENE0001|missense_variant|MODERATE|GENE0001|transcript|protein_coding|1|A>G|."
                info += ";CLNSIG=Benign;SpliceAI=GENE0001|0.01|0.01|0.01|0.01"
                if i <= hi_conf_count:
                    info += ";hiConfDeNovo=hiConf"
            gt = "\t".join(["0/1"] * len(sample_ids))
            rows.append(f"chr1\t{i}\t.\tA\tG\t.\tPASS\t{info}\tGT\t{gt}")
        path.write_text("\n".join(header + rows) + "\n", encoding="utf-8")

    def _write_pairs(self, mode: str, rows_override: list[tuple[str, str, str, str]] | None = None) -> Path:
        """Write a 17-column somalier-like pairs table under the canonical mode path."""
        if rows_override is None:
            if mode == "trio":
                rows_spec = [
                    (PROBAND, MOTHER, "0.500", "0.5"),
                    (PROBAND, FATHER, "0.500", "0.5"),
                    (MOTHER, FATHER, "0.010", "-1.0"),
                ]
            else:
                rows_spec = [
                    (PROBAND, MOTHER, "0.500", "0.5"),
                    (PROBAND, FATHER, "0.500", "0.5"),
                    (PROBAND, SIBLING, "0.500", "0.49"),
                    (MOTHER, FATHER, "0.010", "-1.0"),
                    (MOTHER, SIBLING, "0.500", "0.5"),
                    (FATHER, SIBLING, "0.500", "0.5"),
                ]
        else:
            rows_spec = rows_override

        lines = [
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness"
        ]
        for a, b, rel, expected in rows_spec:
            fields = [a, b, rel, "1", "100", "0.9", "5000", "5000", "10000", "2000", "5000", "5000", "4000", "16000", "0", "200", expected]
            lines.append("\t".join(fields))

        if mode == "trio":
            target = self.result / "qc" / "somalier" / "trio.pairs.tsv"
        elif mode == "quad":
            target = self.result / "qc" / "somalier_quad" / "quad.pairs.tsv"
        else:
            raise AssertionError("singleton must not have pairs")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return target

    def _write_selfsm(self, path: Path, value: str) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            "NAME\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREE_LK\tFREEMIX\n"
            f"SAMPLE\tCHIP\t10000\t1000000\t30\t0.0\t{value}\n",
            encoding="utf-8",
        )

    def _write_config(self, mode: str, assay: str = "WES") -> None:
        vp = "proband" if mode == "singleton" else "trio"
        if mode == "singleton":
            mother, father, sibling = "", "", ""
        elif mode == "quad":
            mother, father, sibling = MOTHER, FATHER, SIBLING
        else:
            mother, father, sibling = MOTHER, FATHER, ""

        values = {
            "FAMILY_MODE": mode,
            "VCF_PREFIX": vp,
            "RESULTDIR": str(self.result),
            "WORKDIR": str(self.work),
            "LOGDIR": str(self.logs),
            "REF_FASTA": str(self.root / "ref.fa"),
            "REFDIR": str(self.root),
            "GENOME_BUILD": "GRCh38",
            "ASSAY": assay,
            "CASE_ID": f"SYNTHETIC_{mode.upper()}",
            "ID_FETUS": PROBAND,
            "ID_MOTHER": mother,
            "ID_FATHER": father,
            "ID_FETUS1": sibling,
            "SEX_FETUS": "1",
            "SEX_MOTHER": "2",
            "SEX_FATHER": "1",
            "SEX_FETUS1": "2",
            "PANEL_FILE": str(self.panel_file),
            "PANEL_SCOPE": "allgenes",
            "PANEL_RATIONALE": "synthetic fixture for finalization contract tests",
            "MCC_THRESHOLD": "0.05",
            "DBNSFP_PROTOCOL": "dbnsfp47a",
            "HOST_NCPU": "8",
            "HOST_MEM_GB": "64",
            "THREADS": "4",
            "MAXMEM_GB": "8",
        }
        lines = ["#!/usr/bin/env bash", "# Synthetic test config; no case data."]
        lines += [f"export {key}={shlex.quote(val)}" for key, val in values.items()]
        if assay == "WGS":
            lines.append(f"export FINALIZATION_LOGICAL_ROWS={WGS_VARIANT_N}")
            lines.append(f"export FINALIZATION_HICONF_ROWS={0 if mode == 'singleton' else 3}")
        lines += [
            f'export PATH="{self.bin_dir}:$PATH"',
            "activate_env(){ :; }",
            "all_sample_ids(){",
            '  case "${FAMILY_MODE:-trio}" in',
            '    quad) printf "%s\\n" "$ID_FETUS" "$ID_MOTHER" "$ID_FATHER" "$ID_FETUS1" ;;',
            '    singleton) printf "%s\\n" "$ID_FETUS" ;;',
            '    *) printf "%s\\n" "$ID_FETUS" "$ID_MOTHER" "$ID_FATHER" ;;',
            "  esac",
            "}",
        ]
        (self.scripts / "config.sh").write_text("\n".join(lines) + "\n", encoding="utf-8")

    def make_fixture(self, mode: str, assay: str = "WES") -> "FinalizationModeTests":
        self._write_config(mode, assay)
        vp = "proband" if mode == "singleton" else "trio"
        main_samples = [PROBAND] if mode == "singleton" else [PROBAND, MOTHER, FATHER]
        hi_count = 0 if mode == "singleton" else 3
        self._write_vcf(self.result / f"{vp}.filtered.vcf.gz", main_samples, False, 0, assay)
        self._write_vcf(self.result / f"{vp}.annot.vcf.gz", main_samples, True, hi_count, assay)

        if mode == "quad":
            self._write_vcf(
                self.result / "quad.filtered.vcf.gz",
                [PROBAND, MOTHER, FATHER, SIBLING],
                False,
                0,
                assay,
            )
            (self.result / "trio.ped").write_text(
                "#FID\tIID\tPID\tMID\tSEX\tPHENO\n"
                f"FAM\t{PROBAND}\t{FATHER}\t{MOTHER}\t1\t2\n",
                encoding="utf-8",
            )
            (self.result / "quad.ped").write_text(
                "#FID\tIID\tPID\tMID\tSEX\tPHENO\n"
                f"FAM\t{PROBAND}\t{FATHER}\t{MOTHER}\t1\t2\n"
                f"FAM\t{SIBLING}\t{FATHER}\t{MOTHER}\t2\t2\n",
                encoding="utf-8",
            )
        elif mode == "trio":
            (self.result / "trio.ped").write_text(
                "#FID\tIID\tPID\tMID\tSEX\tPHENO\n"
                f"FAM\t{PROBAND}\t{FATHER}\t{MOTHER}\t1\t2\n",
                encoding="utf-8",
            )

        if mode in ("trio", "quad"):
            self._write_pairs(mode)
            if mode == "trio":
                self._write_selfsm(self.result / "qc" / "verifybamid_fetus.selfSM", "0.0123")
            else:
                self._write_selfsm(self.result / "qc" / f"vbid_{PROBAND}.selfSM", "0.0111")
                self._write_selfsm(self.result / "qc" / f"vbid_{SIBLING}.selfSM", "0.0222")
        return self

    def run_script(self, name: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["/bin/bash", str(self.scripts / name)],
            cwd=self.root,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            timeout=120,
            check=False,
        )

    def assert_ok(self, proc: subprocess.CompletedProcess[str]) -> None:
        self.assertEqual(
            proc.returncode,
            0,
            msg=f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}",
        )

    # ---------- happy paths ----------

    def test_trio_finalization_passes(self) -> None:
        self.make_fixture("trio")
        proc = self.run_script("98_sanity_check.sh")
        self.assert_ok(proc)
        self.assertNotIn("❌", proc.stdout + proc.stderr)

    def test_quad_finalization_passes_with_its_own_pairs_file(self) -> None:
        self.make_fixture("quad")
        proc = self.run_script("98_sanity_check.sh")
        self.assert_ok(proc)
        self.assertNotIn("❌", proc.stdout + proc.stderr)

    def test_singleton_finalization_passes_without_pairs_ped_or_denovo(self) -> None:
        self.make_fixture("singleton")
        proc = self.run_script("98_sanity_check.sh")
        self.assert_ok(proc)
        self.assertNotIn("❌", proc.stdout + proc.stderr)
        self.assertIn("不判本地 de novo", proc.stdout)

    def test_singleton_allows_empty_phenotype_tier1_but_warns(self) -> None:
        self.make_fixture("singleton")
        (self.result / "candidates" / "tier1_pheno_hits.tsv").write_text(
            "CHROM\tPOS\tREF\tALT\tGENE\n", encoding="utf-8"
        )
        proc = self.run_script("98_sanity_check.sh")
        self.assert_ok(proc)
        self.assertNotIn("❌", proc.stdout + proc.stderr)
        self.assertIn("tier1_pheno_hits.tsv 无行", proc.stdout + proc.stderr)
        self.assertIn("无法核对候选基因是否在 PANEL_FILE 内", proc.stdout + proc.stderr)

    def _assert_wgs_98_passes(self, mode: str) -> None:
        self.make_fixture(mode, assay="WGS")
        proc = self.run_script("98_sanity_check.sh")
        self.assert_ok(proc)
        self.assertNotIn("❌", proc.stdout + proc.stderr)
        self.assertIn("PASS 变异总数(WGS)", proc.stdout)
        self.assertIn(str(WGS_VARIANT_N), proc.stdout)
        self.assertNotIn("PASS 变异总数(WES)", proc.stdout)

    def test_wgs_trio_is_not_blocked_by_wes_variant_range(self) -> None:
        self._assert_wgs_98_passes("trio")

    def test_wgs_quad_is_not_blocked_by_wes_variant_range(self) -> None:
        self._assert_wgs_98_passes("quad")

    def test_wgs_singleton_is_not_blocked_by_wes_variant_range(self) -> None:
        self._assert_wgs_98_passes("singleton")

    def test_wgs_with_wes_sized_variant_count_still_fails(self) -> None:
        self.make_fixture("trio", assay="WGS")
        with open(self.scripts / "config.sh", "a", encoding="utf-8") as fh:
            fh.write(f"export FINALIZATION_LOGICAL_ROWS={VARIANT_N}\n")
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("PASS 变异总数(WGS)", proc.stdout + proc.stderr)
        self.assertIn("超出合理区间 [3000000, 8000000]", proc.stdout + proc.stderr)

    # ---------- manifest paths ----------

    def test_manifest_uses_mode_specific_prefix_and_samples(self) -> None:
        for mode in ("trio", "quad", "singleton"):
            with self.subTest(mode=mode):
                self.setUp()
                self.make_fixture(mode)
                proc = self.run_script("99_manifest.sh")
                self.assert_ok(proc)
                manifest = json.loads((self.result / "manifest.json").read_text(encoding="utf-8"))
                self.assertEqual(manifest["family_mode"], mode)
                self.assertEqual(manifest["vcf_prefix"], "proband" if mode == "singleton" else "trio")
                self.assertEqual(manifest["variant_count_annotated"], VARIANT_N)
                if mode == "singleton":
                    self.assertEqual(manifest["samples"], {"proband": PROBAND})
                    self.assertEqual(manifest["qc"]["fetus_FREEMIX"], "NA")
                    self.assertEqual(
                        manifest["qc"]["mcc_status"],
                        "not_applicable_singleton_no_parental_control",
                    )
                elif mode == "quad":
                    self.assertEqual(
                        manifest["samples"],
                        {"proband": PROBAND, "mother": MOTHER, "father": FATHER, "sibling": SIBLING},
                    )
                    self.assertEqual(manifest["qc"]["fetus_FREEMIX"], "0.0111")
                    self.assertEqual(manifest["qc"]["sibling_FREEMIX"], "0.0222")
                else:
                    self.assertEqual(
                        manifest["samples"],
                        {"proband": PROBAND, "mother": MOTHER, "father": FATHER},
                    )
                    self.assertEqual(manifest["qc"]["fetus_FREEMIX"], "0.0123")

    def test_singleton_manifest_ignores_stale_trio_artifact_and_mcc(self) -> None:
        self.make_fixture("singleton")
        # Plant files from an earlier Trio case in the same result directory.
        stale = self.result / "trio.annot.vcf.gz"
        stale.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n", encoding="utf-8")
        self._write_selfsm(self.result / "qc" / "verifybamid_fetus.selfSM", "0.9")
        proc = self.run_script("99_manifest.sh")
        self.assert_ok(proc)
        manifest = json.loads((self.result / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["variant_count_annotated"], VARIANT_N)
        self.assertEqual(manifest["qc"]["fetus_FREEMIX"], "NA")
        self.assertNotIn("father", manifest["samples"])
        self.assertNotIn("mother", manifest["samples"])

    # ---------- negative contracts ----------

    def test_singleton_rejects_a_three_sample_vcf(self) -> None:
        self.make_fixture("singleton")
        self._write_vcf(self.result / "proband.filtered.vcf.gz", [PROBAND, MOTHER, FATHER], False, 0)
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("应仅先证者 1 个", proc.stdout + proc.stderr)

    def test_singleton_rejects_parent_ids_left_in_config(self) -> None:
        self.make_fixture("singleton")
        with open(self.scripts / "config.sh", "a", encoding="utf-8") as fh:
            fh.write(f"export ID_MOTHER={MOTHER}\n")
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("ID_MOTHER 仍非空", proc.stdout + proc.stderr)

    def test_quad_requires_quad_pairs_not_the_old_trio_pairs(self) -> None:
        self.make_fixture("quad")
        quad_pairs = self.result / "qc" / "somalier_quad" / "quad.pairs.tsv"
        legacy = self.result / "qc" / "somalier" / "trio.pairs.tsv"
        legacy.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(quad_pairs), str(legacy))
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("somalier_quad/quad.pairs.tsv", proc.stdout + proc.stderr)

    def test_trio_requires_all_three_pairs(self) -> None:
        self.make_fixture("trio")
        pairs = self.result / "qc" / "somalier" / "trio.pairs.tsv"
        lines = pairs.read_text(encoding="utf-8").splitlines()
        pairs.write_text("\n".join(lines[:3]) + "\n", encoding="utf-8")  # header + 2 data rows
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("应为 3 个", proc.stdout + proc.stderr)

    def test_invalid_mode_and_prefix_are_rejected(self) -> None:
        self.make_fixture("trio")
        with open(self.scripts / "config.sh", "a", encoding="utf-8") as fh:
            fh.write("export FAMILY_MODE=duo\n")
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("FAMILY_MODE=duo 非法", proc.stdout + proc.stderr)

        self.setUp()
        self.make_fixture("singleton")
        with open(self.scripts / "config.sh", "a", encoding="utf-8") as fh:
            fh.write("export VCF_PREFIX=trio\n")
        proc = self.run_script("98_sanity_check.sh")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("VCF_PREFIX", proc.stdout + proc.stderr)


if __name__ == "__main__":
    unittest.main()
