#!/usr/bin/env python3
"""Tests for scripts/check_skill_sync.py and the dual-skill repo layout."""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
CHECK = REPO_ROOT / "scripts" / "check_skill_sync.py"
DSH_OVERLAY = REPO_ROOT / "skill-dsh" / "prenatal-trio-genome-analysis"


class SkillSyncTests(unittest.TestCase):
    maxDiff = None

    def run_check(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(CHECK), *args], cwd=REPO_ROOT,
            capture_output=True, encoding="utf-8", errors="replace", timeout=60, check=False,
        )

    def test_repo_layout_and_skill_sync_check_pass(self) -> None:
        proc = self.run_check()
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("skill/ = Antigravity, skill-dsh/ = DSH overlay", proc.stdout)
        self.assertIn("installed-copy comparison skipped", proc.stdout)

    def test_installed_dsh_copy_is_compared_byte_for_byte(self) -> None:
        with tempfile.TemporaryDirectory(prefix="dsh_sync_") as td:
            installed = Path(td) / "prenatal-trio-genome-analysis"
            shutil.copytree(
                DSH_OVERLAY, installed,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store"),
            )
            proc = self.run_check("--installed", str(installed))
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertIn("installed DSH copy:", proc.stdout)

            with (installed / "SKILL.md").open("a", encoding="utf-8") as fh:
                fh.write("\nlocal-only drift\n")
            proc = self.run_check("--installed", str(installed))
            self.assertEqual(proc.returncode, 1)
            self.assertIn("content differs:   SKILL.md", proc.stdout)

    def test_dsh_terms_leaking_into_antigravity_entry_fail(self) -> None:
        with tempfile.TemporaryDirectory(prefix="dsh_sync_repo_") as td:
            fake_repo = Path(td) / "repo"
            shutil.copytree(
                REPO_ROOT, fake_repo,
                ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", ".DS_Store"),
            )
            with (fake_repo / "skill" / "prenatal-trio-genome-analysis" / "SKILL.md").open(
                "a", encoding="utf-8"
            ) as fh:
                fh.write("\nDSH overlay text must not leak here.\n")
            proc = self.run_check("--repo-root", str(fake_repo))
            self.assertEqual(proc.returncode, 1)
            self.assertIn("Antigravity entry contains DSH-only terms", proc.stdout)


if __name__ == "__main__":
    unittest.main()
