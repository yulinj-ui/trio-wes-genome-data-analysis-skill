#!/usr/bin/env python3
"""Check the repo's two skill variants and optional installed DSH copy.

Repository layout:
  skill/prenatal-trio-genome-analysis/       Antigravity entry (keep AGY tool names)
  skill-dsh/prenatal-trio-genome-analysis/   DSH overlay (DSH-specific tools/extensions)
  pipeline/                                 shared scripts and tests

The check is intentionally standard-library-only. It fails on:
  * skill-name/version mismatch or missing shared references/scripts;
  * DSH-only tool terms leaking into the AGY entry;
  * the DSH overlay losing expected DSH capabilities;
  * optional `--installed PATH` not matching the repo DSH overlay byte-for-byte
    (ignoring caches/DS_Store).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path


DEFAULT_REPO = Path(__file__).resolve().parents[1]
SKILL_REL = Path("prenatal-trio-genome-analysis")
IGNORE_DIRS = {"__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"}
IGNORE_NAMES = {".DS_Store"}
IGNORE_SUFFIXES = {".pyc", ".pyo"}

SHARED_REFS = [
    "references/pipeline-runbook.md",
    "references/difficult-case-mining.md",
    "references/cnv-sv-and-alphagenome.md",
    "references/pathogenicity-handoff.md",
]
SHARED_SCRIPTS = [
    "pipeline/scripts/98_sanity_check.sh",
    "pipeline/scripts/99_manifest.sh",
    "pipeline/scripts/cnv_evidence_gate.py",
    "pipeline/scripts/wes_exon_coverage_hint.py",
    "pipeline/scripts/wgs_delly_wrapper.sh",
    "pipeline/scripts/delly_to_cnv_candidates.py",
]
SHARED_CONTRACT_TERMS = [
    "confirmed_by_orthogonal",
    "screen_positive_unconfirmed",
    "cnv_evidence_gate.py",
    "wes_exon_coverage_hint.py",
    "wgs_delly_wrapper.sh",
]
DSH_DEFINING_TERMS = ["genomeflow", "ask_user_question", "subagent"]
DSH_ONLY_FORBIDDEN_IN_AGY = [
    "DSH",
    "workspace-write",
    "run_in_background",
    "job_output",
    "genomeflow",
    "ask_user_question",
]


def read_frontmatter(path: Path) -> dict[str, str | None]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].strip() != "---":
        return {"name": None, "version": None}
    end = next((i for i in range(1, len(lines)) if lines[i].strip() == "---"), None)
    if end is None:
        return {"name": None, "version": None}
    name = None
    version = None
    in_metadata = False
    for line in lines[1:end]:
        if line.startswith("name:"):
            name = line.split(":", 1)[1].strip().strip('"').strip("'")
        if line.startswith("metadata:"):
            in_metadata = True
            continue
        if in_metadata:
            if line.startswith((" ", "\t")):
                stripped = line.strip()
                if stripped.startswith("version:"):
                    version = stripped.split(":", 1)[1].strip().strip('"').strip("'")
            elif line.strip():
                in_metadata = False
    return {"name": name, "version": version}


def snapshot(root: Path) -> dict[str, str]:
    files: dict[str, str] = {}
    for path in root.rglob("*"):
        if not path.is_file() or path.is_symlink():
            continue
        rel = path.relative_to(root)
        if any(part in IGNORE_DIRS for part in rel.parts):
            continue
        if path.name in IGNORE_NAMES or path.suffix in IGNORE_SUFFIXES:
            continue
        files[rel.as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    return files


def compare_trees(expected: dict[str, str], actual: dict[str, str]) -> list[str]:
    problems: list[str] = []
    for name in sorted(expected.keys() - actual.keys()):
        problems.append(f"installed missing: {name}")
    for name in sorted(actual.keys() - expected.keys()):
        problems.append(f"installed extra:   {name}")
    for name in sorted(expected.keys() & actual.keys()):
        if expected[name] != actual[name]:
            problems.append(f"content differs:   {name}")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-root", type=Path, default=DEFAULT_REPO,
                    help="repository root (default: inferred from this script)")
    ap.add_argument("--installed", type=Path,
                    help="optional path to an installed DSH skill directory to compare with skill-dsh")
    args = ap.parse_args(argv)

    root = args.repo_root.resolve()
    agy = root / "skill" / SKILL_REL
    dsh = root / "skill-dsh" / SKILL_REL
    problems: list[str] = []

    for label, path in (("AGY entry", agy), ("DSH overlay", dsh)):
        skill_file = path / "SKILL.md"
        if not skill_file.is_file():
            problems.append(f"{label} missing SKILL.md: {path}")
            continue
        fm = read_frontmatter(skill_file)
        if fm["name"] != "prenatal-trio-genome-analysis":
            problems.append(f"{label} skill name invalid: {fm['name']!r}")
        if label == "DSH overlay":
            if not fm["version"] or not fm["version"].endswith("-dsh"):
                problems.append(f"DSH overlay version should end with -dsh: {fm['version']!r}")
            text = skill_file.read_text(encoding="utf-8")
            missing = [t for t in DSH_DEFINING_TERMS if t not in text]
            if missing:
                problems.append(f"DSH overlay lost expected DSH capability terms: {missing}")
        else:
            text = skill_file.read_text(encoding="utf-8")
            leaked = [t for t in DSH_ONLY_FORBIDDEN_IN_AGY if t in text]
            if leaked:
                problems.append(f"Antigravity entry contains DSH-only terms: {leaked}")

    for ref in SHARED_REFS:
        for label, path in (("AGY entry", agy), ("DSH overlay", dsh)):
            if not (path / ref).is_file():
                problems.append(f"{label} missing shared reference: {ref}")
    for script in SHARED_SCRIPTS:
        if not (root / script).is_file():
            problems.append(f"shared pipeline script missing: {script}")

    try:
        plugin = json.loads((root / "skill" / "plugin.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        problems.append(f"invalid skill/plugin.json: {exc}")
    else:
        if plugin.get("name") != "prenatal-trio-genome-analysis":
            problems.append(f"skill/plugin.json name invalid: {plugin.get('name')!r}")
        if not str(plugin.get("version", "")).lower().endswith("-agy"):
            problems.append(f"AGY plugin version should end with -agy: {plugin.get('version')!r}")

    if (agy / "SKILL.md").is_file() and (dsh / "SKILL.md").is_file():
        agy_text = (agy / "SKILL.md").read_text(encoding="utf-8")
        dsh_text = (dsh / "SKILL.md").read_text(encoding="utf-8")
        for term in SHARED_CONTRACT_TERMS:
            if term not in agy_text:
                problems.append(f"AGY SKILL missing shared contract term: {term}")
            if term not in dsh_text:
                problems.append(f"DSH SKILL missing shared contract term: {term}")
        # Both entries must point at the same shared pipeline filenames, not private copies.
        for marker in ("wes_exon_coverage_hint.py", "wgs_delly_wrapper.sh"):
            if marker not in agy_text or marker not in dsh_text:
                problems.append(f"both skill entries must reference shared script: {marker}")

    installed_text = ""
    if args.installed:
        installed = args.installed.expanduser().resolve()
        if not (installed / "SKILL.md").is_file():
            problems.append(f"--installed is not a skill directory (no SKILL.md): {installed}")
        else:
            diffs = compare_trees(snapshot(dsh), snapshot(installed))
            problems.extend(diffs)
            installed_text = f"installed DSH copy: {len(snapshot(installed))} files checked"

    if problems:
        print("❌ skill sync check failed:")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("✅ repo skill layout OK: skill/ = Antigravity, skill-dsh/ = DSH overlay")
    print(f"✅ shared pipeline refs/scripts OK ({len(SHARED_SCRIPTS)} scripts, {len(SHARED_REFS)} refs)")
    if args.installed:
        print(f"✅ {installed_text}")
    else:
        print("ℹ️ installed-copy comparison skipped; pass --installed PATH to compare DSH overlay")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
