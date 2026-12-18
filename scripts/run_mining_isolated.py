#!/usr/bin/env python3
"""Isolated Step 4 BGC mining wrapper supporting precomputed baseline passthrough."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from workflow.common import ALLOWED_MINING_TOOLS, collect_file_hash, utc_now_iso


def run_passthrough(
    *,
    assembly_label: str,
    baseline_json: str | Path,
    status_out: str | Path,
) -> dict[str, Any]:
    """Validate and stage a precomputed antiSMASH JSON without invoking antiSMASH."""
    src = Path(baseline_json)
    if not src.is_file() or src.stat().st_size == 0:
        raise FileNotFoundError(f"Precomputed antiSMASH JSON missing or empty: {src}")

    payload = json.loads(src.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"Precomputed antiSMASH JSON must be a JSON object: {src}")

    status_path = Path(status_out)
    status_path.parent.mkdir(parents=True, exist_ok=True)
    staged_json = status_path.parent / f"{assembly_label}.json"
    shutil.copy2(src, staged_json)

    record = {
        "timestamp_utc": utc_now_iso(),
        "tool": "antismash",
        "mode": "passthrough",
        "assembly": assembly_label,
        "status": "SUCCESS",
        "version": str(payload.get("version", "precomputed")),
        "source_path": str(src),
        "result_path": str(staged_json),
        "result_sha256": collect_file_hash(staged_json),
    }
    status_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def _find_first_match(directory: Path, suffix: str) -> Path | None:
    matches = sorted(directory.rglob(f"*{suffix}"))
    return matches[0] if matches else None


def run_miner(
    *,
    tool: str,
    assembly_label: str,
    assemblies_manifest: str | Path,
    status_out: str | Path,
    databases_dir: str | Path | None = None,
    antismash_genefinding: str = "prodigal",
    threads: int = 4,
) -> dict[str, Any]:
    """Execute antiSMASH, GECCO, or DeepBGC on an assembly or skip cleanly if upstream failed."""
    manifest = json.loads(Path(assemblies_manifest).read_text(encoding="utf-8"))
    info = manifest.get("assemblies", {}).get(assembly_label, {})
    status_path = Path(status_out)
    out_dir = status_path.parent / "output"
    status_path.parent.mkdir(parents=True, exist_ok=True)

    if info.get("status") != "AVAILABLE" or not info.get("fasta_path"):
        record = {
            "timestamp_utc": utc_now_iso(),
            "tool": tool,
            "mode": "execute",
            "assembly": assembly_label,
            "status": "SKIPPED_UPSTREAM_FAILURE",
            "result_path": "",
            "result_sha256": "sha256:unavailable",
        }
        status_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        return record

    fasta = Path(info["fasta_path"])
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    if tool == "antismash":
        if not databases_dir:
            raise ValueError("--databases-dir is required to run antismash")
        db_path = Path(databases_dir) / "antismash_db"
        cmd = [
            "antismash",
            "--cpus",
            str(threads),
            "--databases",
            str(db_path),
            "--genefinding-tool",
            antismash_genefinding,
            "--output-dir",
            str(out_dir),
            "--output-basename",
            assembly_label,
            str(fasta),
        ]
        expected_ext = ".json"
    elif tool == "gecco":
        cmd = [
            "gecco",
            "run",
            "--genome",
            str(fasta),
            "-o",
            str(out_dir),
            "--jobs",
            str(threads),
        ]
        expected_ext = ".clusters.tsv"
    elif tool == "deepbgc":
        if not databases_dir:
            raise ValueError("--databases-dir is required to run deepbgc")
        env["DEEPBGC_DOWNLOADS_DIR"] = str(Path(databases_dir) / "deepbgc_db")
        cmd = [
            "deepbgc",
            "pipeline",
            "--output",
            str(out_dir),
            str(fasta),
        ]
        expected_ext = ".bgc.tsv"
    else:
        raise ValueError(f"Unsupported mining tool: {tool}")

    t0 = time.monotonic()
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    wall = round(time.monotonic() - t0, 3)

    if proc.returncode != 0:
        raise RuntimeError(
            f"{tool} failed for {assembly_label} (rc={proc.returncode}): {proc.stderr[-1000:]}"
        )

    result_file = _find_first_match(out_dir, expected_ext)
    if result_file is None:
        raise RuntimeError(
            f"{tool} finished with rc=0 for {assembly_label}, but no '*{expected_ext}' was created in {out_dir}"
        )

    record = {
        "timestamp_utc": utc_now_iso(),
        "tool": tool,
        "mode": "execute",
        "assembly": assembly_label,
        "status": "SUCCESS",
        "wall_seconds": wall,
        "result_path": str(result_file),
        "result_sha256": collect_file_hash(result_file),
    }
    status_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Isolated Step 4 BGC mining wrapper.")
    p.add_argument("--mode", required=True, choices=("passthrough", "execute"))
    p.add_argument("--tool", choices=ALLOWED_MINING_TOOLS, default="antismash")
    p.add_argument("--assembly", required=True)
    p.add_argument("--status-out", required=True)
    p.add_argument("--baseline-json", default=None)
    p.add_argument("--assemblies-manifest", default=None)
    p.add_argument("--databases-dir", default=None)
    p.add_argument("--antismash-genefinding", default="prodigal")
    p.add_argument("--threads", type=int, default=4)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.mode == "passthrough":
        if not args.baseline_json:
            raise ValueError("--baseline-json required for --mode passthrough")
        run_passthrough(
            assembly_label=args.assembly,
            baseline_json=args.baseline_json,
            status_out=args.status_out,
        )
    else:
        if not args.assemblies_manifest:
            raise ValueError("--assemblies-manifest required for --mode execute")
        run_miner(
            tool=args.tool,
            assembly_label=args.assembly,
            assemblies_manifest=args.assemblies_manifest,
            status_out=args.status_out,
            databases_dir=args.databases_dir,
            antismash_genefinding=args.antismash_genefinding,
            threads=args.threads,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
