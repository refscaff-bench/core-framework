#!/usr/bin/env python3
"""Step 3 assembly standardizer: collates baselines and valid scaffolder outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.clean_fasta import sanitize_fasta_file
from workflow.common import (
    NAME_MAP,
    StepMetadataBuilder,
    collect_file_hash,
    is_valid_fasta,
    utc_now_iso,
)


def stage_standardized(
    *,
    condition_id: str,
    sample_id: str,
    sanitized_manifest: str | Path,
    status_jsons: list[str | Path],
    output_dir: str | Path,
    metadata_out: str | Path,
    gap_padding_mode: str = "native",
    fixed_gap_bp: int = 100,
) -> dict[str, Any]:
    """Build assemblies_manifest.json for QUAST, mining, and BGC-QUAST."""
    san_data = json.loads(Path(sanitized_manifest).read_text(encoding="utf-8"))
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    assemblies: dict[str, dict[str, Any]] = {}

    for label, key in (("Reference", "reference_fasta"), ("GSA", "gsa_fasta"), ("Target", "target_fasta")):
        src = san_data.get(key, "")
        if src and Path(src).is_file():
            dst = out_dir / f"{label}.fasta"
            sanitize_fasta_file(
                input_path=src,
                output_path=dst,
                gap_padding_mode="native",
            )
            assemblies[label] = {
                "status": "AVAILABLE",
                "role": "baseline",
                "fasta_path": str(dst),
                "sha256": collect_file_hash(dst),
            }

    for sp in status_jsons:
        sp_path = Path(sp)
        if not sp_path.is_file():
            continue
        job = json.loads(sp_path.read_text(encoding="utf-8"))
        scaff = str(job.get("scaffolder", ""))
        label = NAME_MAP.get(scaff, scaff)
        src_fa = Path(str(job.get("output_path", "")))
        if job.get("status") == "SUCCESS" and src_fa.is_file() and is_valid_fasta(src_fa):
            dst = out_dir / f"{label}.fasta"
            sanitize_fasta_file(
                input_path=src_fa,
                output_path=dst,
                gap_padding_mode=gap_padding_mode,
                fixed_gap_bp=fixed_gap_bp,
            )
            assemblies[label] = {
                "status": "AVAILABLE",
                "role": "scaffolded",
                "scaffolder": scaff,
                "fasta_path": str(dst),
                "sha256": collect_file_hash(dst),
            }
        else:
            assemblies[label] = {
                "status": "FAILED_UPSTREAM",
                "role": "scaffolded",
                "scaffolder": scaff,
                "upstream_status": job.get("status", "FAILED"),
                "fasta_path": "",
                "sha256": "sha256:unavailable",
            }

    manifest = {
        "generated_at_utc": utc_now_iso(),
        "condition_id": condition_id,
        "sample_id": sample_id,
        "gap_padding_mode": gap_padding_mode,
        "fixed_gap_bp": fixed_gap_bp,
        "assemblies": assemblies,
    }
    manifest_path = out_dir / "assemblies_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    builder = StepMetadataBuilder(step_number=3, metadata_dir=out_dir)
    builder.set_parameters(
        {
            "condition_id": condition_id,
            "sample_id": sample_id,
            "gap_padding_mode": gap_padding_mode,
            "fixed_gap_bp": fixed_gap_bp,
        }
    )
    builder.add_output_file(manifest_path)
    for info in assemblies.values():
        if info["status"] == "AVAILABLE":
            builder.add_output_file(info["fasta_path"])
    n_avail = sum(1 for v in assemblies.values() if v["role"] == "scaffolded" and v["status"] == "AVAILABLE")
    n_scaff = sum(1 for v in assemblies.values() if v["role"] == "scaffolded")
    status_str = "success" if n_avail == n_scaff else ("partial" if n_avail > 0 else "failed")
    builder.add_sample_result(condition_id, sample_id, {"status": status_str, "available_scaffolders": n_avail})
    builder.auto_determine_status()
    builder.auto_set_summary()
    builder.write(metadata_out)
    return manifest


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Standardize baseline & valid scaffolded assemblies.")
    p.add_argument("--condition-id", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--sanitized-manifest", required=True)
    p.add_argument("--status-jsons", nargs="+", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--metadata-out", required=True)
    p.add_argument("--gap-padding-mode", choices=("native", "fixed"), default="native")
    p.add_argument("--fixed-gap-bp", type=int, default=100)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    stage_standardized(
        condition_id=args.condition_id,
        sample_id=args.sample_id,
        sanitized_manifest=args.sanitized_manifest,
        status_jsons=args.status_jsons,
        output_dir=args.output_dir,
        metadata_out=args.metadata_out,
        gap_padding_mode=args.gap_padding_mode,
        fixed_gap_bp=args.fixed_gap_bp,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
