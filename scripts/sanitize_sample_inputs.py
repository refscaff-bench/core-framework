#!/usr/bin/env python3
"""Step 1 non-mutating input sanitizer and deterministic panel_top_k guide slicer."""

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
from scripts.run_scaffolder_isolated import discover_guide_fastas
from workflow.common import StepMetadataBuilder, collect_file_hash, utc_now_iso


def run_sanitization(
    *,
    condition_id: str,
    sample_id: str,
    target_fasta: str | Path,
    guides_dir: str | Path,
    output_dir: str | Path,
    metadata_out: str | Path,
    reference_fasta: str | Path | None = None,
    gsa_fasta: str | Path | None = None,
    panel_top_k: int | None = None,
    allowed_chars: str = "ATCGN",
    replace_char: str = "N",
) -> dict[str, Any]:
    """Sanitize sample FASTAs into isolated output_dir and emit Step 1 provenance."""
    out_dir = Path(output_dir)
    out_guides = out_dir / "guides"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_guides.mkdir(parents=True, exist_ok=True)

    target_out = out_dir / "target.fasta"
    target_report = sanitize_fasta_file(
        input_path=target_fasta,
        output_path=target_out,
        allowed_chars=allowed_chars,
        replace_char=replace_char,
    )

    ref_out_str = ""
    if reference_fasta:
        ref_out = out_dir / "reference.fasta"
        sanitize_fasta_file(
            input_path=reference_fasta,
            output_path=ref_out,
            allowed_chars=allowed_chars,
            replace_char=replace_char,
        )
        ref_out_str = str(ref_out)

    gsa_out_str = ""
    if gsa_fasta:
        gsa_out = out_dir / "gsa.fasta"
        sanitize_fasta_file(
            input_path=gsa_fasta,
            output_path=gsa_out,
            allowed_chars=allowed_chars,
            replace_char=replace_char,
        )
        gsa_out_str = str(gsa_out)

    selected_guides = discover_guide_fastas(Path(guides_dir), panel_top_k=panel_top_k)
    sanitized_guides: list[dict[str, str]] = []
    for gf in selected_guides:
        g_out = out_guides / f"{gf.stem}.fasta"
        sanitize_fasta_file(
            input_path=gf,
            output_path=g_out,
            allowed_chars=allowed_chars,
            replace_char=replace_char,
        )
        sanitized_guides.append(
            {
                "source_path": str(gf),
                "source_sha256": collect_file_hash(gf),
                "sanitized_path": str(g_out),
                "sanitized_sha256": collect_file_hash(g_out),
            }
        )

    manifest = {
        "generated_at_utc": utc_now_iso(),
        "condition_id": condition_id,
        "sample_id": sample_id,
        "panel_top_k": panel_top_k,
        "target_fasta": str(target_out),
        "target_sha256": collect_file_hash(target_out),
        "reference_fasta": ref_out_str,
        "reference_sha256": collect_file_hash(ref_out_str) if ref_out_str else "",
        "gsa_fasta": gsa_out_str,
        "gsa_sha256": collect_file_hash(gsa_out_str) if gsa_out_str else "",
        "guides_dir": str(out_guides),
        "guides": sanitized_guides,
        "target_report": target_report,
    }
    manifest_path = out_dir / "sanitization_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    builder = StepMetadataBuilder(step_number=1, metadata_dir=out_dir)
    builder.set_inputs(
        {
            "target_fasta": target_fasta,
            "reference_fasta": reference_fasta if reference_fasta else None,
            "gsa_fasta": gsa_fasta if gsa_fasta else None,
        }
    )
    builder.set_parameters(
        {
            "condition_id": condition_id,
            "sample_id": sample_id,
            "panel_top_k": panel_top_k,
            "allowed_alphabet": allowed_chars,
            "replace_char": replace_char,
        }
    )
    builder.add_output_file(target_out)
    builder.add_output_file(manifest_path)
    builder.add_sample_result(
        condition_id,
        sample_id,
        {"status": "success", "guide_count": len(sanitized_guides)},
    )
    builder.auto_determine_status()
    builder.auto_set_summary()
    builder.write(metadata_out)
    return manifest


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Sanitize input FASTAs for one condition x sample.")
    p.add_argument("--condition-id", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--target-fasta", required=True)
    p.add_argument("--guides-dir", required=True)
    p.add_argument("--reference-fasta", default=None)
    p.add_argument("--gsa-fasta", default=None)
    p.add_argument("--panel-top-k", type=int, default=None)
    p.add_argument("--allowed", default="ATCGN")
    p.add_argument("--replace-with", default="N")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--metadata-out", required=True)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    run_sanitization(
        condition_id=args.condition_id,
        sample_id=args.sample_id,
        target_fasta=args.target_fasta,
        guides_dir=args.guides_dir,
        output_dir=args.output_dir,
        metadata_out=args.metadata_out,
        reference_fasta=args.reference_fasta,
        gsa_fasta=args.gsa_fasta,
        panel_top_k=args.panel_top_k,
        allowed_chars=args.allowed,
        replace_char=args.replace_with,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
