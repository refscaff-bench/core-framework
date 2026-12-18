#!/usr/bin/env python3
"""Non-mutating FASTA sanitizer, header prefixer, and Exp 03 gap-padding normalizer."""

from __future__ import annotations

import argparse
import collections
import json
import os
from pathlib import Path
import re
import sys
from typing import Any

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from workflow.common import collect_file_hash, utc_now_iso


def normalize_scaffold_gaps(
    seq: str,
    fixed_gap_bp: int = 100,
    min_gap_run: int = 10,
) -> tuple[str, int]:
    """Replace contiguous N/n runs of length >= min_gap_run with fixed_gap_bp Ns."""
    if fixed_gap_bp < 1:
        raise ValueError(f"fixed_gap_bp must be >= 1, got {fixed_gap_bp}")
    if min_gap_run < 1:
        raise ValueError(f"min_gap_run must be >= 1, got {min_gap_run}")

    pattern = re.compile(rf"[Nn]{{{min_gap_run},}}")
    count = 0

    def _repl(_match: re.Match[str]) -> str:
        nonlocal count
        count += 1
        return "N" * fixed_gap_bp

    return pattern.sub(_repl, seq), count


def sanitize_fasta_file(
    input_path: str | Path,
    output_path: str | Path,
    allowed_chars: str = "ATCGN",
    replace_char: str = "N",
    header_prefix: str = "",
    gap_padding_mode: str = "native",
    fixed_gap_bp: int = 100,
    min_gap_run: int = 10,
    report_json: str | Path | None = None,
) -> dict[str, Any]:
    """Sanitize a FASTA file into output_path without mutating input_path."""
    in_path = Path(input_path)
    out_path = Path(output_path)

    if not in_path.is_file() or in_path.stat().st_size == 0:
        raise ValueError(f"Input FASTA missing or empty: {in_path}")

    if os.path.realpath(in_path) == os.path.realpath(out_path):
        raise ValueError("Refusing in-place sanitization: --input and --output must differ")

    if len(replace_char) != 1:
        raise ValueError(f"replace_char must be a single character, got {replace_char!r}")

    if gap_padding_mode not in ("native", "fixed"):
        raise ValueError(f"Invalid gap_padding_mode: {gap_padding_mode!r}")

    # Verify FASTA header before invoking SeqIO so raw non-FASTA text fails explicitly
    with in_path.open("r", encoding="utf-8") as fh:
        first_nonempty = ""
        for line in fh:
            s = line.strip()
            if s:
                first_nonempty = s
                break
        if not first_nonempty.startswith(">"):
            raise ValueError(f"Input file does not start with a FASTA '>' header: {in_path}")

    allowed_lower = {c.lower() for c in allowed_chars}
    illegal_counts: dict[str, int] = collections.Counter()
    cleaned_records: list[SeqRecord] = []
    gaps_normalized = 0
    total_bp = 0

    for record in SeqIO.parse(str(in_path), "fasta"):
        raw_seq = str(record.seq)
        if not raw_seq:
            continue

        chars = list(raw_seq)
        for idx, ch in enumerate(chars):
            if ch.lower() not in allowed_lower:
                illegal_counts[ch] += 1
                chars[idx] = replace_char
        seq_str = "".join(chars)

        if gap_padding_mode == "fixed":
            seq_str, norm_hits = normalize_scaffold_gaps(
                seq_str,
                fixed_gap_bp=fixed_gap_bp,
                min_gap_run=min_gap_run,
            )
            gaps_normalized += norm_hits

        old_id = record.id
        new_id = f"{header_prefix}{old_id}" if header_prefix else old_id
        if header_prefix:
            if record.description.startswith(old_id):
                new_desc = f"{new_id}{record.description[len(old_id):]}"
            else:
                new_desc = f"{new_id} {record.description}".strip()
        else:
            new_desc = record.description

        cleaned_records.append(
            SeqRecord(Seq(seq_str), id=new_id, name=new_id, description=new_desc)
        )
        total_bp += len(seq_str)

    if not cleaned_records or total_bp == 0:
        raise ValueError(f"No non-empty FASTA sequence records found in {in_path}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = out_path.with_name(f".{out_path.name}.tmp")
    try:
        with tmp_out.open("w", encoding="utf-8") as handle:
            SeqIO.write(cleaned_records, handle, "fasta")
        tmp_out.replace(out_path)
    finally:
        if tmp_out.exists():
            tmp_out.unlink()

    report: dict[str, Any] = {
        "generated_at_utc": utc_now_iso(),
        "input_path": str(in_path),
        "output_path": str(out_path),
        "input_sha256": collect_file_hash(in_path, strict=True),
        "output_sha256": collect_file_hash(out_path, strict=True),
        "records_count": len(cleaned_records),
        "total_bp": total_bp,
        "allowed_alphabet": allowed_chars,
        "replace_char": replace_char,
        "header_prefix": header_prefix,
        "gap_padding_mode": gap_padding_mode,
        "fixed_gap_bp": fixed_gap_bp if gap_padding_mode == "fixed" else None,
        "illegal_char_replacements": sum(illegal_counts.values()),
        "illegal_char_breakdown": dict(sorted(illegal_counts.items())),
        "gaps_normalized": gaps_normalized,
    }

    if report_json is not None:
        rp = Path(report_json)
        rp.parent.mkdir(parents=True, exist_ok=True)
        rp.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    return report


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Non-mutating FASTA sanitizer, header prefixer, and gap-padding normalizer."
    )
    parser.add_argument("--input", required=True, help="Input FASTA path (read-only)")
    parser.add_argument("--output", required=True, help="Cleaned output FASTA path")
    parser.add_argument("--report-json", default=None, help="Optional JSON sanitization summary path")
    parser.add_argument("--allowed", default="ATCGN", help="Allowed alphabet characters (default: ATCGN)")
    parser.add_argument("--replace-with", default="N", help="Replacement character (default: N)")
    parser.add_argument("--header-prefix", default="", help="Optional prefix added to every sequence ID")
    parser.add_argument(
        "--gap-padding-mode",
        choices=("native", "fixed"),
        default="native",
        help="Scaffold gap handling mode (default: native)",
    )
    parser.add_argument("--fixed-gap-bp", type=int, default=100, help="Target gap N length for fixed mode")
    parser.add_argument("--min-gap-run", type=int, default=10, help="Minimum N-run length treated as scaffold gap")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        sanitize_fasta_file(
            input_path=args.input,
            output_path=args.output,
            allowed_chars=args.allowed,
            replace_char=args.replace_with,
            header_prefix=args.header_prefix,
            gap_padding_mode=args.gap_padding_mode,
            fixed_gap_bp=args.fixed_gap_bp,
            min_gap_run=args.min_gap_run,
            report_json=args.report_json,
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
