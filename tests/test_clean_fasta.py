"""Unit tests for scripts/clean_fasta.py."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

from Bio import SeqIO

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "clean_fasta.py"


def test_iupac_replacement_exits_zero_and_preserves_input(tmp_path: Path, sample_fasta_with_iupac: Path):
    before_sha = hashlib.sha256(sample_fasta_with_iupac.read_bytes()).hexdigest()
    out_fa = tmp_path / "cleaned.fasta"
    report_json = tmp_path / "report.json"

    res = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--input",
            str(sample_fasta_with_iupac),
            "--output",
            str(out_fa),
            "--report-json",
            str(report_json),
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    assert hashlib.sha256(sample_fasta_with_iupac.read_bytes()).hexdigest() == before_sha

    records = list(SeqIO.parse(out_fa, "fasta"))
    assert len(records) == 3
    # RYKMSWBDHV (10 chars) replaced with N
    assert str(records[0].seq) == "ATGCGTAC" + ("N" * 10) + "ATGCGTACGTAA"

    report = json.loads(report_json.read_text(encoding="utf-8"))
    assert report["illegal_char_replacements"] == 10
    assert report["records_count"] == 3
    assert report["input_sha256"].startswith("sha256:") and len(report["input_sha256"]) == 71
    assert report["output_sha256"].startswith("sha256:") and len(report["output_sha256"]) == 71


def test_header_prefix_and_fixed_gap_normalization(tmp_path: Path, sample_fasta_with_iupac: Path):
    out_fa = tmp_path / "norm.fasta"
    res = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--input",
            str(sample_fasta_with_iupac),
            "--output",
            str(out_fa),
            "--header-prefix",
            "ref0__",
            "--gap-padding-mode",
            "fixed",
            "--fixed-gap-bp",
            "250",
            "--min-gap-run",
            "10",
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    records = list(SeqIO.parse(out_fa, "fasta"))
    assert records[0].id == "ref0__ctg1"
    assert records[0].description == "ref0__ctg1 len=30"
    # 100-N scaffold gap expanded to 250 Ns
    assert str(records[1].seq) == ("ACGT" * 5) + ("N" * 250) + ("TGCA" * 5)
    # Single internal N preserved
    assert str(records[2].seq) == "AAACCCGGGTTTANAAACCCGGGTTT"


def test_refuses_in_place_and_empty_or_invalid_fasta(tmp_path: Path, sample_fasta_with_iupac: Path):
    same = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--input",
            str(sample_fasta_with_iupac),
            "--output",
            str(sample_fasta_with_iupac),
        ],
        capture_output=True,
        text=True,
    )
    assert same.returncode != 0

    empty_fa = tmp_path / "empty.fasta"
    empty_fa.write_text("", encoding="utf-8")
    out_empty = tmp_path / "out_empty.fasta"
    bad1 = subprocess.run(
        [sys.executable, str(SCRIPT), "--input", str(empty_fa), "--output", str(out_empty)],
        capture_output=True,
        text=True,
    )
    assert bad1.returncode != 0
    assert not out_empty.exists()

    not_fa = tmp_path / "not_fasta.txt"
    not_fa.write_text("ATCGATCG\n", encoding="utf-8")
    bad2 = subprocess.run(
        [sys.executable, str(SCRIPT), "--input", str(not_fa), "--output", str(out_empty)],
        capture_output=True,
        text=True,
    )
    assert bad2.returncode != 0
