"""Shared pytest fixtures and path setup for RefScaff-Bench core-framework."""

from pathlib import Path
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
for rel in ("", "workflow", "scripts", "scripts/metrics"):
    p = str(REPO_ROOT / rel)
    if p not in sys.path:
        sys.path.insert(0, p)


@pytest.fixture
def sample_fasta_with_iupac(tmp_path: Path) -> Path:
    """Create a synthetic multi-contig FASTA containing IUPAC codes and a 100-N gap."""
    fa = tmp_path / "target_raw.fasta"
    fa.write_text(
        ">ctg1 len=30\n"
        "ATGCGTACRYKMSWBDHVATGCGTACGTAA\n"
        ">ctg2 scaffold_gap\n"
        + ("ACGT" * 5)
        + ("N" * 100)
        + ("TGCA" * 5)
        + "\n"
        ">ctg3 single_n\n"
        "AAACCCGGGTTTANAAACCCGGGTTT\n",
        encoding="utf-8",
    )
    return fa


@pytest.fixture
def sample_quast_report_tsv(tmp_path: Path) -> Path:
    """Create a synthetic QUAST v5.3.0 vertical report.tsv."""
    p = tmp_path / "report.tsv"
    p.write_text(
        "Assembly\tReference\tTarget\tMedusa\tMulti-CSAR\tRagout\n"
        "# contigs\t1\t45\t12\t6\t8\n"
        "Total length\t1,000,000\t980,000\t981,000\t980,500\t850,000\n"
        "N50\t1,000,000\t25,000\t120,000\t250,000\t180,000\n"
        "NGA50\t1,000,000\t22,000\t110,000\t240,000\t160,000\n"
        "Genome fraction (%)\t100.000\t95.120\t95.100\t95.110\t82.300\n"
        "# misassemblies\t0\t2\t15\t4\t9\n"
        "# N's per 100 kbp\t0.00\t0.00\t101.90\t50.99\t4120.50\n"
        "auNGA\t1,000,000.0\t20,000.0\t95,000.0\t220,000.0\t140,000.0\n",
        encoding="utf-8",
    )
    return p


@pytest.fixture
def sample_quast_transposed_tsv(tmp_path: Path) -> Path:
    """Create a synthetic QUAST v5.3.0 transposed_report.tsv matching report.tsv."""
    p = tmp_path / "transposed_report.tsv"
    p.write_text(
        "Assembly\t# contigs\tTotal length\tN50\tNGA50\tGenome fraction (%)\t# misassemblies\t# N's per 100 kbp\tauNGA\n"
        "Reference\t1\t1,000,000\t1,000,000\t1,000,000\t100.000\t0\t0.00\t1,000,000.0\n"
        "Target\t45\t980,000\t25,000\t22,000\t95.120\t2\t0.00\t20,000.0\n"
        "Medusa\t12\t981,000\t120,000\t110,000\t95.100\t15\t101.90\t95,000.0\n"
        "Multi-CSAR\t6\t980,500\t250,000\t240,000\t95.110\t4\t50.99\t220,000.0\n"
        "Ragout\t8\t850,000\t180,000\t160,000\t82.300\t9\t4120.50\t140,000.0\n",
        encoding="utf-8",
    )
    return p


@pytest.fixture
def sample_bgc_quast_report_tsv(tmp_path: Path) -> Path:
    """Create a synthetic BGC-QUAST v1.1.0 report.tsv with exact 4-state rows."""
    p = tmp_path / "bgc_report.tsv"
    p.write_text(
        "file_label\tReference\tGSA\tTarget\tMedusa\tMulti-CSAR\tRagout\n"
        "Genome mining tool\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\n"
        "# BGCs\t10\t10\t14\t11\t10\t9\n"
        "# full ref. BGCs\t10\t9\t3\t6\t8\t4\n"
        "# full ref. BGCs, single-contig\t10\t9\t2\t5\t7\t3\n"
        "# full ref. BGCs, multi-contig\t0\t0\t1\t1\t1\t1\n"
        "# partial ref. BGCs\t0\t1\t5\t3\t1\t3\n"
        "# missed ref. BGCs\t0\t0\t2\t1\t1\t3\n"
        "Total BGC span in bp\t250000\t248000\t120000\t180000\t215000\t140000\n"
        "Mean BGC length in bp\t25000.0\t24800.0\t8571.4\t16363.6\t21500.0\t15555.6\n"
        "Ref. BGC recovery rate\t1.00\t1.00\t0.80\t0.90\t0.90\t0.70\n",
        encoding="utf-8",
    )
    return p
