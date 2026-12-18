"""Unit tests for canonical benchmark metrics and failure audit aggregation."""

import json
import math
from pathlib import Path
import pandas as pd
import pytest

from scripts.metrics.compute_benchmark_metrics import (
    compute_aunga_norm,
    compute_ccf,
    compute_lost_f1,
    parse_bgc_quast_report,
    parse_quast_report,
    summarize_sample_metrics,
)
from workflow.common import write_failure_audit_tsv


def test_canonical_scalar_metrics():
    assert compute_aunga_norm(1000.0, 200000.0) == pytest.approx(0.005)
    assert math.isnan(compute_aunga_norm(1000.0, 0.0))
    assert math.isnan(compute_aunga_norm(1000.0, -5.0))
    assert math.isnan(compute_aunga_norm(None, 100.0))

    assert compute_lost_f1(39, 21) == 18.0
    assert math.isnan(compute_lost_f1(None, 21))

    assert compute_ccf(30, 21, 39) == pytest.approx(0.5)
    assert compute_ccf(18, 21, 39) == pytest.approx(-3.0 / 18.0)
    # Gap <= 0 strictly returns NaN
    assert math.isnan(compute_ccf(25, 21, 21))
    assert math.isnan(compute_ccf(25, 22, 20))


def test_parse_quast_vertical_and_transposed_match(sample_quast_report_tsv: Path, sample_quast_transposed_tsv: Path):
    q_vert = parse_quast_report(sample_quast_report_tsv, ref_label="Reference")
    q_trans = parse_quast_report(sample_quast_transposed_tsv, ref_label="Reference")

    assert set(q_vert.keys()) == set(q_trans.keys()) == {"Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"}
    for asm in q_vert:
        assert q_vert[asm]["N50"] == pytest.approx(q_trans[asm]["N50"])
        assert q_vert[asm]["auNGA_norm"] == pytest.approx(q_trans[asm]["auNGA_norm"])

    assert q_vert["Reference"]["auNGA_norm"] == pytest.approx(1.0)
    assert q_vert["Multi-CSAR"]["auNGA_norm"] == pytest.approx(0.22)
    assert q_vert["Target"]["Total length"] == pytest.approx(980000.0)


def test_parse_bgc_quast_and_conservation_check(tmp_path: Path, sample_bgc_quast_report_tsv: Path):
    parsed = parse_bgc_quast_report(sample_bgc_quast_report_tsv)
    assert parsed["Reference"]["F_single"] == 10.0
    assert parsed["GSA"]["F_single"] == 9.0
    assert parsed["Target"]["F_single"] == 2.0
    assert parsed["Multi-CSAR"]["F_single"] == 7.0
    assert parsed["Multi-CSAR"]["F_multi"] == 1.0
    assert parsed["Multi-CSAR"]["Partial"] == 1.0
    assert parsed["Multi-CSAR"]["Missed"] == 1.0

    # Conservation violation raises ValueError
    corrupt = tmp_path / "corrupt_bgc.tsv"
    corrupt.write_text(
        "file_label\tReference\tTarget\n"
        "# BGCs\t10\t10\n"
        "# full ref. BGCs\t10\t3\n"
        "# full ref. BGCs, single-contig\t10\t2\n"
        "# full ref. BGCs, multi-contig\t0\t1\n"
        "# partial ref. BGCs\t0\t5\n"
        "# missed ref. BGCs\t0\t99\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="conservation"):
        parse_bgc_quast_report(corrupt)


def test_summarize_sample_metrics_and_failure_audit(
    tmp_path: Path,
    sample_quast_report_tsv: Path,
    sample_bgc_quast_report_tsv: Path,
):
    rows = summarize_sample_metrics(
        condition_id="default",
        sample_id="org1",
        group="marine",
        quast_tsv=sample_quast_report_tsv,
        bgc_quast_tsv=sample_bgc_quast_report_tsv,
    )
    by_asm = {r["assembly"]: r for r in rows}
    assert by_asm["Target"]["LostF1"] == pytest.approx(7.0)  # 9 - 2
    assert by_asm["Multi-CSAR"]["CCF"] == pytest.approx((7.0 - 2.0) / (9.0 - 2.0))
    assert by_asm["Medusa"]["auNGA_norm"] == pytest.approx(0.095)

    # Failure audit aggregation
    st1 = tmp_path / "s1.json"
    st2 = tmp_path / "s2.json"
    st1.write_text(json.dumps({
        "condition_id": "c1", "sample_id": "org1", "scaffolder": "multicsar",
        "status": "SUCCESS", "exit_code": 0, "wall_seconds": 12.3,
        "output_bytes": 1000, "output_sha256": "sha256:" + "a" * 64, "stderr_tail": "",
    }), encoding="utf-8")
    st2.write_text(json.dumps({
        "condition_id": "c1", "sample_id": "org2", "scaffolder": "ragout",
        "status": "TIMEOUT", "exit_code": 124, "wall_seconds": 3600.0,
        "output_bytes": 0, "output_sha256": "sha256:unavailable", "stderr_tail": "timed out",
    }), encoding="utf-8")
    audit_tsv = tmp_path / "failure_audit.tsv"
    write_failure_audit_tsv([st1, st2], audit_tsv)
    df = pd.read_csv(audit_tsv, sep="\t")
    assert len(df) == 2
    assert set(df["status"]) == {"SUCCESS", "TIMEOUT"}


def test_parse_real_bgc_quast_v1_1_0_full_layout_and_compare_samples(
    tmp_path: Path,
    sample_quast_transposed_tsv: Path,
):
    from scripts.reporting.generate_plots import generate_sample_plots

    # Anonymized fixture matching the full BGC-QUAST v1.1.0 compare-to-reference report.tsv row layout
    full_ref_report = tmp_path / "real_v110_compare_ref_report.tsv"
    full_ref_report.write_text(
        "file_label\tReference\tGSA\tTarget\tMedusa\tMulti-CSAR\tRagout\n"
        "Genome mining tool\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\n"
        "# BGCs filtered by length\t0\t0\t0\t0\t0\t0\n"
        "# BGCs\t12\t12\t13\t12\t12\t10\n"
        "# BGCs (NRPS)\t2\t2\t3\t2\t2\t2\n"
        "# BGCs (PKS)\t2\t2\t1\t2\t2\t1\n"
        "# BGCs (complete)\t12\t12\t7\t9\t11\t8\n"
        "# BGCs (incomplete)\t0\t0\t6\t3\t1\t2\n"
        "# BGCs (NRPS, complete)\t2\t2\t1\t1\t2\t1\n"
        "# BGCs (NRPS, incomplete)\t0\t0\t2\t1\t0\t1\n"
        "Total BGC span in bp\t433912\t433912\t364219\t390000\t420100\t350000\n"
        "Mean BGC length in bp\t36159.3\t36159.3\t28016.8\t32500.0\t35008.3\t35000.0\n"
        "# full ref. BGCs\t12\t12\t6\t8\t10\t7\n"
        "# full ref. BGCs (complete)\t12\t12\t6\t8\t10\t7\n"
        "# full ref. BGCs, single-contig\t12\t12\t6\t7\t9\t6\n"
        "# full ref. BGCs, single-contig (NRPS)\t2\t2\t1\t1\t2\t1\n"
        "# full ref. BGCs, single-contig (complete)\t12\t12\t6\t7\t9\t6\n"
        "# full ref. BGCs, multi-contig\t0\t0\t0\t1\t1\t1\n"
        "# full ref. BGCs, multi-contig (complete)\t0\t0\t0\t1\t1\t1\n"
        "# partial ref. BGCs\t0\t0\t4\t3\t2\t3\n"
        "# partial ref. BGCs (complete)\t0\t0\t4\t3\t2\t3\n"
        "# missed ref. BGCs\t0\t0\t2\t1\t0\t2\n"
        "# missed ref. BGCs (complete)\t0\t0\t2\t1\t0\t2\n"
        "Ref. BGC recovery rate\t1.00\t1.00\t0.83\t0.92\t1.00\t0.83\n"
        "Ref. BGC recovery rate (complete)\t1.00\t1.00\t0.83\t0.92\t1.00\t0.83\n"
        "# product type mismatches to ref.\t0\t0\t0\t0\t0\t0\n"
        "# unmapped BGCs to ref.\t0\t0\t0\t0\t0\t0\n",
        encoding="utf-8",
    )

    parsed = parse_bgc_quast_report(full_ref_report, strict_conservation=True, ref_label="Reference")
    assert parsed["Reference"]["F_single"] == 12.0
    assert parsed["GSA"]["F_single"] == 12.0
    assert parsed["Target"]["F_single"] == 6.0
    assert parsed["Multi-CSAR"]["F_single"] == 9.0
    assert parsed["Multi-CSAR"]["F_multi"] == 1.0
    assert parsed["Multi-CSAR"]["Partial"] == 2.0
    assert parsed["Multi-CSAR"]["Missed"] == 0.0
    assert parsed["Medusa"]["Recovery_Rate"] == pytest.approx(0.92)

    rows = summarize_sample_metrics(
        condition_id="CAMI2_PANEL_15",
        sample_id="org_v110",
        group="marine",
        quast_tsv=sample_quast_transposed_tsv,
        bgc_quast_tsv=full_ref_report,
    )
    by_asm = {r["assembly"]: r for r in rows}
    assert by_asm["Target"]["LostF1"] == pytest.approx(6.0)
    assert by_asm["Multi-CSAR"]["CCF"] == pytest.approx((9.0 - 6.0) / (12.0 - 6.0))
    assert math.isnan(by_asm["Reference"]["CCF"])

    # compare-samples layout (no reference rows) should parse and plot cleanly without crashing
    cmp_samples_report = tmp_path / "real_v110_compare_samples_report.tsv"
    cmp_samples_report.write_text(
        "file_label\tGSA\tTarget\tMedusa\tMulti-CSAR\tRagout\n"
        "Genome mining tool\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\tantiSMASH\n"
        "# BGCs filtered by length\t0\t0\t0\t0\t0\n"
        "# BGCs\t6\t6\t5\t6\t5\n"
        "# BGCs (complete)\t2\t1\t2\t2\t1\n"
        "# BGCs (incomplete)\t4\t5\t3\t4\t4\n"
        "Total BGC span in bp\t175878\t166555\t170000\t174000\t160000\n"
        "Mean BGC length in bp\t29313.0\t27759.2\t34000.0\t29000.0\t32000.0\n",
        encoding="utf-8",
    )
    cmp_rows = summarize_sample_metrics(
        condition_id="CAMI2_PANEL_15",
        sample_id="org_noref",
        group="marine",
        quast_tsv=sample_quast_transposed_tsv,
        bgc_quast_tsv=cmp_samples_report,
    )
    cmp_by_asm = {r["assembly"]: r for r in cmp_rows}
    assert cmp_by_asm["Multi-CSAR"]["Raw_BGCs"] == 6.0
    assert math.isnan(cmp_by_asm["Multi-CSAR"]["LostF1"])
    assert math.isnan(cmp_by_asm["Multi-CSAR"]["CCF"])

    plots_manifest = generate_sample_plots(
        condition_id="CAMI2_PANEL_15",
        sample_id="org_noref",
        quast_transposed_tsv=sample_quast_transposed_tsv,
        bgc_quast_tsv=cmp_samples_report,
        output_dir=tmp_path / "plots_noref",
    )
    assert not (tmp_path / "plots_noref" / "bar_bgc_4state.png").exists()
    assert len(plots_manifest["plots"]) >= 4
