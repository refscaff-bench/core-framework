#!/usr/bin/env python3
"""Canonical QUAST v5.3.0 & BGC-QUAST v1.1.0 metric parser and calculator."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from workflow.common import write_failure_audit_tsv

BGC_ROW_MAP = {
    "# BGCs": "Raw_BGCs",
    "# full ref. BGCs": "Full_Ref_BGCs",
    "# full ref. BGCs, single-contig": "F_single",
    "# full ref. BGCs, multi-contig": "F_multi",
    "# partial ref. BGCs": "Partial",
    "# missed ref. BGCs": "Missed",
    "Total BGC span in bp": "Total_BGC_Span_bp",
    "Mean BGC length in bp": "Mean_BGC_Length_bp",
    "Ref. BGC recovery rate": "Recovery_Rate",
}


def _to_float(val: Any) -> float:
    if val is None:
        return float("nan")
    if isinstance(val, (int, float)):
        return float(val)
    text = str(val).strip().replace(",", "")
    if not text or text in ("-", "NA", "NaN", "nan", "None"):
        return float("nan")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def compute_aunga_norm(assembly_aunga: Any, ref_aunga: Any) -> float:
    """Canonical normalized contiguity: auNGA(Assembly) / auNGA(Ref)."""
    asm = _to_float(assembly_aunga)
    ref = _to_float(ref_aunga)
    if math.isnan(asm) or math.isnan(ref) or ref <= 0.0:
        return float("nan")
    return asm / ref


def compute_lost_f1(gsa_f_single: Any, target_f_single: Any) -> float:
    """Canonical BGC integrity loss: LostF1 = GSA_full_single - MH_full_single."""
    gsa = _to_float(gsa_f_single)
    tgt = _to_float(target_f_single)
    if math.isnan(gsa) or math.isnan(tgt):
        return float("nan")
    return gsa - tgt


def compute_ccf(
    scaffolded_f_single: Any,
    target_f_single: Any,
    gsa_f_single: Any,
) -> float:
    """Canonical GSA Ceiling Closure Fraction (defined only when GSA - Target > 0)."""
    scaf = _to_float(scaffolded_f_single)
    tgt = _to_float(target_f_single)
    gsa = _to_float(gsa_f_single)
    if math.isnan(scaf) or math.isnan(tgt) or math.isnan(gsa):
        return float("nan")
    gap = gsa - tgt
    if gap <= 0.0:
        return float("nan")
    return (scaf - tgt) / gap


def parse_quast_report(
    tsv_path: str | Path,
    ref_label: str = "Reference",
) -> dict[str, dict[str, float]]:
    """Parse QUAST report.tsv or transposed_report.tsv into {assembly: {metric: float}}."""
    path = Path(tsv_path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"QUAST report missing or empty: {path}")

    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t") if row and any(c.strip() for c in row)]

    if len(rows) < 2:
        raise ValueError(f"QUAST report has insufficient rows: {path}")

    header = [h.strip() for h in rows[0]]
    is_transposed = (
        path.name.startswith("transposed")
        or ("N50" in header)
        or ("auNGA" in header)
        or ("# contigs" in header)
    )

    metrics_by_asm: dict[str, dict[str, float]] = {}
    if is_transposed:
        metric_names = header[1:]
        for row in rows[1:]:
            asm = row[0].strip()
            vals = {m: _to_float(row[i + 1] if i + 1 < len(row) else None) for i, m in enumerate(metric_names)}
            metrics_by_asm[asm] = vals
    else:
        asm_names = header[1:]
        metrics_by_asm = {asm: {} for asm in asm_names}
        for row in rows[1:]:
            metric_name = row[0].strip()
            for i, asm in enumerate(asm_names):
                metrics_by_asm[asm][metric_name] = _to_float(row[i + 1] if i + 1 < len(row) else None)

    ref_aunga = metrics_by_asm.get(ref_label, {}).get("auNGA", float("nan"))
    for asm, mdict in metrics_by_asm.items():
        mdict["auNGA_norm"] = compute_aunga_norm(mdict.get("auNGA"), ref_aunga)

    return metrics_by_asm


def parse_bgc_quast_report(
    tsv_path: str | Path,
    strict_conservation: bool = True,
    ref_label: str = "Reference",
) -> dict[str, dict[str, float]]:
    """Parse BGC-QUAST v1.1.0 report.tsv and verify 4-state BGC conservation."""
    path = Path(tsv_path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"BGC-QUAST report missing or empty: {path}")

    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t") if row and any(c.strip() for c in row)]

    if len(rows) < 2:
        raise ValueError(f"BGC-QUAST report has insufficient rows: {path}")

    header = [h.strip() for h in rows[0]]
    asm_names = header[1:]
    parsed: dict[str, dict[str, float]] = {asm: {} for asm in asm_names}

    for row in rows[1:]:
        raw_label = row[0].strip()
        short_key = BGC_ROW_MAP.get(raw_label)
        if not short_key:
            continue
        for i, asm in enumerate(asm_names):
            parsed[asm][short_key] = _to_float(row[i + 1] if i + 1 < len(row) else None)

    if strict_conservation:
        gt_bgcs = parsed.get(ref_label, {}).get("Raw_BGCs", float("nan"))
        for asm, vals in parsed.items():
            fs = vals.get("F_single", float("nan"))
            fm = vals.get("F_multi", float("nan"))
            full_ref = vals.get("Full_Ref_BGCs", float("nan"))
            if not math.isnan(fs) and not math.isnan(fm) and not math.isnan(full_ref):
                if abs((fs + fm) - full_ref) > 1e-6:
                    raise ValueError(
                        f"BGC-QUAST conservation failed for '{asm}': "
                        f"F_single({fs}) + F_multi({fm}) != Full_Ref_BGCs({full_ref})"
                    )
            pt = vals.get("Partial", float("nan"))
            ms = vals.get("Missed", float("nan"))
            if not math.isnan(gt_bgcs) and all(not math.isnan(v) for v in (fs, fm, pt, ms)):
                total_4state = fs + fm + pt + ms
                if abs(total_4state - gt_bgcs) > 1e-6:
                    raise ValueError(
                        f"BGC-QUAST 4-state conservation failed for '{asm}': "
                        f"F_single+F_multi+Partial+Missed={total_4state} != GT_BGCs({gt_bgcs})"
                    )

    return parsed


def summarize_sample_metrics(
    condition_id: str,
    sample_id: str,
    group: str,
    quast_tsv: str | Path | None = None,
    bgc_quast_tsv: str | Path | None = None,
    ref_label: str = "Reference",
    gsa_label: str = "GSA",
    target_label: str = "Target",
) -> list[dict[str, Any]]:
    """Combine QUAST and BGC-QUAST metrics for one (condition_id, sample_id) into tidy rows."""
    q_data = parse_quast_report(quast_tsv, ref_label=ref_label) if quast_tsv is not None else {}
    b_data = parse_bgc_quast_report(bgc_quast_tsv, ref_label=ref_label) if bgc_quast_tsv is not None else {}

    assemblies = list(dict.fromkeys(list(q_data.keys()) + list(b_data.keys())))
    gsa_fs = b_data.get(gsa_label, {}).get("F_single", float("nan"))
    tgt_fs = b_data.get(target_label, {}).get("F_single", float("nan"))
    lost_f1 = compute_lost_f1(gsa_fs, tgt_fs)

    rows: list[dict[str, Any]] = []
    for asm in assemblies:
        qm = q_data.get(asm, {})
        bm = b_data.get(asm, {})
        ccf = (
            compute_ccf(bm.get("F_single"), tgt_fs, gsa_fs)
            if asm not in (ref_label, gsa_label, target_label)
            else float("nan")
        )
        rows.append(
            {
                "condition_id": condition_id,
                "sample_id": sample_id,
                "group": group,
                "assembly": asm,
                "contigs": qm.get("# contigs", float("nan")),
                "total_length": qm.get("Total length", float("nan")),
                "N50": qm.get("N50", float("nan")),
                "NGA50": qm.get("NGA50", float("nan")),
                "auNGA": qm.get("auNGA", float("nan")),
                "auNGA_norm": qm.get("auNGA_norm", float("nan")),
                "genome_fraction_pct": qm.get("Genome fraction (%)", float("nan")),
                "misassemblies": qm.get("# misassemblies", float("nan")),
                "ns_per_100kbp": qm.get("# N's per 100 kbp", float("nan")),
                "Raw_BGCs": bm.get("Raw_BGCs", float("nan")),
                "F_single": bm.get("F_single", float("nan")),
                "F_multi": bm.get("F_multi", float("nan")),
                "Partial": bm.get("Partial", float("nan")),
                "Missed": bm.get("Missed", float("nan")),
                "LostF1": lost_f1,
                "CCF": ccf,
            }
        )
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="RefScaff-Bench canonical metrics & audit CLI.")
    parser.add_argument("--job-status-jsons", nargs="+", default=[], help="job_status.json files to aggregate")
    parser.add_argument("--failure-audit-tsv", default=None, help="Output path for failure_audit.tsv")
    args = parser.parse_args(argv)

    if args.failure_audit_tsv and args.job_status_jsons:
        write_failure_audit_tsv(args.job_status_jsons, args.failure_audit_tsv)
    return 0


if __name__ == "__main__":
    sys.exit(main())
