#!/usr/bin/env python3
"""Global summary table, provenance ledger, and offline self-contained HTML reporter."""

from __future__ import annotations

import argparse
import base64
import html
import json
from pathlib import Path
import sys
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.metrics.compute_benchmark_metrics import summarize_sample_metrics
from workflow.common import (
    StepMetadataBuilder,
    assemble_run_provenance,
    collect_file_hash,
    utc_now_iso,
    write_failure_audit_tsv,
)
from workflow.config_validator import load_and_validate_config, load_and_validate_manifest

QUAST_TABLE_COLUMNS = [
    "condition_id",
    "sample_id",
    "group",
    "assembly",
    "contigs",
    "total_length",
    "N50",
    "NGA50",
    "auNGA",
    "auNGA_norm",
    "genome_fraction_pct",
    "misassemblies",
    "ns_per_100kbp",
]

BGC_TABLE_COLUMNS = [
    "condition_id",
    "sample_id",
    "group",
    "assembly",
    "Raw_BGCs",
    "F_single",
    "F_multi",
    "Partial",
    "Missed",
    "LostF1",
    "CCF",
]


def _render_html_table(df: pd.DataFrame, max_rows: int = 200) -> str:
    if df.empty:
        return "<p><em>No rows recorded.</em></p>"
    view = df.head(max_rows)
    headers = "".join(f"<th>{html.escape(str(c))}</th>" for c in view.columns)
    body_rows: list[str] = []
    for _, row in view.iterrows():
        cells: list[str] = []
        for col in view.columns:
            val = row[col]
            if isinstance(val, float):
                txt = "NaN" if pd.isna(val) else f"{val:.4g}"
            else:
                txt = "" if pd.isna(val) else str(val)
            cells.append(f"<td>{html.escape(txt)}</td>")
        body_rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{headers}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"


def _embed_png_figures(plot_manifests: list[str | Path]) -> str:
    cards: list[str] = []
    for mp in plot_manifests:
        p = Path(mp)
        if not p.is_file():
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        for item in data.get("plots", []):
            img_path = Path(item["path"])
            if not img_path.is_file():
                continue
            b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
            caption = f"{item.get('condition_id', '')} / {item.get('sample_id', '')} - {item.get('name', img_path.name)}"
            cards.append(
                "<figure class='plot-card'>"
                f"<img src='data:image/png;base64,{b64}' alt='{html.escape(caption)}' />"
                f"<figcaption>{html.escape(caption)}</figcaption>"
                "</figure>"
            )
    return "<div class='plot-grid'>" + "".join(cards) + "</div>" if cards else "<p><em>No figures generated.</em></p>"


def generate_global_outputs(
    config_path: str | Path,
    quast_entries: list[dict[str, Any]],
    bgc_entries: list[dict[str, Any]],
    status_json_paths: list[str | Path],
    step_metadata_paths: list[str | Path],
    plot_manifests: list[str | Path],
    results_dir: str | Path,
) -> dict[str, Path]:
    """Generate TSV/CSV/JSON summary exports, failure audit, provenance, and offline HTML."""
    cfg_path = Path(config_path)
    cfg = load_and_validate_config(cfg_path)
    manifest_raw = Path(cfg["paths"]["samples_tsv"])
    manifest_path = manifest_raw if manifest_raw.is_absolute() else (cfg_path.parent / manifest_raw)
    manifest_rows = load_and_validate_manifest(manifest_path, config=cfg, check_paths=False)
    group_lookup = {r["sample_id"]: r["group"] for r in manifest_rows}

    res_root = Path(results_dir)
    tables_dir = res_root / "summary_tables"
    prov_dir = res_root / "provenance"
    report_dir = res_root / "report"
    tables_dir.mkdir(parents=True, exist_ok=True)
    prov_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    bgc_map: dict[tuple[str, str], Path] = {
        (e["condition_id"], e["sample_id"]): Path(e["path"])
        for e in bgc_entries
        if e.get("path") and Path(e["path"]).is_file()
    }

    combined_rows: list[dict[str, Any]] = []
    for qe in quast_entries:
        cid = qe["condition_id"]
        sid = qe["sample_id"]
        group = qe.get("group") or group_lookup.get(sid, "unknown")
        q_path = Path(qe["path"])
        if not q_path.is_file():
            continue
        b_path = bgc_map.get((cid, sid))
        combined_rows.extend(
            summarize_sample_metrics(
                condition_id=cid,
                sample_id=sid,
                group=group,
                quast_tsv=q_path,
                bgc_quast_tsv=b_path,
            )
        )

    df_all = pd.DataFrame(combined_rows)
    df_quast = df_all[QUAST_TABLE_COLUMNS].copy() if not df_all.empty else pd.DataFrame(columns=QUAST_TABLE_COLUMNS)

    quast_tsv_out = tables_dir / "quast_metrics.tsv"
    quast_csv_out = tables_dir / "quast_metrics.csv"
    df_quast.to_csv(quast_tsv_out, sep="\t", index=False, na_rep="NaN")
    df_quast.to_csv(quast_csv_out, index=False, na_rep="NaN")

    written: dict[str, Path] = {
        "quast_metrics_tsv": quast_tsv_out,
        "quast_metrics_csv": quast_csv_out,
    }

    df_bgc = pd.DataFrame(columns=BGC_TABLE_COLUMNS)
    if cfg["mining"]["enabled"]:
        df_bgc = df_all[BGC_TABLE_COLUMNS].copy() if not df_all.empty else pd.DataFrame(columns=BGC_TABLE_COLUMNS)
        bgc_tsv_out = tables_dir / "bgc_metrics.tsv"
        bgc_csv_out = tables_dir / "bgc_metrics.csv"
        df_bgc.to_csv(bgc_tsv_out, sep="\t", index=False, na_rep="NaN")
        df_bgc.to_csv(bgc_csv_out, index=False, na_rep="NaN")
        written["bgc_metrics_tsv"] = bgc_tsv_out
        written["bgc_metrics_csv"] = bgc_csv_out

    failure_audit_out = tables_dir / "failure_audit.tsv"
    write_failure_audit_tsv(status_json_paths, failure_audit_out)
    written["failure_audit_tsv"] = failure_audit_out
    df_fail = pd.read_csv(failure_audit_out, sep="\t") if failure_audit_out.is_file() else pd.DataFrame()

    portal_export_out = tables_dir / "portal_export.json"
    portal_payload = {
        "generated_at_utc": utc_now_iso(),
        "experiment": cfg["experiment"],
        "mining_enabled": cfg["mining"]["enabled"],
        "mining_tools": cfg["mining"]["tools"],
        "scaffolders": cfg["scaffolders"]["enabled"],
        "quast_metrics": json.loads(df_quast.to_json(orient="records")),
        "bgc_metrics": json.loads(df_bgc.to_json(orient="records")) if cfg["mining"]["enabled"] else [],
        "failure_audit": json.loads(df_fail.to_json(orient="records")),
    }
    portal_export_out.write_text(json.dumps(portal_payload, indent=2) + "\n", encoding="utf-8")
    written["portal_export_json"] = portal_export_out

    step6_builder = StepMetadataBuilder(step_number=6, metadata_dir=prov_dir)
    step6_builder.set_config_provenance(cfg_path, manifest_path if manifest_path.is_file() else None)
    for out_p in written.values():
        step6_builder.add_output_file(out_p)
    step6_builder.set_status("success")
    step6_meta_path = step6_builder.write(prov_dir / "step_06_reporting_metadata.json")

    all_step_metas = list(step_metadata_paths) + [step6_meta_path]
    prov_out = prov_dir / "run_provenance.json"
    assemble_run_provenance(
        step_metadata_paths=all_step_metas,
        output_path=prov_out,
        config_path=cfg_path,
        manifest_path=manifest_path if manifest_path.is_file() else None,
    )
    written["run_provenance_json"] = prov_out

    bgc_section = ""
    if cfg["mining"]["enabled"]:
        bgc_section = f"<section><h2>BGC Recovery Metrics (LostF1 &amp; CCF)</h2>{_render_html_table(df_bgc)}</section>"

    figures_html = _embed_png_figures(plot_manifests)
    title = html.escape(cfg["experiment"].get("title") or cfg["experiment"]["id"])
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>RefScaff-Bench Report - {title}</title>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif; margin: 2rem; color: #0f172a; background: #f8fafc; }}
  h1, h2 {{ color: #1e293b; border-bottom: 1px solid #cbd5e1; padding-bottom: 0.35rem; }}
  .meta {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 1rem; margin-bottom: 1.5rem; }}
  table {{ border-collapse: collapse; width: 100%; background: #ffffff; margin: 1rem 0 2rem; font-size: 0.88rem; }}
  th, td {{ border: 1px solid #cbd5e1; padding: 0.45rem 0.6rem; text-align: left; }}
  th {{ background: #f1f5f9; font-weight: 600; }}
  .plot-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 1rem; }}
  .plot-card {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 0.75rem; margin: 0; }}
  .plot-card img {{ width: 100%; height: auto; display: block; }}
  .plot-card figcaption {{ font-size: 0.82rem; color: #475569; margin-top: 0.4rem; }}
  code {{ background: #e2e8f0; padding: 0.1rem 0.3rem; border-radius: 3px; }}
</style>
</head>
<body>
  <h1>RefScaff-Bench Summary Report: {title}</h1>
  <div class="meta">
    <p><strong>Experiment ID:</strong> {html.escape(cfg["experiment"]["id"])} |
       <strong>Scaffolders:</strong> {html.escape(", ".join(cfg["scaffolders"]["enabled"]))} |
       <strong>Mining Enabled:</strong> {html.escape(str(cfg["mining"]["enabled"]))}</p>
    <p><strong>Config SHA256:</strong> <code>{html.escape(collect_file_hash(cfg_path))}</code></p>
  </div>
  <section><h2>QUAST Contiguity &amp; Accuracy (auNGA_norm)</h2>{_render_html_table(df_quast)}</section>
  {bgc_section}
  <section><h2>Scaffolder Execution &amp; Failure Audit</h2>{_render_html_table(df_fail)}</section>
  <section><h2>Diagnostic Figures</h2>{figures_html}</section>
</body>
</html>
"""
    html_out = report_dir / "index.html"
    html_out.write_text(html_doc, encoding="utf-8")
    written["report_html"] = html_out
    return written


def _load_json_or_file(raw: str) -> Any:
    stripped = raw.lstrip()
    if stripped.startswith(("[", "{")):
        return json.loads(stripped)
    try:
        path = Path(raw)
        is_file = path.is_file()
    except (OSError, ValueError):
        is_file = False
    if is_file:
        return json.loads(path.read_text(encoding="utf-8"))
    return json.loads(raw)


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Aggregate RefScaff-Bench tables, provenance, and offline HTML report.")
    p.add_argument("--config", required=True)
    p.add_argument("--quast-json", required=True, help="JSON list or path to JSON file of {condition_id, sample_id, group, path}")
    p.add_argument("--bgc-json", default="[]", help="JSON list or path to JSON file of {condition_id, sample_id, group, path}")
    p.add_argument("--status-jsons", nargs="*", default=[])
    p.add_argument("--step-metadata-jsons", nargs="*", default=[])
    p.add_argument("--plot-manifests", nargs="*", default=[])
    p.add_argument("--results-dir", required=True)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    quast_entries = _load_json_or_file(args.quast_json)
    bgc_entries = _load_json_or_file(args.bgc_json)
    generate_global_outputs(
        config_path=args.config,
        quast_entries=quast_entries,
        bgc_entries=bgc_entries,
        status_json_paths=args.status_jsons,
        step_metadata_paths=args.step_metadata_jsons,
        plot_manifests=args.plot_manifests,
        results_dir=args.results_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
