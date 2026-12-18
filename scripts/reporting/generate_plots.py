#!/usr/bin/env python3
"""Offline Matplotlib/Seaborn plot generator for per-sample QUAST & BGC-QUAST results."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.metrics.compute_benchmark_metrics import (
    parse_bgc_quast_report,
    parse_quast_report,
)
from workflow.common import collect_file_hash, utc_now_iso

ASSEMBLY_COLORS = {
    "Reference": "#4B5563",
    "GSA": "#0EA5E9",
    "Target": "#2563EB",
    "Medusa": "#EA580C",
    "Multi-CSAR": "#059669",
    "Ragout": "#7C3AED",
}


def _color_for(label: str) -> str:
    if label in ASSEMBLY_COLORS:
        return ASSEMBLY_COLORS[label]
    lower = label.lower()
    for key, val in ASSEMBLY_COLORS.items():
        if key.lower() in lower:
            return val
    return "#64748B"


def _save_fig(fig: plt.Figure, out_path: Path, dpi: int = 150) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_metric_bar(
    labels: list[str],
    values: list[float],
    title: str,
    ylabel: str,
    out_path: Path,
) -> Path | None:
    valid_pairs = [(lbl, val) for lbl, val in zip(labels, values) if not math.isnan(val)]
    if not valid_pairs:
        return None

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    x_labels = [p[0] for p in valid_pairs]
    y_vals = [p[1] for p in valid_pairs]
    colors = [_color_for(lbl) for lbl in x_labels]

    bars = ax.bar(x_labels, y_vals, color=colors, edgecolor="#1E293B", linewidth=0.6)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=10)
    ax.tick_params(axis="x", rotation=25)
    for bar, val in zip(bars, y_vals):
        fmt = f"{val:.3f}" if abs(val) < 10 else f"{val:,.0f}"
        ax.annotate(
            fmt,
            xy=(bar.get_x() + bar.get_width() / 2.0, bar.get_height()),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    return _save_fig(fig, out_path)


def _plot_bgc_4state_stacked(
    bgc_metrics: dict[str, dict[str, float]],
    condition_id: str,
    sample_id: str,
    out_path: Path,
) -> Path | None:
    assemblies = [
        asm
        for asm, vals in bgc_metrics.items()
        if any(not math.isnan(vals.get(k, float("nan"))) for k in ("F_single", "F_multi", "Partial", "Missed"))
    ]
    if not assemblies:
        return None

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(9.0, 5.0))
    categories = [
        ("F_single", "Full single-contig", "#10B981"),
        ("F_multi", "Full multi-contig", "#3B82F6"),
        ("Partial", "Partial", "#F59E0B"),
        ("Missed", "Missed", "#EF4444"),
    ]
    bottoms = [0.0] * len(assemblies)
    for key, legend_label, color in categories:
        vals = [
            0.0 if math.isnan(bgc_metrics[asm].get(key, float("nan"))) else bgc_metrics[asm][key]
            for asm in assemblies
        ]
        ax.bar(assemblies, vals, bottom=bottoms, label=legend_label, color=color, edgecolor="#1E293B", linewidth=0.5)
        bottoms = [b + v for b, v in zip(bottoms, vals)]

    ax.set_title(f"{condition_id} / {sample_id}: 4-State Reference BGC Recovery", fontsize=12, fontweight="bold")
    ax.set_ylabel("Reference BGC Count", fontsize=10)
    ax.tick_params(axis="x", rotation=25)
    ax.legend(frameon=True, loc="upper right", fontsize=8)
    return _save_fig(fig, out_path)


def generate_sample_plots(
    condition_id: str,
    sample_id: str,
    quast_transposed_tsv: str | Path,
    output_dir: str | Path,
    bgc_quast_tsv: str | Path | None = None,
) -> dict[str, Any]:
    """Generate offline QUAST (and optional BGC-QUAST) plots for one condition x sample."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    quast_data = parse_quast_report(quast_transposed_tsv)
    assemblies = list(quast_data.keys())

    plot_specs = [
        ("auNGA_norm", f"{condition_id} / {sample_id}: Normalized auNGA (auNGA_norm)", "auNGA(Assembly) / auNGA(Ref)", "bar_aunga_norm.png"),
        ("N50", f"{condition_id} / {sample_id}: N50 Contiguity", "N50 (bp)", "bar_n50.png"),
        ("# contigs", f"{condition_id} / {sample_id}: Contig Count", "# Contigs", "bar_contigs.png"),
        ("# misassemblies", f"{condition_id} / {sample_id}: Misassemblies", "# Misassemblies", "bar_misassemblies.png"),
    ]

    generated: list[dict[str, str]] = []
    for metric_key, title, ylabel, fname in plot_specs:
        vals = [quast_data[asm].get(metric_key, float("nan")) for asm in assemblies]
        saved = _plot_metric_bar(assemblies, vals, title, ylabel, out_dir / fname)
        if saved is not None:
            generated.append(
                {
                    "name": fname,
                    "path": str(saved),
                    "sha256": collect_file_hash(saved),
                    "condition_id": condition_id,
                    "sample_id": sample_id,
                }
            )

    if bgc_quast_tsv is not None and Path(bgc_quast_tsv).is_file() and Path(bgc_quast_tsv).stat().st_size > 0:
        bgc_data = parse_bgc_quast_report(bgc_quast_tsv, strict_conservation=False)
        saved_bgc = _plot_bgc_4state_stacked(bgc_data, condition_id, sample_id, out_dir / "bar_bgc_4state.png")
        if saved_bgc is not None:
            generated.append(
                {
                    "name": "bar_bgc_4state.png",
                    "path": str(saved_bgc),
                    "sha256": collect_file_hash(saved_bgc),
                    "condition_id": condition_id,
                    "sample_id": sample_id,
                }
            )

    manifest = {
        "generated_at_utc": utc_now_iso(),
        "condition_id": condition_id,
        "sample_id": sample_id,
        "plots": generated,
    }
    manifest_path = out_dir / "plots_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Generate per-sample QUAST & BGC-QUAST plots.")
    p.add_argument("--condition-id", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--quast-tsv", required=True)
    p.add_argument("--bgc-quast-tsv", default=None)
    p.add_argument("--output-dir", required=True)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    generate_sample_plots(
        condition_id=args.condition_id,
        sample_id=args.sample_id,
        quast_transposed_tsv=args.quast_tsv,
        output_dir=args.output_dir,
        bgc_quast_tsv=args.bgc_quast_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
