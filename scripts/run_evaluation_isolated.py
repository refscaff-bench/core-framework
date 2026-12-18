#!/usr/bin/env python3
"""Isolated Step 5 evaluation wrappers for QUAST v5.3.0, BGC-QUAST v1.1.0, and ANI audit."""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def run_quast(
    *,
    assemblies_manifest: str | Path,
    output_dir: str | Path,
    threads: int = 4,
) -> Path:
    """Run QUAST v5.3.0 on Reference (if present), GSA, Target, and all valid scaffolders."""
    manifest = json.loads(Path(assemblies_manifest).read_text(encoding="utf-8"))
    assemblies = manifest.get("assemblies", {})
    out_dir = Path(output_dir)
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ordered: list[tuple[str, str]] = []
    for label, info in assemblies.items():
        if info.get("status") == "AVAILABLE" and info.get("fasta_path"):
            ordered.append((label, info["fasta_path"]))

    if not ordered:
        raise RuntimeError(f"No available assemblies found in {assemblies_manifest}")

    labels_csv = ",".join(lbl for lbl, _ in ordered)
    fastas = [fp for _, fp in ordered]

    cmd = ["quast.py", "-o", str(out_dir), "--threads", str(threads), "--labels", labels_csv, "--silent"]
    ref_info = assemblies.get("Reference", {})
    if ref_info.get("status") == "AVAILABLE" and ref_info.get("fasta_path"):
        cmd.extend(["-r", ref_info["fasta_path"]])
    cmd.extend(fastas)

    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"quast.py failed (rc={proc.returncode}): {proc.stderr[-1000:]}")

    report_tsv = out_dir / "report.tsv"
    transposed = out_dir / "transposed_report.tsv"
    if not report_tsv.is_file() or not transposed.is_file():
        raise RuntimeError(f"QUAST outputs missing in {out_dir}")
    return report_tsv


def run_bgc_quast(
    *,
    assemblies_manifest: str | Path,
    quast_report_tsv: str | Path | None = None,
    mining_status_jsons: list[str | Path],
    tools_dir: str | Path,
    output_dir: str | Path,
    threads: int = 4,
    merge_distance: int = 0,
    min_bgc_length: int = 0,
    edge_distance: int = 100,
    bgc_level: str = "region",
) -> Path:
    """Run BGC-QUAST v1.1.0 across all assemblies with successful genome-mining outputs."""
    manifest = json.loads(Path(assemblies_manifest).read_text(encoding="utf-8"))
    assemblies = manifest.get("assemblies", {})
    out_dir = Path(output_dir)
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    bgc_quast_py = Path(tools_dir) / "bgc-quast" / "bgc-quast.py"
    if not bgc_quast_py.is_file():
        raise FileNotFoundError(f"BGC-QUAST script not found: {bgc_quast_py}")

    # Collect successful mining records and enforce a single uniform tool (prefer antismash)
    records_by_tool: dict[str, dict[str, str]] = {}
    tool_order: list[str] = []
    for sp in mining_status_jsons:
        p = Path(sp)
        if not p.is_file():
            continue
        rec = json.loads(p.read_text(encoding="utf-8"))
        if rec.get("status") != "SUCCESS" or not rec.get("result_path"):
            continue
        asm = str(rec["assembly"])
        tool = str(rec["tool"])
        if tool not in records_by_tool:
            records_by_tool[tool] = {}
            tool_order.append(tool)
        records_by_tool[tool][asm] = str(rec["result_path"])

    if not tool_order:
        raise RuntimeError("No valid mined assemblies available for BGC-QUAST")

    selected_tool = "antismash" if "antismash" in records_by_tool else tool_order[0]
    mined_by_asm = records_by_tool[selected_tool]

    ref_info = assemblies.get("Reference", {})
    has_ref = (
        ref_info.get("status") == "AVAILABLE"
        and bool(ref_info.get("fasta_path"))
        and "Reference" in mined_by_asm
    )

    if has_ref:
        if not quast_report_tsv:
            raise ValueError("quast_report_tsv is required for BGC-QUAST compare-to-reference mode")
        quast_dir = Path(quast_report_tsv).parent
        ref_fasta = str(ref_info["fasta_path"])
        ref_mining = mined_by_asm["Reference"]
        mode = "compare-to-reference"
    else:
        quast_dir = None
        ref_fasta = ""
        ref_mining = ""
        mode = "compare-samples"

    query_labels: list[str] = []
    query_fastas: list[str] = []
    query_mining: list[str] = []
    for asm, info in assemblies.items():
        if asm == "Reference":
            continue
        if info.get("status") != "AVAILABLE" or not info.get("fasta_path") or asm not in mined_by_asm:
            continue
        query_labels.append(asm)
        query_fastas.append(str(info["fasta_path"]))
        query_mining.append(mined_by_asm[asm])

    if not query_labels:
        raise RuntimeError("No valid mined query assemblies available for BGC-QUAST")

    cmd = [
        "python3",
        str(bgc_quast_py),
        *query_mining,
        "--mode",
        mode,
    ]
    if has_ref and quast_dir is not None:
        cmd.extend([
            "--reference-mining-result",
            ref_mining,
            "--quast-output-dir",
            str(quast_dir),
        ])
    for q_fa in query_fastas:
        cmd.extend(["--genome", q_fa])
    cmd.extend(["--names", ",".join(query_labels)])
    if has_ref:
        cmd.extend([
            "--reference-genome",
            ref_fasta,
            "--ref-name",
            "Reference",
        ])
    cmd.extend([
        "--merge-distance",
        str(merge_distance),
        "--min-bgc-length",
        str(min_bgc_length),
        "--edge-distance",
        str(edge_distance),
        "--bgc-level",
        str(bgc_level),
        "--output-dir",
        str(out_dir),
        "--threads",
        str(threads),
    ])

    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"bgc-quast.py failed (rc={proc.returncode}): {proc.stderr[-1000:]}")

    report_tsv = out_dir / "report.tsv"
    if not report_tsv.is_file():
        raise RuntimeError(f"BGC-QUAST report.tsv not produced in {out_dir}")
    return report_tsv


def run_ani_audit(
    *,
    sanitized_manifest: str | Path,
    output_tsv: str | Path,
    method: str = "anim",
    anti_leakage_max_ani: float = 99.0,
    threads: int = 4,
) -> Path:
    """Compute guide-to-query ANI table and flag any >anti_leakage_max_ani self-matches."""
    manifest = json.loads(Path(sanitized_manifest).read_text(encoding="utf-8"))
    out_path = Path(output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ani_workdir = out_path.parent / "work"
    if ani_workdir.exists():
        shutil.rmtree(ani_workdir)
    ani_workdir.mkdir(parents=True, exist_ok=True)

    query_path = manifest.get("reference_fasta") or manifest.get("target_fasta")
    query_label = "Reference" if manifest.get("reference_fasta") else "Target"
    guides = [Path(g["sanitized_path"]) for g in manifest.get("guides", [])]

    rows: list[dict[str, str]] = []
    if method == "skani":
        skani_out = out_path.parent / "skani_dist.tsv"
        cmd = ["skani", "dist", "-t", str(threads), "-q", str(query_path), "-r", *[str(g) for g in guides], "-o", str(skani_out)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"skani dist failed (rc={proc.returncode}): {proc.stderr[-1000:]}")
        with skani_out.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for rec in reader:
                ani_val = float(rec.get("ANI", 0.0))
                rows.append(
                    {
                        "query": query_label,
                        "guide_file": Path(rec.get("Ref_file", "")).name,
                        "method": "skani",
                        "ani_pct": f"{ani_val:.4f}",
                        "anti_leakage_pass": "true" if ani_val <= anti_leakage_max_ani else "false",
                    }
                )
    else:
        fasta_dir = ani_workdir / "genomes"
        fasta_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(query_path, fasta_dir / "QUERY_ASSEMBLY.fna")
        for g in guides:
            shutil.copy2(g, fasta_dir / f"{g.stem}.fna")
        db_file = ani_workdir / "pyani_plus.sqlite"
        out_pyani = ani_workdir / "pyani_out"
        cmd_run = ["pyani-plus", "anim", "--database", str(db_file), "--workers", str(threads), str(fasta_dir)]
        proc = subprocess.run(cmd_run, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"pyani-plus anim failed (rc={proc.returncode}): {proc.stderr[-1000:]}")
        cmd_exp = ["pyani-plus", "export-run", "--database", str(db_file), "--run-id", "1", "--outdir", str(out_pyani)]
        proc2 = subprocess.run(cmd_exp, capture_output=True, text=True, check=False)
        if proc2.returncode != 0:
            raise RuntimeError(f"pyani-plus export-run failed (rc={proc2.returncode}): {proc2.stderr[-1000:]}")
        matrix_tsv = out_pyani / "ANIm_percentage_identity.tsv"
        if matrix_tsv.is_file():
            with matrix_tsv.open("r", encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                q_key = next((k for k in (reader.fieldnames or []) if k.startswith("QUERY_ASSEMBLY")), "")
                for rec in reader:
                    gname = rec.get("", rec.get("Genome", ""))
                    if gname.startswith("QUERY_ASSEMBLY") or not q_key:
                        continue
                    ani_val = float(rec.get(q_key, 0.0)) * 100.0 if float(rec.get(q_key, 0.0)) <= 1.0 else float(rec.get(q_key, 0.0))
                    rows.append(
                        {
                            "query": query_label,
                            "guide_file": gname,
                            "method": "anim",
                            "ani_pct": f"{ani_val:.4f}",
                            "anti_leakage_pass": "true" if ani_val <= anti_leakage_max_ani else "false",
                        }
                    )

    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["query", "guide_file", "method", "ani_pct", "anti_leakage_pass"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)
    return out_path


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Isolated Step 5 QUAST, BGC-QUAST & ANI runner.")
    p.add_argument("--task", required=True, choices=("quast", "bgc_quast", "ani"))
    p.add_argument("--assemblies-manifest", default=None)
    p.add_argument("--sanitized-manifest", default=None)
    p.add_argument("--quast-report", default=None)
    p.add_argument("--mining-statuses", nargs="*", default=[])
    p.add_argument("--tools-dir", default=os.environ.get("REFSCFF_TOOLS_DIR", str(REPO_ROOT / "tools")))
    p.add_argument("--output-dir", default=None)
    p.add_argument("--output-tsv", default=None)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--merge-distance", type=int, default=0)
    p.add_argument("--min-bgc-length", type=int, default=0)
    p.add_argument("--edge-distance", type=int, default=100)
    p.add_argument("--bgc-level", default="region")
    p.add_argument("--ani-method", default="anim", choices=("anim", "skani"))
    p.add_argument("--anti-leakage-max-ani", type=float, default=99.0)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.task == "quast":
        run_quast(
            assemblies_manifest=args.assemblies_manifest,
            output_dir=args.output_dir,
            threads=args.threads,
        )
    elif args.task == "bgc_quast":
        run_bgc_quast(
            assemblies_manifest=args.assemblies_manifest,
            quast_report_tsv=args.quast_report,
            mining_status_jsons=args.mining_statuses,
            tools_dir=args.tools_dir,
            output_dir=args.output_dir,
            threads=args.threads,
            merge_distance=args.merge_distance,
            min_bgc_length=args.min_bgc_length,
            edge_distance=args.edge_distance,
            bgc_level=args.bgc_level,
        )
    elif args.task == "ani":
        run_ani_audit(
            sanitized_manifest=args.sanitized_manifest,
            output_tsv=args.output_tsv,
            method=args.ani_method,
            anti_leakage_max_ani=args.anti_leakage_max_ani,
            threads=args.threads,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
