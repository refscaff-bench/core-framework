#!/usr/bin/env python3
"""RefScaff-Bench Core Framework CLI (Snakemake 9 + Conda + Docker)."""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import sys
import json
import csv
from typing import Any

import click
from rich.console import Console
from rich.table import Table
import yaml

REPO_ROOT = Path(__file__).resolve().parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from workflow.config_validator import (
    ConfigValidationError,
    load_and_validate_config,
    load_and_validate_manifest,
)

SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"
DB_SNAKEFILE = REPO_ROOT / "workflow" / "rules" / "00_databases.smk"
ALLOWED_DB_TOOLS = ("antismash", "deepbgc")

console = Console()


def _subprocess_env() -> dict[str, str]:
    env = os.environ.copy()
    if shutil.which("conda") is None and env.get("CONDA_EXE"):
        conda_dir = str(Path(env["CONDA_EXE"]).resolve().parent)
        env["PATH"] = f"{conda_dir}{os.pathsep}{env.get('PATH', '')}"
    return env


def _snakemake_exe() -> str:
    candidate = Path(sys.executable).resolve().parent / "snakemake"
    if candidate.is_file():
        return str(candidate)
    found = shutil.which("snakemake")
    if not found:
        raise click.ClickException("Snakemake executable not found on PATH.")
    return found


def _resolve_path(raw: str, base_dir: Path) -> Path:
    p = Path(raw)
    return p if p.is_absolute() else (base_dir / p).resolve()


def _resolve_conda_prefix(conda_prefix: str | None, fallback_dir: Path) -> Path:
    if conda_prefix:
        return Path(conda_prefix).resolve()
    env_val = os.environ.get("REFSCFF_CONDA_PREFIX")
    if env_val:
        return Path(env_val).resolve()
    return (fallback_dir / ".snakemake_conda").resolve()


def _validate_all(config_path: Path) -> tuple[dict[str, Any], Path, list[dict[str, str]]]:
    try:
        cfg = load_and_validate_config(config_path)
        manifest_path = _resolve_path(cfg["paths"]["samples_tsv"], config_path.parent)
        rows = load_and_validate_manifest(manifest_path, config=cfg, check_paths=True)
    except ConfigValidationError as exc:
        raise click.ClickException(str(exc)) from exc

    mining = cfg.get("mining", {})
    if mining.get("enabled"):
        tools = list(mining.get("tools", []))
        use_pre = bool(mining.get("use_precomputed_baseline", True))
        needs_antismash_db = False
        if "antismash" in tools:
            if cfg["scaffolders"]["enabled"]:
                needs_antismash_db = True
            elif not use_pre:
                needs_antismash_db = True
            else:
                for row in rows:
                    if not row.get("target_antismash_json"):
                        needs_antismash_db = True
                    if row.get("reference_fasta") and not row.get("ref_antismash_json"):
                        needs_antismash_db = True
                    if row.get("gsa_fasta") and not row.get("gsa_antismash_json"):
                        needs_antismash_db = True

        needs_deepbgc_db = "deepbgc" in tools
        raw_db = cfg["paths"].get("databases_dir")
        if (needs_antismash_db or needs_deepbgc_db) and not raw_db:
            raise click.ClickException(
                "mining.enabled=true requires paths.databases_dir containing downloaded DBs "
                "(run `download-dbs` first)."
            )

        if raw_db:
            db_root = _resolve_path(raw_db, config_path.parent)
            if needs_antismash_db:
                asm_db = db_root / "antismash_db"
                if not asm_db.is_dir() or not any(asm_db.iterdir()):
                    raise click.ClickException(
                        f"Missing or empty antiSMASH database directory: {asm_db}. "
                        "Run `python main.py download-dbs --tools antismash --db-dir <dir>`."
                    )
            if needs_deepbgc_db:
                dbgc_db = db_root / "deepbgc_db"
                if not dbgc_db.is_dir() or not any(dbgc_db.iterdir()):
                    raise click.ClickException(
                        f"Missing or empty DeepBGC database directory: {dbgc_db}. "
                        "Run `python main.py download-dbs --tools deepbgc --db-dir <dir>`."
                    )

    return cfg, manifest_path, rows


def _write_resolved_config(cfg: dict[str, Any], orig_cfg_path: Path, dest_path: Path) -> Path:
    resolved = yaml.safe_load(yaml.safe_dump(cfg))
    base = orig_cfg_path.parent
    for key in ("samples_tsv", "data_root", "results_dir", "work_dir", "databases_dir"):
        val = resolved["paths"].get(key)
        if val:
            resolved["paths"][key] = str(_resolve_path(val, base))
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    dest_path.write_text(yaml.safe_dump(resolved, sort_keys=False), encoding="utf-8")
    return dest_path


@click.group()
def cli() -> None:
    """RefScaff-Bench universal Snakemake 9 benchmark orchestrator."""


@cli.command()
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--no-dag", is_flag=True, help="Skip Snakemake -n DAG dry-run check.")
def validate(config_path: Path, no_dag: bool) -> None:
    """Validate configuration, manifest, filesystem inputs, databases, and DAG."""
    cfg_abs = config_path.resolve()
    cfg, manifest_path, rows = _validate_all(cfg_abs)
    work_dir = _resolve_path(cfg["paths"]["work_dir"], cfg_abs.parent)

    if not no_dag:
        work_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            _snakemake_exe(),
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_abs),
            "--directory",
            str(work_dir),
            "-n",
            "--cores",
            "1",
        ]
        proc = subprocess.run(cmd, env=_subprocess_env(), capture_output=True, text=True, check=False)
        if proc.stdout:
            click.echo(proc.stdout)
        if proc.returncode != 0:
            if proc.stderr:
                click.echo(proc.stderr, err=True)
            raise click.ClickException(f"Snakemake DAG dry-run failed with exit code {proc.returncode}")

    console.print(
        f"[green]VALIDATION PASSED[/green]: experiment={cfg['experiment']['id']} "
        f"conditions={len(cfg['conditions'])} samples={len(rows)} "
        f"mining={cfg['mining']['enabled']} ({manifest_path.name})"
    )


@cli.command()
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--cores", default=4, show_default=True, type=click.IntRange(min=1))
@click.option("--conda-prefix", default=None, type=click.Path(file_okay=False))
@click.option("--dry-run", is_flag=True, help="Perform Snakemake dry-run (-n) only.")
@click.option("--keep-going", is_flag=True, help="Continue independent jobs if a rule fails.")
def run(
    config_path: Path,
    cores: int,
    conda_prefix: str | None,
    dry_run: bool,
    keep_going: bool,
) -> None:
    """Run (or dry-run) the full RefScaff-Bench Snakemake 9 workflow."""
    cfg_abs = config_path.resolve()
    cfg, _, rows = _validate_all(cfg_abs)
    results_dir = _resolve_path(cfg["paths"]["results_dir"], cfg_abs.parent)
    work_dir = _resolve_path(cfg["paths"]["work_dir"], cfg_abs.parent)
    results_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    frozen_cfg = _write_resolved_config(
        cfg,
        cfg_abs,
        results_dir / "provenance" / "resolved_config.yaml",
    )
    prefix = _resolve_conda_prefix(conda_prefix, work_dir)
    prefix.mkdir(parents=True, exist_ok=True)

    cmd = [
        _snakemake_exe(),
        "-s",
        str(SNAKEFILE),
        "--configfile",
        str(frozen_cfg),
        "--directory",
        str(work_dir),
        "--sdm",
        "conda",
        "--conda-prefix",
        str(prefix),
        "--cores",
        str(cores),
        "--rerun-incomplete",
    ]
    if dry_run:
        cmd.append("-n")
    if keep_going:
        cmd.append("--keep-going")

    proc = subprocess.run(cmd, env=_subprocess_env(), capture_output=True, text=True, check=False)
    if proc.stdout:
        click.echo(proc.stdout)
    if proc.stderr:
        click.echo(proc.stderr, err=True)
    if proc.returncode != 0:
        raise click.ClickException(f"Snakemake execution failed with exit code {proc.returncode}")

    table = Table(title="RefScaff-Bench Run Summary")
    table.add_column("Field")
    table.add_column("Value")
    table.add_row("Experiment", cfg["experiment"]["id"])
    table.add_row("Conditions", str(len(cfg["conditions"])))
    table.add_row("Samples", str(len(rows)))
    table.add_row("Mining Tools", ", ".join(cfg["mining"]["tools"]) or "disabled")
    table.add_row("Mode", "DRY-RUN" if dry_run else "EXECUTED")
    table.add_row("Frozen Config", str(frozen_cfg))
    console.print(table)


@cli.command("download-dbs")
@click.option("--tools", default="antismash", show_default=True, help="Comma-separated DB tools (antismash,deepbgc).")
@click.option("--db-dir", required=True, type=click.Path(file_okay=False, path_type=Path))
@click.option("--conda-prefix", default=None, type=click.Path(file_okay=False))
@click.option("--cores", default=2, show_default=True, type=click.IntRange(min=1))
@click.option("--dry-run", is_flag=True)
def download_dbs(
    tools: str,
    db_dir: Path,
    conda_prefix: str | None,
    cores: int,
    dry_run: bool,
) -> None:
    """Download external genome-mining databases into an external mounted directory."""
    parsed = [t.strip() for t in tools.split(",") if t.strip()]
    if not parsed:
        parsed = ["antismash"]
    invalid = [t for t in parsed if t not in ALLOWED_DB_TOOLS]
    if invalid:
        raise click.ClickException(
            f"Unsupported database tool(s) {invalid}. Allowed: {', '.join(ALLOWED_DB_TOOLS)}"
        )

    db_abs = db_dir.resolve()
    db_abs.mkdir(parents=True, exist_ok=True)
    prefix = _resolve_conda_prefix(conda_prefix, db_abs)
    prefix.mkdir(parents=True, exist_ok=True)

    cmd = [
        _snakemake_exe(),
        "-s",
        str(DB_SNAKEFILE),
        "--directory",
        str(db_abs),
        "--sdm",
        "conda",
        "--conda-prefix",
        str(prefix),
        "--cores",
        str(cores),
        "--config",
        f"db_dir={db_abs}",
        f"tools={','.join(parsed)}",
    ]
    if dry_run:
        cmd.append("-n")

    proc = subprocess.run(cmd, env=_subprocess_env(), capture_output=True, text=True, check=False)
    if proc.stdout:
        click.echo(proc.stdout)
    if proc.stderr:
        click.echo(proc.stderr, err=True)
    if proc.returncode != 0:
        raise click.ClickException(f"Database download workflow failed with exit code {proc.returncode}")


@cli.command()
@click.option("--results", "results_dir", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path))
def status(results_dir: Path) -> None:
    """Summarize execution provenance and scaffolder failure audit from a results directory."""
    prov_path = results_dir / "provenance" / "run_provenance.json"
    audit_path = results_dir / "summary_tables" / "failure_audit.tsv"

    if prov_path.is_file():
        prov = json.loads(prov_path.read_text(encoding="utf-8"))
        console.print(f"Provenance timestamp: {prov.get('generated_at_utc', 'unknown')}")
        console.print(f"Config SHA256: {prov.get('config_sha256', 'unavailable')}")

    if audit_path.is_file():
        table = Table(title=f"Scaffolder Status ({audit_path})")
        table.add_column("Condition")
        table.add_column("Sample")
        table.add_column("Scaffolder")
        table.add_column("Status")
        table.add_column("Wall (s)")
        with audit_path.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                table.add_row(
                    row.get("condition_id", ""),
                    row.get("sample_id", ""),
                    row.get("scaffolder", ""),
                    row.get("status", ""),
                    row.get("wall_seconds", ""),
                )
        console.print(table)
    elif not prov_path.is_file():
        raise click.ClickException(f"No provenance or failure_audit.tsv found in {results_dir}")


if __name__ == "__main__":
    cli()
