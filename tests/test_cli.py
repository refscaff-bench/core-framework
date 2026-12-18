"""Unit & CLI tests for main.py and offline reporting scripts."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
from types import SimpleNamespace

from click.testing import CliRunner
import pytest
import yaml

import main as cli_main
from tests.test_workflow_dryrun import _create_synthetic_study


def test_cli_validate_exp01_and_exp04_db_check(tmp_path: Path):
    runner = CliRunner()

    # Exp 01: mining disabled -> validates without any databases directory
    cfg_exp01, _ = _create_synthetic_study(tmp_path / "e1", mining_enabled=False, create_db_dir=False)
    res_e1 = runner.invoke(cli_main.cli, ["validate", "--config", str(cfg_exp01)])
    assert res_e1.exit_code == 0, res_e1.output
    assert "VALIDATION PASSED" in res_e1.output

    # Exp 04: mining enabled without databases_dir / antismash_db -> fails cleanly
    cfg_exp04_nodb, _ = _create_synthetic_study(
        tmp_path / "e4_nodb",
        mining_enabled=True,
        with_precomputed_jsons=True,
        create_db_dir=False,
    )
    res_missing = runner.invoke(cli_main.cli, ["validate", "--config", str(cfg_exp04_nodb), "--no-dag"])
    assert res_missing.exit_code != 0
    assert "antismash_db" in res_missing.output.lower() or "databases_dir" in res_missing.output.lower()

    # Exp 04 with antismash_db present -> passes validation
    cfg_exp04_ok, _ = _create_synthetic_study(
        tmp_path / "e4_ok",
        mining_enabled=True,
        with_precomputed_jsons=True,
        create_db_dir=True,
    )
    res_ok = runner.invoke(cli_main.cli, ["validate", "--config", str(cfg_exp04_ok), "--no-dag"])
    assert res_ok.exit_code == 0, res_ok.output


def test_cli_run_dryrun_writes_frozen_config_and_uses_sdm_conda(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    import os
    import shutil

    if shutil.which("conda") is None and os.environ.get("CONDA_EXE"):
        conda_dir = str(Path(os.environ["CONDA_EXE"]).parent)
        monkeypatch.setenv("PATH", f"{conda_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    runner = CliRunner()
    cfg_path, work_dir = _create_synthetic_study(tmp_path, mining_enabled=False)
    conda_prefix = tmp_path / "conda_prefix"
    conda_prefix.mkdir()

    res = runner.invoke(
        cli_main.cli,
        [
            "run",
            "--config",
            str(cfg_path),
            "--cores",
            "1",
            "--conda-prefix",
            str(conda_prefix),
            "--dry-run",
        ],
    )
    assert res.exit_code == 0, res.output
    frozen_cfg = tmp_path / "results" / "provenance" / "resolved_config.yaml"
    assert frozen_cfg.is_file()
    loaded_frozen = yaml.safe_load(frozen_cfg.read_text(encoding="utf-8"))
    assert loaded_frozen["paths"]["work_dir"] == str(work_dir)
    assert "quast_benchmark" in res.output


def test_cli_download_dbs_defaults_to_antismash(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    runner = CliRunner()
    db_dir = tmp_path / "dbs"

    captured_cmds: list[list[str]] = []

    def fake_run(cmd, **kwargs):
        captured_cmds.append(list(cmd))
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)
    res = runner.invoke(cli_main.cli, ["download-dbs", "--db-dir", str(db_dir), "--dry-run"])
    assert res.exit_code == 0, res.output
    assert len(captured_cmds) == 1
    cmd = captured_cmds[0]
    assert "--sdm" in cmd and "conda" in cmd
    assert "tools=antismash" in cmd
    assert all("deepbgc" not in arg for arg in cmd)

    # Unsupported tool fails cleanly
    res_bad = runner.invoke(cli_main.cli, ["download-dbs", "--tools", "gecco", "--db-dir", str(db_dir)])
    assert res_bad.exit_code != 0


def test_cli_status_renders_audit_and_provenance(tmp_path: Path):
    results_dir = tmp_path / "results"
    (results_dir / "summary_tables").mkdir(parents=True)
    (results_dir / "provenance").mkdir(parents=True)

    (results_dir / "summary_tables" / "failure_audit.tsv").write_text(
        "condition_id\tsample_id\tscaffolder\tstatus\texit_code\twall_seconds\toutput_bytes\toutput_sha256\tstderr_tail\n"
        "REF_05\tsampleA\tmedusa\tSUCCESS\t0\t1.2\t1000\t" + ("a" * 64) + "\t\n"
        "REF_05\tsampleA\tragout\tFAILED\t1\t0.5\t0\tsha256:unavailable\tSibelia failed\n",
        encoding="utf-8",
    )
    (results_dir / "provenance" / "run_provenance.json").write_text(
        json.dumps(
            {
                "generated_at_utc": "2026-01-01T00:00:00+00:00",
                "config_sha256": "sha256:" + ("0" * 64),
                "manifest_sha256": "sha256:" + ("1" * 64),
                "steps": [{"step": {"number": 1, "name": "sanitization", "status": "success"}}],
            }
        ),
        encoding="utf-8",
    )

    runner = CliRunner()
    res = runner.invoke(cli_main.cli, ["status", "--results", str(results_dir)])
    assert res.exit_code == 0, res.output
    assert "sampleA" in res.output
    assert "FAILED" in res.output


def test_reporting_scripts_quast_only_and_with_bgc(
    tmp_path: Path,
    sample_quast_transposed_tsv: Path,
    sample_bgc_quast_report_tsv: Path,
):
    from scripts.reporting.generate_global_report import generate_global_outputs
    from scripts.reporting.generate_plots import generate_sample_plots

    # 1. Plot generation for sample with both QUAST and BGC-QUAST
    plots_dir = tmp_path / "plots"
    plot_manifest = generate_sample_plots(
        condition_id="REF_15",
        sample_id="sampleA",
        quast_transposed_tsv=sample_quast_transposed_tsv,
        bgc_quast_tsv=sample_bgc_quast_report_tsv,
        output_dir=plots_dir,
    )
    assert (plots_dir / "bar_aunga_norm.png").is_file()
    assert (plots_dir / "bar_bgc_4state.png").is_file()
    assert len(plot_manifest["plots"]) >= 5

    # 2. Global report generation with mining disabled (QUAST-only)
    cfg_qonly, _ = _create_synthetic_study(tmp_path / "study_qonly", mining_enabled=False)
    status_file = tmp_path / "status_medusa.json"
    status_file.write_text(
        json.dumps(
            {
                "condition_id": "COND_DEFAULT",
                "sample_id": "sampleA",
                "scaffolder": "medusa",
                "status": "SUCCESS",
                "exit_code": 0,
                "wall_seconds": 1.0,
                "output_bytes": 500,
                "output_sha256": "sha256:" + ("b" * 64),
                "stderr_tail": "",
            }
        ),
        encoding="utf-8",
    )
    out_qonly = tmp_path / "results_qonly"
    generate_global_outputs(
        config_path=cfg_qonly,
        quast_entries=[
            {"condition_id": "COND_DEFAULT", "sample_id": "sampleA", "group": "marine", "path": sample_quast_transposed_tsv}
        ],
        bgc_entries=[],
        status_json_paths=[status_file],
        step_metadata_paths=[],
        plot_manifests=[plots_dir / "plots_manifest.json"],
        results_dir=out_qonly,
    )
    assert (out_qonly / "summary_tables" / "quast_metrics.tsv").is_file()
    assert (out_qonly / "summary_tables" / "failure_audit.tsv").is_file()
    assert (out_qonly / "provenance" / "run_provenance.json").is_file()
    assert not (out_qonly / "summary_tables" / "bgc_metrics.tsv").exists()
    html_qonly = (out_qonly / "report" / "index.html").read_text(encoding="utf-8")
    assert "http://" not in html_qonly and "https://" not in html_qonly
    assert "data:image/png;base64," in html_qonly

    # 3. Global report generation with mining enabled (QUAST + BGC-QUAST)
    cfg_bgc, _ = _create_synthetic_study(
        tmp_path / "study_bgc",
        mining_enabled=True,
        with_precomputed_jsons=True,
        create_db_dir=True,
    )
    out_bgc = tmp_path / "results_bgc"
    generate_global_outputs(
        config_path=cfg_bgc,
        quast_entries=[
            {"condition_id": "COND_DEFAULT", "sample_id": "sampleA", "group": "marine", "path": sample_quast_transposed_tsv}
        ],
        bgc_entries=[
            {"condition_id": "COND_DEFAULT", "sample_id": "sampleA", "group": "marine", "path": sample_bgc_quast_report_tsv}
        ],
        status_json_paths=[status_file],
        step_metadata_paths=[],
        plot_manifests=[plots_dir / "plots_manifest.json"],
        results_dir=out_bgc,
    )
    bgc_tsv = out_bgc / "summary_tables" / "bgc_metrics.tsv"
    assert bgc_tsv.is_file()
    bgc_text = bgc_tsv.read_text(encoding="utf-8")
    assert "LostF1" in bgc_text and "CCF" in bgc_text
    html_bgc = (out_bgc / "report" / "index.html").read_text(encoding="utf-8")
    assert "http://" not in html_bgc and "https://" not in html_bgc
