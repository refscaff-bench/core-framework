"""Unit tests for isolated QUAST and BGC-QUAST v1.1.0 evaluation runners."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
import pytest

from scripts import run_evaluation_isolated as eval_runner


def _write_assemblies_manifest(
    tmp_path: Path,
    *,
    include_reference: bool,
) -> tuple[Path, dict[str, Path], list[Path]]:
    asm_dir = tmp_path / "standardized"
    mining_dir = tmp_path / "mining"
    asm_dir.mkdir(parents=True, exist_ok=True)
    mining_dir.mkdir(parents=True, exist_ok=True)

    assemblies: dict[str, dict[str, str]] = {}
    fastas: dict[str, Path] = {}
    mining_jsons: list[Path] = []

    ordered_labels = (
        ["Reference", "GSA", "Target", "Medusa", "Multi-CSAR"]
        if include_reference
        else ["GSA", "Target", "Medusa", "Multi-CSAR"]
    )
    for lbl in ordered_labels:
        fa = asm_dir / f"{lbl}.fasta"
        fa.write_text(f">{lbl}_ctg1\nACGTACGTACGT\n", encoding="utf-8")
        fastas[lbl] = fa
        assemblies[lbl] = {
            "status": "AVAILABLE",
            "role": "baseline" if lbl in ("Reference", "GSA", "Target") else "scaffolded",
            "fasta_path": str(fa),
        }

        mj = mining_dir / f"{lbl}.json"
        mj.write_text("{}", encoding="utf-8")
        st = mining_dir / f"{lbl}_status.json"
        st.write_text(
            json.dumps({"assembly": lbl, "tool": "antismash", "status": "SUCCESS", "result_path": str(mj)}),
            encoding="utf-8",
        )
        mining_jsons.append(st)

    # Failed scaffolder and non-antismash tool to verify filtering and uniform tool selection
    assemblies["Ragout"] = {
        "status": "FAILED_UPSTREAM",
        "role": "scaffolded",
        "fasta_path": "",
    }
    gecco_tsv = mining_dir / "Target.clusters.tsv"
    gecco_tsv.write_text("bgc_id\n", encoding="utf-8")
    gecco_st = mining_dir / "Target_gecco_status.json"
    gecco_st.write_text(
        json.dumps({"assembly": "Target", "tool": "gecco", "status": "SUCCESS", "result_path": str(gecco_tsv)}),
        encoding="utf-8",
    )
    mining_jsons.append(gecco_st)

    manifest_path = asm_dir / "assemblies_manifest.json"
    manifest_path.write_text(json.dumps({"assemblies": assemblies}, indent=2), encoding="utf-8")
    return manifest_path, fastas, mining_jsons


def _setup_fake_tools(tmp_path: Path) -> Path:
    tools_dir = tmp_path / "tools"
    bq_dir = tools_dir / "bgc-quast"
    bq_dir.mkdir(parents=True, exist_ok=True)
    (bq_dir / "bgc-quast.py").write_text("#!/usr/bin/env python3\n", encoding="utf-8")
    return tools_dir


def test_run_bgc_quast_compare_to_reference_cli_and_quast_label_alignment(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    manifest_path, fastas, mining_statuses = _write_assemblies_manifest(tmp_path, include_reference=True)
    tools_dir = _setup_fake_tools(tmp_path)
    quast_out = tmp_path / "quast_out"
    bgc_out = tmp_path / "bgc_quast_out"

    captured_cmds: list[list[str]] = []

    def fake_run(cmd, **kwargs):
        captured_cmds.append(list(cmd))
        exe = Path(cmd[0]).name
        if exe == "quast.py":
            out_dir = Path(cmd[cmd.index("-o") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "report.tsv").write_text("Assembly\tReference\n", encoding="utf-8")
            (out_dir / "transposed_report.tsv").write_text("Assembly\tN50\n", encoding="utf-8")
        else:
            out_dir = Path(cmd[cmd.index("--output-dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "report.tsv").write_text("file_label\tReference\tGSA\n", encoding="utf-8")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(eval_runner.subprocess, "run", fake_run)

    quast_report = eval_runner.run_quast(assemblies_manifest=manifest_path, output_dir=quast_out, threads=2)
    bgc_report = eval_runner.run_bgc_quast(
        assemblies_manifest=manifest_path,
        quast_report_tsv=quast_report,
        mining_status_jsons=mining_statuses,
        tools_dir=tools_dir,
        output_dir=bgc_out,
        threads=4,
        merge_distance=500,
        min_bgc_length=0,
        edge_distance=100,
        bgc_level="region",
    )
    assert bgc_report.is_file()
    assert len(captured_cmds) == 2

    quast_cmd, bq_cmd = captured_cmds
    quast_labels = quast_cmd[quast_cmd.index("--labels") + 1].split(",")
    assert quast_labels == ["Reference", "GSA", "Target", "Medusa", "Multi-CSAR"]

    # Reject legacy invalid flags
    for bad_flag in ("--bgc", "--labels", "--quast-dir", "--antismash-bgc-level"):
        assert bad_flag not in bq_cmd

    bgc_quast_py = str(tools_dir / "bgc-quast" / "bgc-quast.py")
    assert bq_cmd[0] == "python3" and bq_cmd[1] == bgc_quast_py

    # Positional mining_results strictly precede options and exclude Reference
    mode_idx = bq_cmd.index("--mode")
    positional_mining = bq_cmd[2:mode_idx]
    expected_queries = ["GSA", "Target", "Medusa", "Multi-CSAR"]
    assert positional_mining == [str(tmp_path / "mining" / f"{lbl}.json") for lbl in expected_queries]
    assert str(tmp_path / "mining" / "Reference.json") not in positional_mining

    assert bq_cmd[mode_idx + 1] == "compare-to-reference"
    assert bq_cmd[bq_cmd.index("--reference-mining-result") + 1] == str(tmp_path / "mining" / "Reference.json")
    assert bq_cmd[bq_cmd.index("--quast-output-dir") + 1] == str(quast_out)
    assert bq_cmd[bq_cmd.index("--reference-genome") + 1] == str(fastas["Reference"])
    assert bq_cmd[bq_cmd.index("--ref-name") + 1] == "Reference"

    # Repeated --genome flags and --names match positional query order & QUAST labels
    genome_args = [bq_cmd[i + 1] for i, tok in enumerate(bq_cmd) if tok == "--genome"]
    assert genome_args == [str(fastas[lbl]) for lbl in expected_queries]
    names_arg = bq_cmd[bq_cmd.index("--names") + 1].split(",")
    assert names_arg == expected_queries
    assert set(names_arg) | {bq_cmd[bq_cmd.index("--ref-name") + 1]} == set(quast_labels)

    assert bq_cmd[bq_cmd.index("--merge-distance") + 1] == "500"
    assert bq_cmd[bq_cmd.index("--min-bgc-length") + 1] == "0"
    assert bq_cmd[bq_cmd.index("--edge-distance") + 1] == "100"
    assert bq_cmd[bq_cmd.index("--bgc-level") + 1] == "region"
    assert bq_cmd[bq_cmd.index("--output-dir") + 1] == str(bgc_out)
    assert bq_cmd[bq_cmd.index("--threads") + 1] == "4"


def test_run_bgc_quast_compare_samples_without_reference(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    manifest_path, fastas, mining_statuses = _write_assemblies_manifest(tmp_path, include_reference=False)
    tools_dir = _setup_fake_tools(tmp_path)
    quast_out = tmp_path / "quast_out"
    quast_out.mkdir(parents=True, exist_ok=True)
    quast_report = quast_out / "report.tsv"
    quast_report.write_text("Assembly\tGSA\n", encoding="utf-8")
    bgc_out = tmp_path / "bgc_quast_out"

    captured_cmds: list[list[str]] = []

    def fake_run(cmd, **kwargs):
        captured_cmds.append(list(cmd))
        out_dir = Path(cmd[cmd.index("--output-dir") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "report.tsv").write_text("file_label\tGSA\tTarget\n", encoding="utf-8")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(eval_runner.subprocess, "run", fake_run)

    bgc_report = eval_runner.run_bgc_quast(
        assemblies_manifest=manifest_path,
        quast_report_tsv=quast_report,
        mining_status_jsons=mining_statuses,
        tools_dir=tools_dir,
        output_dir=bgc_out,
        threads=2,
    )
    assert bgc_report.is_file()
    assert len(captured_cmds) == 1
    bq_cmd = captured_cmds[0]

    for bad_flag in (
        "--bgc",
        "--labels",
        "--quast-dir",
        "--antismash-bgc-level",
        "--reference-mining-result",
        "--quast-output-dir",
        "--reference-genome",
        "--ref-name",
    ):
        assert bad_flag not in bq_cmd

    mode_idx = bq_cmd.index("--mode")
    assert bq_cmd[mode_idx + 1] == "compare-samples"
    expected_queries = ["GSA", "Target", "Medusa", "Multi-CSAR"]
    assert bq_cmd[2:mode_idx] == [str(tmp_path / "mining" / f"{lbl}.json") for lbl in expected_queries]
    genome_args = [bq_cmd[i + 1] for i, tok in enumerate(bq_cmd) if tok == "--genome"]
    assert genome_args == [str(fastas[lbl]) for lbl in expected_queries]
    assert bq_cmd[bq_cmd.index("--names") + 1].split(",") == expected_queries
