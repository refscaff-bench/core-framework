"""Snakemake 9 lint, conda environment hash parity, and DAG dry-run tests."""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

import pytest
import yaml

from workflow.config_validator import load_and_validate_config, load_and_validate_manifest

REPO_ROOT = Path(__file__).resolve().parent.parent
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"
DB_SNAKEFILE = REPO_ROOT / "workflow" / "rules" / "00_databases.smk"
STUBS_SMK = REPO_ROOT / "workflow" / "rules" / "00_env_stubs.smk"
TEMPLATES_DIR = REPO_ROOT / "config" / "templates"


def _snakemake_bin() -> str:
    candidate = Path(sys.executable).resolve().parent / "snakemake"
    if candidate.is_file():
        return str(candidate)
    found = shutil.which("snakemake")
    assert found, "snakemake executable not found in orchestrator environment"
    return found


def _extract_conda_directives(smk_text: str) -> list[str]:
    return re.findall(r'^\s*conda:\s*\n\s*"([^"]+)"', smk_text, flags=re.MULTILINE)


def _create_synthetic_study(
    tmp_path: Path,
    *,
    mining_enabled: bool = False,
    mining_tools: list[str] | None = None,
    use_precomputed_baseline: bool = True,
    with_precomputed_jsons: bool = False,
    ani_enabled: bool = False,
    conditions: list[dict] | None = None,
    create_db_dir: bool = False,
) -> tuple[Path, Path]:
    data_root = tmp_path / "data"
    guides_dir = data_root / "guides" / "sampleA"
    guides_dir.mkdir(parents=True, exist_ok=True)
    for idx in range(1, 4):
        (guides_dir / f"guide_{idx}.fna").write_text(
            f">g{idx}_c1\n" + ("ACGT" * 20) + "\n",
            encoding="utf-8",
        )

    target_fa = data_root / "sampleA_target.fasta"
    target_fa.write_text(">t1\n" + ("ACGT" * 20) + "\n", encoding="utf-8")
    ref_fa = data_root / "sampleA_ref.fasta"
    ref_fa.write_text(">r1\n" + ("ACGT" * 20) + "\n", encoding="utf-8")
    gsa_fa = data_root / "sampleA_gsa.fasta"
    gsa_fa.write_text(">gsa1\n" + ("ACGT" * 20) + "\n", encoding="utf-8")

    ref_json = ""
    gsa_json = ""
    target_json = ""
    if with_precomputed_jsons:
        base_dir = data_root / "precomputed"
        base_dir.mkdir(parents=True, exist_ok=True)
        for name, target_var in (
            ("ref.json", "ref"),
            ("gsa.json", "gsa"),
            ("target.json", "target"),
        ):
            p = base_dir / name
            p.write_text(json.dumps({"version": "8.0.4", "records": []}), encoding="utf-8")
            rel = f"precomputed/{name}"
            if target_var == "ref":
                ref_json = rel
            elif target_var == "gsa":
                gsa_json = rel
            else:
                target_json = rel

    manifest_path = tmp_path / "samples.tsv"
    manifest_path.write_text(
        "sample_id\tgroup\ttarget_fasta\tguides_dir\treference_fasta\tgsa_fasta\t"
        "ref_antismash_json\tgsa_antismash_json\ttarget_antismash_json\ttree_newick\n"
        f"sampleA\tmarine\tsampleA_target.fasta\tguides/sampleA\tsampleA_ref.fasta\tsampleA_gsa.fasta\t"
        f"{ref_json}\t{gsa_json}\t{target_json}\t\n",
        encoding="utf-8",
    )

    results_dir = tmp_path / "results"
    work_dir = tmp_path / "work"
    work_dir.mkdir(parents=True, exist_ok=True)

    db_dir = None
    if create_db_dir:
        db_path = tmp_path / "databases"
        (db_path / "antismash_db").mkdir(parents=True, exist_ok=True)
        (db_path / "antismash_db" / ".ready").write_text("ok\n", encoding="utf-8")
        db_dir = str(db_path)

    if conditions is None:
        conditions = [
            {
                "condition_id": "COND_DEFAULT",
                "panel_top_k": 3,
                "medusa_params": {"distance_estimation": False, "weighting_w2": False, "random_rounds": 5},
                "multicsar_params": {"aligner": "nuc", "weighting": False},
                "ragout_params": {"tree_mode": "auto_synteny", "synteny_blocks_schedule": [[5000, 500, 100]]},
                "standardization": {"gap_padding_mode": "native", "fixed_gap_bp": 100},
            }
        ]

    mining_block: dict = {
        "enabled": mining_enabled,
        "use_precomputed_baseline": use_precomputed_baseline,
        "antismash_genefinding": "prodigal-m",
        "bgc_quast": {
            "merge_distance": 0,
            "min_bgc_length": 0,
            "edge_distance": 100,
            "bgc_level": "region",
        },
    }
    if mining_tools is not None:
        mining_block["tools"] = mining_tools

    cfg = {
        "experiment": {"id": "exp-04" if mining_enabled else "exp-01", "title": "Synthetic dry-run test"},
        "paths": {
            "samples_tsv": str(manifest_path),
            "data_root": str(data_root),
            "results_dir": str(results_dir),
            "work_dir": str(work_dir),
            "databases_dir": db_dir,
        },
        "scaffolders": {"enabled": ["medusa", "multicsar", "ragout"]},
        "conditions": conditions,
        "ani": {"enabled": ani_enabled, "method": "skani", "anti_leakage_max_ani": 99.0},
        "mining": mining_block,
        "execution": {"threads_per_job": 2, "scaffolder_timeout_sec": 600, "keep_workdirs": False},
    }

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return cfg_path, work_dir


def test_conda_directive_hash_parity():
    stub_envs = set(_extract_conda_directives(STUBS_SMK.read_text(encoding="utf-8")))
    assert stub_envs, "No conda directives found in 00_env_stubs.smk"

    rule_files = sorted((REPO_ROOT / "workflow" / "rules").glob("*.smk"))
    runtime_files = [p for p in rule_files if p.name != "00_env_stubs.smk"]
    assert len(runtime_files) >= 7

    seen_runtime_envs: set[str] = set()
    for smk in runtime_files:
        text = smk.read_text(encoding="utf-8")
        for env_rel in _extract_conda_directives(text):
            assert env_rel in stub_envs, f"{smk.name} references non-stub conda path {env_rel!r}"
            seen_runtime_envs.add(env_rel)
        assert "../scripts/" not in text, f"{smk.name} contains CWD-relative ../scripts/ reference"
        assert "def " not in text, f"{smk.name} mixes def functions inside a rule file"

        # Verify no rule combines conda: and run:
        blocks = re.split(r"(?=^rule\s+)", text, flags=re.MULTILINE)
        for blk in blocks:
            if blk.strip().startswith("rule ") and "\n    conda:" in blk:
                assert "\n    run:" not in blk, f"Rule in {smk.name} mixes conda: with run:"

    snakefile_text = SNAKEFILE.read_text(encoding="utf-8")
    assert "def " not in snakefile_text
    assert "../scripts/" not in snakefile_text
    assert seen_runtime_envs == stub_envs


def test_config_templates_validate():
    template_names = (
        "exp01_reference_count.yaml",
        "exp02_phylogenetic_distance.yaml",
        "exp03_tool_parameters.yaml",
        "exp04_mag_bgc_recovery.yaml",
    )
    for name in template_names:
        cfg_path = TEMPLATES_DIR / name
        assert cfg_path.is_file(), f"Missing template: {cfg_path}"
        loaded = load_and_validate_config(cfg_path)
        assert loaded["scaffolders"]["enabled"] == ["medusa", "multicsar", "ragout"]
        if name == "exp04_mag_bgc_recovery.yaml":
            assert loaded["conditions"][0]["ani_band"] == [90.0, 99.0]
            assert loaded["mining"]["antismash_genefinding"] == "prodigal"
            assert loaded["mining"]["bgc_quast"]["min_bgc_length"] == 0

    samples_tpl = TEMPLATES_DIR / "samples.template.tsv"
    assert samples_tpl.is_file()
    rows = load_and_validate_manifest(samples_tpl, check_paths=False)
    assert len(rows) >= 1


def test_snakemake_lint_clean(tmp_path: Path):
    cfg_path, work_dir = _create_synthetic_study(
        tmp_path,
        mining_enabled=True,
        mining_tools=None,
        with_precomputed_jsons=True,
        ani_enabled=True,
        create_db_dir=True,
    )
    smk = _snakemake_bin()

    res_main = subprocess.run(
        [smk, "-s", str(SNAKEFILE), "--configfile", str(cfg_path), "--directory", str(work_dir), "--lint"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_main.returncode == 0, f"Main Snakefile lint failed:\n{res_main.stdout}\n{res_main.stderr}"

    db_dir = tmp_path / "db_lint"
    db_dir.mkdir()
    res_db = subprocess.run(
        [
            smk,
            "-s",
            str(DB_SNAKEFILE),
            "--config",
            f"db_dir={db_dir}",
            "--directory",
            str(db_dir),
            "--lint",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_db.returncode == 0, f"00_databases.smk lint failed:\n{res_db.stdout}\n{res_db.stderr}"


def test_dryrun_exp01_contiguity_only(tmp_path: Path):
    conditions = [
        {
            "condition_id": "REF_05",
            "panel_top_k": 2,
            "medusa_params": {"distance_estimation": False},
            "multicsar_params": {"aligner": "nuc"},
            "ragout_params": {"tree_mode": "auto_synteny"},
            "standardization": {"gap_padding_mode": "native", "fixed_gap_bp": 100},
        },
        {
            "condition_id": "REF_10",
            "panel_top_k": 3,
            "medusa_params": {"distance_estimation": False},
            "multicsar_params": {"aligner": "nuc"},
            "ragout_params": {"tree_mode": "auto_synteny"},
            "standardization": {"gap_padding_mode": "native", "fixed_gap_bp": 100},
        },
    ]
    cfg_path, work_dir = _create_synthetic_study(
        tmp_path,
        mining_enabled=False,
        ani_enabled=False,
        conditions=conditions,
        create_db_dir=False,
    )
    res = subprocess.run(
        [
            _snakemake_bin(),
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_path),
            "--directory",
            str(work_dir),
            "-n",
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"Exp01 dry-run failed:\n{res.stdout}\n{res.stderr}"
    out = res.stdout + "\n" + res.stderr
    assert "quast_benchmark" in out
    assert "aggregate_benchmark_report" in out
    for forbidden in (
        "stage_precomputed_antismash",
        "run_antismash",
        "run_gecco",
        "run_deepbgc",
        "bgc_quast_benchmark",
        "ani_audit",
    ):
        assert forbidden not in out, f"Unexpected job {forbidden} in mining.enabled=false DAG"


def test_dryrun_exp04_default_antismash_passthrough_and_decoupled_quast(tmp_path: Path):
    cfg_path, work_dir = _create_synthetic_study(
        tmp_path,
        mining_enabled=True,
        mining_tools=None,  # omitted -> strict default ["antismash"]
        use_precomputed_baseline=True,
        with_precomputed_jsons=True,
        ani_enabled=False,
        create_db_dir=True,
    )
    smk = _snakemake_bin()

    # Full DAG dry-run
    res = subprocess.run(
        [smk, "-s", str(SNAKEFILE), "--configfile", str(cfg_path), "--directory", str(work_dir), "-n", "--cores", "1"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"Exp04 dry-run failed:\n{res.stdout}\n{res.stderr}"
    out = res.stdout + "\n" + res.stderr
    assert "stage_precomputed_antismash" in out
    assert "run_antismash" in out
    assert "bgc_quast_benchmark" in out
    assert "run_gecco" not in out
    assert "run_deepbgc" not in out

    # Count exact passthrough vs execute antiSMASH jobs in Job stats table
    m_pass = re.search(r"^\s*stage_precomputed_antismash\s+(\d+)\s*$", out, flags=re.MULTILINE)
    m_exec = re.search(r"^\s*run_antismash\s+(\d+)\s*$", out, flags=re.MULTILINE)
    assert m_pass and int(m_pass.group(1)) == 3, f"Expected 3 passthrough jobs (Ref/GSA/Target), got:\n{out}"
    assert m_exec and int(m_exec.group(1)) == 3, f"Expected 3 scaffolded antiSMASH jobs, got:\n{out}"

    # Verify QUAST is completely decoupled from mining via --until quast_benchmark
    res_quast = subprocess.run(
        [
            smk,
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_path),
            "--directory",
            str(work_dir),
            "--until",
            "quast_benchmark",
            "-n",
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_quast.returncode == 0, f"--until quast_benchmark failed:\n{res_quast.stdout}\n{res_quast.stderr}"
    quast_out = res_quast.stdout + "\n" + res_quast.stderr
    assert "quast_benchmark" in quast_out
    for mining_job in ("stage_precomputed_antismash", "run_antismash", "bgc_quast_benchmark"):
        assert mining_job not in quast_out, f"quast_benchmark must not depend on {mining_job}"


def test_dryrun_mining_antismash_and_gecco_subset(tmp_path: Path):
    cfg_path, work_dir = _create_synthetic_study(
        tmp_path,
        mining_enabled=True,
        mining_tools=["antismash", "gecco"],
        use_precomputed_baseline=True,
        with_precomputed_jsons=True,
        create_db_dir=True,
    )
    res = subprocess.run(
        [
            _snakemake_bin(),
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_path),
            "--directory",
            str(work_dir),
            "-n",
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"antismash+gecco dry-run failed:\n{res.stdout}\n{res.stderr}"
    out = res.stdout + "\n" + res.stderr
    assert "run_antismash" in out
    assert "run_gecco" in out
    assert "run_deepbgc" not in out


def test_standalone_databases_default_antismash_only(tmp_path: Path):
    db_dir = tmp_path / "dbs"
    db_dir.mkdir()
    smk = _snakemake_bin()

    res_default = subprocess.run(
        [
            smk,
            "-s",
            str(DB_SNAKEFILE),
            "--config",
            f"db_dir={db_dir}",
            "--directory",
            str(db_dir),
            "-n",
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_default.returncode == 0, f"DB default dry-run failed:\n{res_default.stdout}\n{res_default.stderr}"
    out_def = res_default.stdout + "\n" + res_default.stderr
    assert "prepare_antismash_db" in out_def
    assert "prepare_deepbgc_db" not in out_def

    res_both = subprocess.run(
        [
            smk,
            "-s",
            str(DB_SNAKEFILE),
            "--config",
            f"db_dir={db_dir}",
            "tools=antismash,deepbgc",
            "--directory",
            str(db_dir),
            "-n",
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_both.returncode == 0
    out_both = res_both.stdout + "\n" + res_both.stderr
    assert "prepare_antismash_db" in out_both
    assert "prepare_deepbgc_db" in out_both
