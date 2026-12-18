"""Unit tests for config/schema.json and workflow/config_validator.py."""

from pathlib import Path
import pytest
import yaml

from workflow.config_validator import (
    ConfigValidationError,
    load_and_validate_config,
    load_and_validate_manifest,
)


def _base_config(mining_enabled: bool = False) -> dict:
    return {
        "experiment": {"id": "exp-01", "title": "Reference count sweep"},
        "paths": {
            "samples_tsv": "/config/samples.tsv",
            "data_root": "/data",
            "results_dir": "/results",
            "work_dir": "/results/work",
            "databases_dir": "/databases",
        },
        "sanitization": {
            "allowed_alphabet": "ATCGN",
            "replace_char": "N",
            "enforce_unique_headers_for_ragout": True,
        },
        "scaffolders": {"enabled": ["medusa", "multicsar", "ragout"]},
        "conditions": [
            {
                "condition_id": "REF_05",
                "panel_top_k": 5,
                "ani_band": [90.0, 99.0],
                "medusa_params": {
                    "distance_estimation": False,
                    "weighting_w2": False,
                    "random_rounds": 5,
                },
                "multicsar_params": {"aligner": "nuc", "weighting": False},
                "ragout_params": {
                    "tree_mode": "auto_synteny",
                    "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]],
                    "refine": False,
                    "solid_scaffolds": False,
                    "repeats": False,
                    "include_unplaced": False,
                },
                "standardization": {
                    "gap_padding_mode": "native",
                    "fixed_gap_bp": 100,
                },
            }
        ],
        "ani": {"enabled": False, "method": "anim", "anti_leakage_max_ani": 99.0},
        "mining": {
            "enabled": mining_enabled,
            "use_precomputed_baseline": True,
            "antismash_genefinding": "prodigal",
            "bgc_quast": {
                "merge_distance": 0,
                "min_bgc_length": 0,
                "edge_distance": 100,
                "bgc_level": "region",
            },
        },
        "execution": {
            "threads_per_job": 4,
            "scaffolder_timeout_sec": 3600,
            "keep_workdirs": False,
        },
    }


def test_valid_configs_exp01_through_exp04(tmp_path: Path):
    # Exp 01 (mining disabled, panel_top_k sweep)
    c1 = _base_config(mining_enabled=False)
    c1["conditions"].append({**c1["conditions"][0], "condition_id": "REF_20", "panel_top_k": 20})
    p1 = tmp_path / "exp01.yaml"
    p1.write_text(yaml.safe_dump(c1), encoding="utf-8")
    loaded1 = load_and_validate_config(p1)
    assert [c["condition_id"] for c in loaded1["conditions"]] == ["REF_05", "REF_20"]

    # Exp 02 (ANI calibration)
    c2 = _base_config(mining_enabled=False)
    c2["experiment"]["id"] = "exp-02"
    c2["ani"]["enabled"] = True
    c2["conditions"][0]["ani_band"] = [96.29, 98.78]
    p2 = tmp_path / "exp02.yaml"
    p2.write_text(yaml.safe_dump(c2), encoding="utf-8")
    loaded2 = load_and_validate_config(p2)
    assert loaded2["ani"]["enabled"] is True

    # Exp 03 (fixed gap padding)
    c3 = _base_config(mining_enabled=False)
    c3["experiment"]["id"] = "exp-03"
    c3["conditions"][0]["standardization"] = {"gap_padding_mode": "fixed", "fixed_gap_bp": 500}
    p3 = tmp_path / "exp03.yaml"
    p3.write_text(yaml.safe_dump(c3), encoding="utf-8")
    loaded3 = load_and_validate_config(p3)
    assert loaded3["conditions"][0]["standardization"]["fixed_gap_bp"] == 500


def test_mining_enabled_omitted_tools_defaults_strictly_to_antismash(tmp_path: Path):
    cfg = _base_config(mining_enabled=True)
    cfg["experiment"]["id"] = "exp-04"
    assert "tools" not in cfg["mining"]
    p = tmp_path / "exp04_default_tools.yaml"
    p.write_text(yaml.safe_dump(cfg), encoding="utf-8")

    loaded = load_and_validate_config(p)
    assert loaded["mining"]["tools"] == ["antismash"]

    # Also test explicit empty list or null
    cfg["mining"]["tools"] = []
    p2 = tmp_path / "exp04_empty_tools.yaml"
    p2.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    assert load_and_validate_config(p2)["mining"]["tools"] == ["antismash"]


@pytest.mark.parametrize(
    "mutator",
    [
        lambda c: c["scaffolders"].__setitem__("enabled", ["medusa", "links"]),
        lambda c: c["scaffolders"].__setitem__("enabled", []),
        lambda c: c["mining"].__setitem__("tools", ["prism"]),
        lambda c: c["conditions"].append(dict(c["conditions"][0])),  # duplicate condition_id
        lambda c: c["conditions"][0].__setitem__("ani_band", [98.0, 95.0]),
        lambda c: c["conditions"][0].__setitem__("ani_band", [95.0, 99.5]),  # > 99.0 anti-leakage
        lambda c: c["conditions"][0]["ragout_params"].__setitem__("tree_mode", "bad_mode"),
        lambda c: c.__setitem__("unexpected_top_key", 123),
    ],
)
def test_invalid_configs_raise_validation_error(tmp_path: Path, mutator):
    cfg = _base_config(mining_enabled=True)
    mutator(cfg)
    p = tmp_path / "bad.yaml"
    p.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    with pytest.raises(ConfigValidationError):
        load_and_validate_config(p)


def test_manifest_validation_structural_and_with_paths(tmp_path: Path):
    data_root = tmp_path / "data"
    guides = data_root / "guides" / "org1"
    guides.mkdir(parents=True)
    (guides / "ref1.fna").write_text(">r1\nACGT\n", encoding="utf-8")
    target = data_root / "org1_target.fasta"
    target.write_text(">t1\nACGT\n", encoding="utf-8")
    ref_fa = data_root / "org1_ref.fasta"
    ref_fa.write_text(">ref\nACGT\n", encoding="utf-8")

    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "sample_id\tgroup\ttarget_fasta\tguides_dir\treference_fasta\tgsa_fasta\tref_antismash_json\tgsa_antismash_json\ttarget_antismash_json\ttree_newick\n"
        "org1\tmarine\torg1_target.fasta\tguides/org1\torg1_ref.fasta\t\t\t\t\t\n",
        encoding="utf-8",
    )

    cfg = _base_config(mining_enabled=False)
    cfg["paths"]["data_root"] = str(data_root)

    rows_no_check = load_and_validate_manifest(manifest, config=cfg, check_paths=False)
    assert len(rows_no_check) == 1
    assert rows_no_check[0]["sample_id"] == "org1"

    rows_checked = load_and_validate_manifest(manifest, config=cfg, check_paths=True)
    assert len(rows_checked) == 1

    # Missing tree_newick when ragout tree_mode == "provided"
    cfg_tree = _base_config(mining_enabled=False)
    cfg_tree["paths"]["data_root"] = str(data_root)
    cfg_tree["conditions"][0]["ragout_params"]["tree_mode"] = "provided"
    with pytest.raises(ConfigValidationError, match="tree_newick"):
        load_and_validate_manifest(manifest, config=cfg_tree, check_paths=False)

    # Duplicate sample_id rejected
    dup_manifest = tmp_path / "dup.tsv"
    dup_manifest.write_text(
        "sample_id\tgroup\ttarget_fasta\tguides_dir\n"
        "org1\tmarine\torg1_target.fasta\tguides/org1\n"
        "org1\tmarine\torg1_target.fasta\tguides/org1\n",
        encoding="utf-8",
    )
    with pytest.raises(ConfigValidationError, match="Duplicate sample_id"):
        load_and_validate_manifest(dup_manifest, config=cfg, check_paths=False)

    # Missing required column rejected
    bad_cols = tmp_path / "bad_cols.tsv"
    bad_cols.write_text("sample_id\tgroup\ttarget_fasta\norg1\tmarine\torg1_target.fasta\n", encoding="utf-8")
    with pytest.raises(ConfigValidationError, match="guides_dir"):
        load_and_validate_manifest(bad_cols, check_paths=False)

    # Missing file rejected when check_paths=True
    missing_file = tmp_path / "missing.tsv"
    missing_file.write_text(
        "sample_id\tgroup\ttarget_fasta\tguides_dir\n"
        "org2\tmarine\tdoes_not_exist.fasta\tguides/org1\n",
        encoding="utf-8",
    )
    with pytest.raises(ConfigValidationError):
        load_and_validate_manifest(missing_file, config=cfg, check_paths=True)
