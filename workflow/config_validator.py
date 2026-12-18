"""Declarative configuration and sample manifest validator for RefScaff-Bench."""

from __future__ import annotations

import copy
import csv
import json
from pathlib import Path
from typing import Any

import jsonschema
import yaml

REQUIRED_MANIFEST_COLUMNS = ("sample_id", "group", "target_fasta", "guides_dir")
OPTIONAL_MANIFEST_COLUMNS = (
    "reference_fasta",
    "gsa_fasta",
    "ref_antismash_json",
    "gsa_antismash_json",
    "target_antismash_json",
    "tree_newick",
)
FASTA_EXTENSIONS = (".fna", ".fasta", ".fa")
DEFAULT_SCHEMA_PATH = Path(__file__).resolve().parent.parent / "config" / "schema.json"


class ConfigValidationError(ValueError):
    """Raised when config.yaml or samples.tsv fails schema or invariant validation."""


def _load_schema(schema_path: Path | str | None = None) -> dict[str, Any]:
    path = Path(schema_path) if schema_path is not None else DEFAULT_SCHEMA_PATH
    if not path.is_file():
        raise ConfigValidationError(f"Schema file not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _apply_config_defaults(config: dict[str, Any]) -> dict[str, Any]:
    """Normalize omitted optional blocks while preserving pre-registered semantics."""
    cfg = copy.deepcopy(config)
    cfg.setdefault("sanitization", {})
    cfg["sanitization"].setdefault("allowed_alphabet", "ATCGN")
    cfg["sanitization"].setdefault("replace_char", "N")
    cfg["sanitization"].setdefault("enforce_unique_headers_for_ragout", True)

    cfg.setdefault("ani", {})
    cfg["ani"].setdefault("enabled", False)
    cfg["ani"].setdefault("method", "anim")
    cfg["ani"].setdefault("anti_leakage_max_ani", 99.0)

    cfg.setdefault("mining", {})
    mining_enabled = bool(cfg["mining"].get("enabled", False))
    cfg["mining"]["enabled"] = mining_enabled
    tools = cfg["mining"].get("tools")
    if mining_enabled:
        if tools is None or tools == []:
            cfg["mining"]["tools"] = ["antismash"]
    elif tools is None:
        cfg["mining"]["tools"] = []
    cfg["mining"].setdefault("use_precomputed_baseline", True)
    cfg["mining"].setdefault("antismash_genefinding", "prodigal")

    cfg.setdefault("execution", {})
    cfg["execution"].setdefault("threads_per_job", 4)
    cfg["execution"].setdefault("scaffolder_timeout_sec", 14400)
    cfg["execution"].setdefault("keep_workdirs", False)

    for cond in cfg.get("conditions", []):
        cond.setdefault("medusa_params", {})
        cond.setdefault("multicsar_params", {})
        cond.setdefault("ragout_params", {})
        cond["ragout_params"].setdefault("tree_mode", "auto_synteny")
        cond.setdefault("standardization", {})
        cond["standardization"].setdefault("gap_padding_mode", "native")
        cond["standardization"].setdefault("fixed_gap_bp", 100)

    return cfg


def load_and_validate_config(
    config_path: Path | str,
    schema_path: Path | str | None = None,
) -> dict[str, Any]:
    """Load config.yaml, validate against schema.json, and enforce domain invariants."""
    path = Path(config_path)
    if not path.is_file():
        raise ConfigValidationError(f"Configuration file not found: {path}")

    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ConfigValidationError(f"Configuration must be a YAML mapping: {path}")

    schema = _load_schema(schema_path)
    try:
        jsonschema.validate(instance=raw, schema=schema)
    except jsonschema.ValidationError as exc:
        loc = ".".join(str(p) for p in exc.absolute_path) or "<root>"
        raise ConfigValidationError(f"Config schema error at '{loc}': {exc.message}") from exc

    cfg = _apply_config_defaults(raw)
    max_allowed_ani = float(cfg["ani"]["anti_leakage_max_ani"])

    seen_conditions: set[str] = set()
    for cond in cfg["conditions"]:
        cid = cond["condition_id"]
        if cid in seen_conditions:
            raise ConfigValidationError(f"Duplicate condition_id: '{cid}'")
        seen_conditions.add(cid)

        ani_band = cond.get("ani_band")
        if ani_band is not None:
            low, high = float(ani_band[0]), float(ani_band[1])
            if low >= high:
                raise ConfigValidationError(
                    f"Condition '{cid}' has invalid ani_band [{low}, {high}]: min must be < max."
                )
            if high > max_allowed_ani:
                raise ConfigValidationError(
                    f"Condition '{cid}' ani_band upper bound {high} exceeds "
                    f"ani.anti_leakage_max_ani ({max_allowed_ani})."
                )

    return cfg


def _resolve_manifest_path(raw_value: str, data_root: Path) -> Path:
    p = Path(raw_value)
    return p if p.is_absolute() else (data_root / p)


def load_and_validate_manifest(
    manifest_path: Path | str,
    config: dict[str, Any] | None = None,
    check_paths: bool = False,
) -> list[dict[str, str]]:
    """Load samples.tsv, verify required columns/IDs, and optionally check filesystem paths."""
    path = Path(manifest_path)
    if not path.is_file():
        raise ConfigValidationError(f"Sample manifest not found: {path}")

    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise ConfigValidationError(f"Empty sample manifest header: {path}")

        fieldnames = [c.strip() for c in reader.fieldnames]
        for req in REQUIRED_MANIFEST_COLUMNS:
            if req not in fieldnames:
                raise ConfigValidationError(
                    f"Sample manifest missing required column '{req}': {path}"
                )

        allowed_cols = set(REQUIRED_MANIFEST_COLUMNS) | set(OPTIONAL_MANIFEST_COLUMNS)
        unknown_cols = [c for c in fieldnames if c not in allowed_cols]
        if unknown_cols:
            raise ConfigValidationError(
                f"Sample manifest contains unsupported columns {unknown_cols}: {path}"
            )

        rows: list[dict[str, str]] = []
        seen_ids: set[str] = set()
        for idx, raw_row in enumerate(reader, start=2):
            row = {k: (v.strip() if v is not None else "") for k, v in raw_row.items()}
            for req in REQUIRED_MANIFEST_COLUMNS:
                if not row.get(req):
                    raise ConfigValidationError(
                        f"Manifest row {idx} missing value for required column '{req}'"
                    )
            sid = row["sample_id"]
            if sid in seen_ids:
                raise ConfigValidationError(f"Duplicate sample_id '{sid}' in {path}")
            seen_ids.add(sid)
            for opt in OPTIONAL_MANIFEST_COLUMNS:
                row.setdefault(opt, "")
            rows.append(row)

    if not rows:
        raise ConfigValidationError(f"Sample manifest contains zero sample rows: {path}")

    if config is not None:
        ragout_enabled = "ragout" in config.get("scaffolders", {}).get("enabled", [])
        needs_tree = ragout_enabled and any(
            cond.get("ragout_params", {}).get("tree_mode") == "provided"
            for cond in config.get("conditions", [])
        )
        if needs_tree:
            missing_tree = [r["sample_id"] for r in rows if not r.get("tree_newick")]
            if missing_tree:
                raise ConfigValidationError(
                    f"ragout_params.tree_mode='provided' requires 'tree_newick' for samples: {missing_tree}"
                )

    if check_paths:
        data_root = (
            Path(config["paths"]["data_root"])
            if config and config.get("paths", {}).get("data_root")
            else path.parent
        )
        for row in rows:
            sid = row["sample_id"]
            target = _resolve_manifest_path(row["target_fasta"], data_root)
            if not target.is_file() or target.stat().st_size == 0:
                raise ConfigValidationError(
                    f"Sample '{sid}' target_fasta missing or empty: {target}"
                )
            guides = _resolve_manifest_path(row["guides_dir"], data_root)
            if not guides.is_dir():
                raise ConfigValidationError(
                    f"Sample '{sid}' guides_dir is not a directory: {guides}"
                )
            guide_fastas = [
                f for f in guides.iterdir()
                if f.is_file() and f.suffix.lower() in FASTA_EXTENSIONS and f.stat().st_size > 0
            ]
            if not guide_fastas:
                raise ConfigValidationError(
                    f"Sample '{sid}' guides_dir contains no non-empty FASTA files: {guides}"
                )
            for opt_col in OPTIONAL_MANIFEST_COLUMNS:
                val = row.get(opt_col, "")
                if val:
                    opt_path = _resolve_manifest_path(val, data_root)
                    if not opt_path.is_file() or opt_path.stat().st_size == 0:
                        raise ConfigValidationError(
                            f"Sample '{sid}' {opt_col} missing or empty: {opt_path}"
                        )

    return rows
