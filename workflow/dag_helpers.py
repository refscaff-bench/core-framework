"""Pure-Python Snakemake 9 DAG context and input/output path builders for RefScaff-Bench."""

from __future__ import annotations

import json
import os
from pathlib import Path
import shlex
import sys
from typing import Any

from workflow.common import ALLOWED_MINING_TOOLS, NAME_MAP
from workflow.config_validator import (
    ConfigValidationError,
    load_and_validate_config,
    load_and_validate_manifest,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
ALLOWED_DB_TOOLS = ("antismash", "deepbgc")
PRECOMPUTED_COLUMN_BY_ASSEMBLY = {
    "Reference": "ref_antismash_json",
    "GSA": "gsa_antismash_json",
    "Target": "target_antismash_json",
}


class WorkflowContext:
    """Validated runtime context providing deterministic DAG paths and CLI arguments."""

    def __init__(
        self,
        config_path: Path,
        config: dict[str, Any],
        manifest_path: Path,
        manifest_rows: list[dict[str, str]],
    ) -> None:
        self.config_path = config_path
        self.config = config
        self.manifest_path = manifest_path
        self.manifest_rows = manifest_rows
        self.rows_by_id = {r["sample_id"]: r for r in manifest_rows}
        self.conditions_by_id = {c["condition_id"]: c for c in config["conditions"]}
        self.condition_ids = [c["condition_id"] for c in config["conditions"]]
        self.sample_ids = [r["sample_id"] for r in manifest_rows]
        self.enabled_scaffolders = list(config["scaffolders"]["enabled"])

        self.python_bin = sys.executable
        self.orchestrator_bin_dir = str(Path(sys.executable).resolve().parent)
        self.repo_root = REPO_ROOT
        self.tools_dir = os.environ.get("REFSCFF_TOOLS_DIR", str(REPO_ROOT / "tools"))

        self.data_root = self._resolve_rel(config["paths"]["data_root"], config_path.parent)
        self.results_root = str(self._resolve_rel(config["paths"]["results_dir"], config_path.parent))
        self.work_root = str(self._resolve_rel(config["paths"]["work_dir"], config_path.parent))
        raw_db = config["paths"].get("databases_dir")
        self.databases_dir = str(self._resolve_rel(raw_db, config_path.parent)) if raw_db else ""

        self.mining_enabled = bool(config["mining"]["enabled"])
        self.mining_tools = list(config["mining"]["tools"]) if self.mining_enabled else []
        self.use_precomputed_baseline = bool(config["mining"].get("use_precomputed_baseline", True))
        self.antismash_genefinding = str(config["mining"].get("antismash_genefinding", "prodigal"))
        self.ani_enabled = bool(config["ani"]["enabled"])
        self.ani_method = str(config["ani"].get("method", "anim"))
        self.anti_leakage_max_ani = float(config["ani"].get("anti_leakage_max_ani", 99.0))
        self.threads_per_job = int(config["execution"].get("threads_per_job", 4))
        self.timeout_sec = int(config["execution"].get("scaffolder_timeout_sec", 14400))

    @staticmethod
    def _resolve_rel(raw_path: str, base_dir: Path) -> Path:
        p = Path(raw_path)
        return p if p.is_absolute() else (base_dir / p).resolve()

    def script_path(self, rel_path: str) -> str:
        return str(self.repo_root / "scripts" / rel_path)

    def _resolve_sample_path(self, raw_val: str) -> Path:
        p = Path(raw_val)
        return p if p.is_absolute() else (self.data_root / p)

    def sample_target_path(self, sample_id: str) -> str:
        return str(self._resolve_sample_path(self.rows_by_id[sample_id]["target_fasta"]))

    def sample_reference_path(self, sample_id: str) -> str:
        raw = self.rows_by_id[sample_id].get("reference_fasta", "")
        return str(self._resolve_sample_path(raw)) if raw else ""

    def sample_gsa_path(self, sample_id: str) -> str:
        raw = self.rows_by_id[sample_id].get("gsa_fasta", "")
        return str(self._resolve_sample_path(raw)) if raw else ""

    def sample_guides_dir(self, sample_id: str) -> str:
        return str(self._resolve_sample_path(self.rows_by_id[sample_id]["guides_dir"]))

    def sanitize_inputs(self, sample_id: str) -> list[str]:
        row = self.rows_by_id[sample_id]
        paths = [str(self._resolve_sample_path(row["target_fasta"]))]
        for opt in ("reference_fasta", "gsa_fasta"):
            if row.get(opt):
                paths.append(str(self._resolve_sample_path(row[opt])))
        guides_dir = self._resolve_sample_path(row["guides_dir"])
        if guides_dir.is_dir():
            for gf in sorted(guides_dir.iterdir()):
                if gf.is_file() and gf.suffix.lower() in (".fna", ".fasta", ".fa"):
                    paths.append(str(gf))
        return paths

    def sanitize_extra_args(self, condition_id: str, sample_id: str) -> str:
        cond = self.conditions_by_id[condition_id]
        args: list[str] = []
        ref = self.sample_reference_path(sample_id)
        if ref:
            args.extend(["--reference-fasta", shlex.quote(ref)])
        gsa = self.sample_gsa_path(sample_id)
        if gsa:
            args.extend(["--gsa-fasta", shlex.quote(gsa)])
        top_k = cond.get("panel_top_k")
        if top_k is not None:
            args.extend(["--panel-top-k", str(int(top_k))])
        args.extend(["--allowed", shlex.quote(self.config["sanitization"]["allowed_alphabet"])])
        args.extend(["--replace-with", shlex.quote(self.config["sanitization"]["replace_char"])])
        return " ".join(args)

    def panel_top_k_arg(self, condition_id: str) -> str:
        top_k = self.conditions_by_id[condition_id].get("panel_top_k")
        return f"--panel-top-k {int(top_k)}" if top_k is not None else ""

    def scaffolder_params_quoted(self, condition_id: str, scaffolder: str) -> str:
        cond = self.conditions_by_id[condition_id]
        key = f"{scaffolder}_params"
        return shlex.quote(json.dumps(cond.get(key, {})))

    def ragout_tree_cli_arg(self, condition_id: str, sample_id: str) -> str:
        cond = self.conditions_by_id[condition_id]
        mode = cond.get("ragout_params", {}).get("tree_mode", "auto_synteny")
        raw_tree = self.rows_by_id[sample_id].get("tree_newick", "")
        if mode == "provided" and raw_tree:
            return f"--tree-newick {shlex.quote(str(self._resolve_sample_path(raw_tree)))}"
        return ""

    def enabled_scaffolder_status_paths(self, condition_id: str, sample_id: str) -> list[str]:
        return [
            f"{self.work_root}/{condition_id}/{sample_id}/scaffold/{tool}/job_status.json"
            for tool in self.enabled_scaffolders
        ]

    def standardization_args(self, condition_id: str) -> str:
        std = self.conditions_by_id[condition_id].get("standardization", {})
        mode = std.get("gap_padding_mode", "native")
        gap_bp = int(std.get("fixed_gap_bp", 100))
        return f"--gap-padding-mode {shlex.quote(mode)} --fixed-gap-bp {gap_bp}"

    def sample_assemblies(self, sample_id: str) -> list[str]:
        row = self.rows_by_id[sample_id]
        labels: list[str] = []
        if row.get("reference_fasta"):
            labels.append("Reference")
        if row.get("gsa_fasta"):
            labels.append("GSA")
        labels.append("Target")
        for tool in self.enabled_scaffolders:
            labels.append(NAME_MAP[tool])
        return labels

    def precomputed_antismash_path(self, sample_id: str, assembly_label: str) -> str:
        col = PRECOMPUTED_COLUMN_BY_ASSEMBLY.get(assembly_label)
        if not col:
            return ""
        raw = self.rows_by_id[sample_id].get(col, "")
        return str(self._resolve_sample_path(raw)) if raw else ""

    def has_precomputed_antismash(self, sample_id: str, assembly_label: str) -> bool:
        return bool(self.use_precomputed_baseline and self.precomputed_antismash_path(sample_id, assembly_label))

    def mining_status_target(self, condition_id: str, sample_id: str, tool: str, assembly_label: str) -> str:
        if tool == "antismash" and self.has_precomputed_antismash(sample_id, assembly_label):
            return f"{self.work_root}/{condition_id}/{sample_id}/mining/antismash/{assembly_label}/passthrough_status.json"
        return f"{self.work_root}/{condition_id}/{sample_id}/mining/{tool}/{assembly_label}/mined_status.json"

    def sample_mining_status_targets(self, condition_id: str, sample_id: str) -> list[str]:
        if not self.mining_enabled:
            return []
        targets: list[str] = []
        for tool in self.mining_tools:
            for asm in self.sample_assemblies(sample_id):
                targets.append(self.mining_status_target(condition_id, sample_id, tool, asm))
        return targets

    def bgc_quast_args(self) -> str:
        bq = self.config.get("mining", {}).get("bgc_quast", {})
        parts = [
            f"--merge-distance {int(bq.get('merge_distance', 0))}",
            f"--min-bgc-length {int(bq.get('min_bgc_length', 0))}",
            f"--edge-distance {int(bq.get('edge_distance', 100))}",
            f"--bgc-level {shlex.quote(str(bq.get('bgc_level', 'region')))}",
        ]
        return " ".join(parts)

    def quast_transposed_path(self, condition_id: str, sample_id: str) -> str:
        return f"{self.work_root}/{condition_id}/{sample_id}/evaluation/quast/transposed_report.tsv"

    def bgc_quast_report_path(self, condition_id: str, sample_id: str) -> str:
        return f"{self.work_root}/{condition_id}/{sample_id}/evaluation/bgc_quast/report.tsv"

    def ani_summary_path(self, condition_id: str, sample_id: str) -> str:
        return f"{self.work_root}/{condition_id}/{sample_id}/evaluation/ani/ani_summary.tsv"

    def sample_plot_inputs(self, condition_id: str, sample_id: str) -> dict[str, str]:
        inputs = {"quast_tsv": self.quast_transposed_path(condition_id, sample_id)}
        if self.mining_enabled:
            inputs["bgc_quast_tsv"] = self.bgc_quast_report_path(condition_id, sample_id)
        return inputs

    def sample_plot_bgc_arg(self, condition_id: str, sample_id: str) -> str:
        if self.mining_enabled:
            return f"--bgc-quast-tsv {shlex.quote(self.bgc_quast_report_path(condition_id, sample_id))}"
        return ""

    def global_report_inputs(self) -> list[str]:
        items: list[str] = []
        for cid in self.condition_ids:
            for sid in self.sample_ids:
                items.append(self.quast_transposed_path(cid, sid))
                items.append(f"{self.results_root}/plots/{cid}/{sid}/plots_manifest.json")
                items.append(f"{self.work_root}/{cid}/{sid}/sanitized/step_01_metadata.json")
                items.append(f"{self.work_root}/{cid}/{sid}/standardized/step_03_metadata.json")
                items.extend(self.enabled_scaffolder_status_paths(cid, sid))
                if self.mining_enabled:
                    items.append(self.bgc_quast_report_path(cid, sid))
                if self.ani_enabled:
                    items.append(self.ani_summary_path(cid, sid))
        return items

    def global_report_outputs(self) -> list[str]:
        outs = [
            f"{self.results_root}/summary_tables/quast_metrics.tsv",
            f"{self.results_root}/summary_tables/quast_metrics.csv",
            f"{self.results_root}/summary_tables/failure_audit.tsv",
            f"{self.results_root}/summary_tables/portal_export.json",
            f"{self.results_root}/provenance/run_provenance.json",
            f"{self.results_root}/report/index.html",
        ]
        if self.mining_enabled:
            outs.extend(
                [
                    f"{self.results_root}/summary_tables/bgc_metrics.tsv",
                    f"{self.results_root}/summary_tables/bgc_metrics.csv",
                ]
            )
        return outs

    def global_quast_entries_json(self) -> str:
        entries = [
            {
                "condition_id": cid,
                "sample_id": sid,
                "group": self.rows_by_id[sid]["group"],
                "path": self.quast_transposed_path(cid, sid),
            }
            for cid in self.condition_ids
            for sid in self.sample_ids
        ]
        return json.dumps(entries)

    def global_quast_entries_quoted(self) -> str:
        return shlex.quote(self.global_quast_entries_json())

    def global_bgc_entries_json(self) -> str:
        if not self.mining_enabled:
            return "[]"
        entries = [
            {
                "condition_id": cid,
                "sample_id": sid,
                "group": self.rows_by_id[sid]["group"],
                "path": self.bgc_quast_report_path(cid, sid),
            }
            for cid in self.condition_ids
            for sid in self.sample_ids
        ]
        return json.dumps(entries)

    def global_bgc_entries_quoted(self) -> str:
        return shlex.quote(self.global_bgc_entries_json())

    def write_global_report_manifests(self, manifest_dir: str | Path) -> tuple[Path, Path]:
        target_dir = Path(manifest_dir)
        target_dir.mkdir(parents=True, exist_ok=True)
        quast_manifest = target_dir / "quast_entries.json"
        bgc_manifest = target_dir / "bgc_entries.json"
        quast_manifest.write_text(self.global_quast_entries_json(), encoding="utf-8")
        bgc_manifest.write_text(self.global_bgc_entries_json(), encoding="utf-8")
        return quast_manifest, bgc_manifest

    def global_status_jsons_args(self) -> str:
        paths = [
            p
            for cid in self.condition_ids
            for sid in self.sample_ids
            for p in self.enabled_scaffolder_status_paths(cid, sid)
        ]
        return " ".join(shlex.quote(p) for p in paths)

    def global_step_metadata_args(self) -> str:
        paths = []
        for cid in self.condition_ids:
            for sid in self.sample_ids:
                paths.append(f"{self.work_root}/{cid}/{sid}/sanitized/step_01_metadata.json")
                paths.append(f"{self.work_root}/{cid}/{sid}/standardized/step_03_metadata.json")
        return " ".join(shlex.quote(p) for p in paths)

    def global_plot_manifests_args(self) -> str:
        paths = [
            f"{self.results_root}/plots/{cid}/{sid}/plots_manifest.json"
            for cid in self.condition_ids
            for sid in self.sample_ids
        ]
        return " ".join(shlex.quote(p) for p in paths)

    def all_targets(self) -> list[str]:
        targets = list(self.global_report_outputs())
        if self.ani_enabled:
            for cid in self.condition_ids:
                for sid in self.sample_ids:
                    targets.append(self.ani_summary_path(cid, sid))
        return targets

    def all_wildcard_regex(self, values: list[str]) -> str:
        import re

        return "|".join(re.escape(v) for v in values)

    def allowed_mining_tools_regex(self) -> str:
        return "|".join(ALLOWED_MINING_TOOLS)


def load_workflow_context(raw_config: dict[str, Any], workflow_obj: Any) -> WorkflowContext:
    """Resolve configfile + manifest from Snakemake workflow object and validate both."""
    cfg_files = list(getattr(workflow_obj, "overwrite_configfiles", []) or [])
    if cfg_files:
        cfg_path = Path(cfg_files[-1]).resolve()
    elif raw_config.get("config_file"):
        cfg_path = Path(str(raw_config["config_file"])).resolve()
    else:
        raise ConfigValidationError(
            "No --configfile supplied to workflow/Snakefile."
        )

    cfg = load_and_validate_config(cfg_path)
    raw_manifest = Path(cfg["paths"]["samples_tsv"])
    manifest_path = raw_manifest if raw_manifest.is_absolute() else (cfg_path.parent / raw_manifest).resolve()
    rows = load_and_validate_manifest(manifest_path, config=cfg, check_paths=True)
    return WorkflowContext(cfg_path, cfg, manifest_path, rows)


def resolve_db_workflow_config(raw_config: dict[str, Any]) -> dict[str, Any]:
    """Resolve parameters for standalone workflow/rules/00_databases.smk."""
    db_dir = str(raw_config.get("db_dir") or "/databases")
    raw_tools = raw_config.get("tools", "antismash")
    if isinstance(raw_tools, str):
        tools = [t.strip() for t in raw_tools.split(",") if t.strip()]
    elif isinstance(raw_tools, (list, tuple)):
        tools = [str(t).strip() for t in raw_tools if str(t).strip()]
    else:
        raise ConfigValidationError(f"Invalid tools specification: {raw_tools!r}")

    if not tools:
        tools = ["antismash"]

    invalid = [t for t in tools if t not in ALLOWED_DB_TOOLS]
    if invalid:
        raise ConfigValidationError(
            f"Unsupported database tool(s) {invalid}. Allowed: {list(ALLOWED_DB_TOOLS)}"
        )

    targets: list[str] = []
    if "antismash" in tools:
        targets.append(f"{db_dir}/antismash_db/.ready")
    if "deepbgc" in tools:
        targets.append(f"{db_dir}/deepbgc_db/.ready")

    return {
        "db_dir": db_dir,
        "tools": tools,
        "targets": targets,
    }
