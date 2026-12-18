"""Shared provenance, file validation, and failure-audit utilities for RefScaff-Bench."""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import logging
from pathlib import Path
import platform
from typing import Any

ALLOWED_SCAFFOLDERS = ("medusa", "multicsar", "ragout")
ALLOWED_MINING_TOOLS = ("antismash", "gecco", "deepbgc")

STEP_REGISTRY = {
    1: {"name": "sanitization", "display_name": "FASTA Sanitization"},
    2: {"name": "scaffolding", "display_name": "Reference-Guided Scaffolding"},
    3: {"name": "standardization", "display_name": "Assembly Standardization"},
    4: {"name": "mining", "display_name": "BGC Genome Mining"},
    5: {"name": "evaluation", "display_name": "QUAST, BGC-QUAST & ANI Evaluation"},
    6: {"name": "reporting", "display_name": "Metrics, Provenance & Reporting"},
}
TOTAL_STEPS = len(STEP_REGISTRY)

NAME_MAP = {
    "medusa": "Medusa",
    "multicsar": "Multi-CSAR",
    "ragout": "Ragout",
    "antismash": "Antismash",
    "gecco": "Gecco",
    "deepbgc": "Deepbgc",
}

SCAFFOLDER_EXTS = {
    "medusa": "fasta",
    "multicsar": "fna",
    "ragout": "fasta",
}

MINING_TOOL_EXT = {
    "antismash": ".json",
    "gecco": ".clusters.tsv",
    "deepbgc": ".bgc.tsv",
}

FAILURE_AUDIT_COLUMNS = [
    "condition_id",
    "sample_id",
    "scaffolder",
    "status",
    "exit_code",
    "wall_seconds",
    "output_bytes",
    "output_sha256",
    "stderr_tail",
]


def utc_now_iso() -> str:
    """Return current UTC timestamp in ISO-8601 format."""
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def get_step_name(step_number: int) -> str:
    """Return the short step identifier for step_number (1-6)."""
    return STEP_REGISTRY[step_number]["name"]


def get_step_display_name(step_number: int) -> str:
    """Return the human-readable step title for step_number (1-6)."""
    return STEP_REGISTRY[step_number]["display_name"]


def get_log_dir(step_number: int, metadata_dir: str | Path = "logs") -> Path:
    """Return log/metadata directory for a pipeline step."""
    return Path(metadata_dir) / f"step_{step_number:02d}_{get_step_name(step_number)}"


def get_metadata_path(step_number: int, metadata_dir: str | Path = "logs") -> Path:
    """Return the metadata.json path for a pipeline step."""
    return get_log_dir(step_number, metadata_dir) / "metadata.json"


def collect_bytes_hash(payload: bytes) -> str:
    """Return full 64-hex SHA256 digest of raw bytes."""
    return f"sha256:{hashlib.sha256(payload).hexdigest()}"


def collect_file_hash(filepath: str | Path, strict: bool = False) -> str:
    """Return full 64-hex SHA256 digest of a file ('sha256:<64-hex>')."""
    path = Path(filepath)
    h = hashlib.sha256()
    try:
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(65536), b""):
                h.update(chunk)
        return f"sha256:{h.hexdigest()}"
    except (FileNotFoundError, PermissionError, IsADirectoryError):
        if strict:
            raise
        return "sha256:unavailable"


def file_exists_and_nonempty(filepath: str | Path) -> bool:
    """Return True if filepath is an existing regular file with size > 0."""
    p = Path(filepath)
    return p.is_file() and p.stat().st_size > 0


def get_file_size(filepath: str | Path) -> int:
    """Return file size in bytes, or 0 if not a regular file."""
    p = Path(filepath)
    return p.stat().st_size if p.is_file() else 0


def dir_exists_and_nonempty(dirpath: str | Path) -> bool:
    """Return True if dirpath is an existing directory containing at least one item."""
    p = Path(dirpath)
    return p.is_dir() and any(p.iterdir())


def is_valid_fasta(filepath: str | Path) -> bool:
    """Validate basic FASTA structure: starts with '>' and has >= 1 non-empty sequence line."""
    try:
        with Path(filepath).open("r", encoding="utf-8") as fh:
            first_line = fh.readline().strip()
            if not first_line.startswith(">") or len(first_line) < 2:
                return False
            for line in fh:
                stripped = line.strip()
                if stripped and not stripped.startswith(">"):
                    return True
        return False
    except (FileNotFoundError, PermissionError, UnicodeDecodeError):
        return False


def setup_step_logging(step_number: int, metadata_dir: str | Path = "logs") -> logging.Logger:
    """Configure file + console logger for a pipeline step."""
    log_dir = get_log_dir(step_number, metadata_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(f"refscaff.step_{step_number:02d}_{get_step_name(step_number)}")
    if logger.handlers:
        logger.handlers.clear()
    logger.setLevel(logging.DEBUG)

    fh = logging.FileHandler(log_dir / "step.log", mode="a", encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)-8s] %(message)s"))
    logger.addHandler(fh)

    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
    logger.addHandler(ch)
    return logger


class StepMetadataBuilder:
    """Constructs and writes SHA256-verifiable provenance metadata for each step."""

    def __init__(self, step_number: int, metadata_dir: str | Path = "logs"):
        self.step_number = step_number
        self.metadata_dir = Path(metadata_dir)
        self.name = get_step_name(step_number)
        self.display_name = get_step_display_name(step_number)
        self.started_at = utc_now_iso()
        self.sample_results: dict[str, dict[str, dict[str, Any]]] = {}
        self.tool_versions: dict[str, str] = {}
        self.parameters: dict[str, Any] = {}
        self.output_files: list[dict[str, Any]] = []
        self.output_flags: list[str] = []
        self._config_provenance: dict[str, Any] = {}
        self._inputs: dict[str, dict[str, Any]] = {}
        self._status = "success"
        self._summary: dict[str, Any] = {}

    def record_start(self) -> None:
        """Reset step start timestamp to current UTC time."""
        self.started_at = utc_now_iso()

    def set_status(self, status: str) -> None:
        """Explicitly set overall step status ('success', 'partial', or 'failed')."""
        if status not in ("success", "partial", "failed"):
            raise ValueError(f"Invalid status: {status}")
        self._status = status

    def set_config_provenance(
        self,
        config_path: str | Path,
        manifest_path: str | Path | None = None,
    ) -> None:
        """Record config.yaml and optional samples.tsv paths and 64-hex SHA256 digests."""
        prov: dict[str, Any] = {
            "config_path": str(config_path),
            "config_sha256": collect_file_hash(config_path),
        }
        if manifest_path is not None:
            prov["manifest_path"] = str(manifest_path)
            prov["manifest_sha256"] = collect_file_hash(manifest_path)
        self._config_provenance = prov

    def set_inputs(self, inputs: dict[str, str | Path | None]) -> None:
        """Record named input files with 64-hex SHA256 digests and sizes."""
        recorded: dict[str, dict[str, Any]] = {}
        for label, raw_path in inputs.items():
            if raw_path is None:
                recorded[label] = {"path": None, "sha256": None, "size_bytes": 0}
            else:
                recorded[label] = {
                    "path": str(raw_path),
                    "sha256": collect_file_hash(raw_path),
                    "size_bytes": get_file_size(raw_path),
                }
        self._inputs = recorded

    def set_parameters(self, params: dict[str, Any]) -> None:
        """Record exact parameter values used for the step."""
        self.parameters = dict(params)

    def add_tool_version(self, tool: str, version: str) -> None:
        """Record an executed tool version string."""
        self.tool_versions[tool] = version

    def add_output_file(self, filepath: str | Path) -> None:
        """Record an output file along with its 64-hex SHA256 digest and byte size."""
        self.output_files.append(
            {
                "path": str(filepath),
                "sha256": collect_file_hash(filepath),
                "size_bytes": get_file_size(filepath),
            }
        )

    def add_output_flag(self, flag_path: str | Path) -> None:
        """Record a Snakemake sentinel flag path."""
        self.output_flags.append(str(flag_path))

    def add_sample_result(
        self,
        condition_id: str,
        sample_id: str,
        result: dict[str, Any],
    ) -> None:
        """Record per-(condition_id, sample_id) execution result."""
        self.sample_results.setdefault(condition_id, {})[sample_id] = result

    def _iter_sample_entries(self) -> list[dict[str, Any]]:
        entries: list[dict[str, Any]] = []
        for cond_map in self.sample_results.values():
            entries.extend(cond_map.values())
        return entries

    def auto_determine_status(self) -> str:
        """Derive overall step status from recorded sample_results."""
        entries = self._iter_sample_entries()
        if not entries:
            self._status = "failed"
            return self._status
        statuses = [e.get("status") for e in entries]
        if all(s == "success" for s in statuses):
            self._status = "success"
        elif all(s == "failed" for s in statuses):
            self._status = "failed"
        else:
            self._status = "partial"
        return self._status

    def auto_set_summary(self, message_suffix: str = "") -> None:
        """Populate summary counters and human-readable summary from sample_results."""
        entries = self._iter_sample_entries()
        total = len(entries)
        succeeded = sum(1 for e in entries if e.get("status") == "success")
        failed = sum(1 for e in entries if e.get("status") == "failed")
        partial = sum(1 for e in entries if e.get("status") == "partial")
        readable = (
            f"Step {self.step_number} ({self.display_name}): "
            f"{succeeded}/{total} succeeded, {partial} partial, {failed} failed"
        )
        if message_suffix:
            readable += f". {message_suffix}"
        self._summary = {
            "total_jobs": total,
            "succeeded": succeeded,
            "partial": partial,
            "failed": failed,
            "human_readable": readable,
        }

    def build(self) -> dict[str, Any]:
        """Assemble the complete metadata dictionary."""
        finished_at = utc_now_iso()
        try:
            start_dt = datetime.datetime.fromisoformat(self.started_at)
            end_dt = datetime.datetime.fromisoformat(finished_at)
            duration = max(0.0, (end_dt - start_dt).total_seconds())
        except (TypeError, ValueError):
            duration = 0.0

        return {
            "step": {
                "number": self.step_number,
                "name": self.name,
                "display_name": self.display_name,
                "started_at": self.started_at,
                "finished_at": finished_at,
                "duration_seconds": round(duration, 3),
                "status": self._status,
            },
            "environment": {
                "hostname": platform.node(),
                "working_directory": str(Path.cwd()),
                "python_version": platform.python_version(),
            },
            "config": self._config_provenance,
            "inputs": self._inputs,
            "parameters": self.parameters,
            "tool_versions": self.tool_versions,
            "sample_results": self.sample_results,
            "outputs": {
                "files": self.output_files,
                "flags": self.output_flags,
                "total_files": len(self.output_files),
            },
            "summary": self._summary,
        }

    def write(self, output_path: str | Path | None = None) -> Path:
        """Build and write step metadata JSON atomically to disk."""
        dest = Path(output_path) if output_path is not None else get_metadata_path(self.step_number, self.metadata_dir)
        dest.parent.mkdir(parents=True, exist_ok=True)
        payload = self.build()
        tmp_dest = dest.with_suffix(".json.tmp")
        tmp_dest.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        tmp_dest.replace(dest)
        return dest


def assemble_run_provenance(
    step_metadata_paths: list[str | Path],
    output_path: str | Path,
    config_path: str | Path | None = None,
    manifest_path: str | Path | None = None,
) -> Path:
    """Aggregate per-step metadata JSON files into a single run_provenance.json ledger."""
    dest = Path(output_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    steps: list[dict[str, Any]] = []
    for sp in step_metadata_paths:
        p = Path(sp)
        if p.is_file():
            steps.append(json.loads(p.read_text(encoding="utf-8")))

    doc: dict[str, Any] = {
        "generated_at_utc": utc_now_iso(),
        "hostname": platform.node(),
        "python_version": platform.python_version(),
        "config_path": str(config_path) if config_path is not None else None,
        "config_sha256": collect_file_hash(config_path) if config_path is not None else None,
        "manifest_path": str(manifest_path) if manifest_path is not None else None,
        "manifest_sha256": collect_file_hash(manifest_path) if manifest_path is not None else None,
        "steps": steps,
    }
    tmp_dest = dest.with_suffix(".json.tmp")
    tmp_dest.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    tmp_dest.replace(dest)
    return dest


def write_failure_audit_tsv(
    status_json_paths: list[str | Path],
    output_tsv: str | Path,
) -> Path:
    """Aggregate per-job status JSON files into a structured failure_audit.tsv table."""
    dest = Path(output_tsv)
    dest.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    for sp in status_json_paths:
        p = Path(sp)
        if not p.is_file():
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        rows.append(
            {
                "condition_id": data.get("condition_id", ""),
                "sample_id": data.get("sample_id", ""),
                "scaffolder": data.get("scaffolder", ""),
                "status": data.get("status", "UNKNOWN"),
                "exit_code": data.get("exit_code", ""),
                "wall_seconds": data.get("wall_seconds", ""),
                "output_bytes": data.get("output_bytes", 0),
                "output_sha256": data.get("output_sha256", "sha256:unavailable"),
                "stderr_tail": str(data.get("stderr_tail", "")).replace("\t", " ").replace("\n", " "),
            }
        )

    rows.sort(key=lambda r: (str(r["condition_id"]), str(r["sample_id"]), str(r["scaffolder"])))
    tmp_dest = dest.with_suffix(".tsv.tmp")
    with tmp_dest.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FAILURE_AUDIT_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    tmp_dest.replace(dest)
    return dest
