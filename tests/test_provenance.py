"""Unit tests for 64-hex SHA256 provenance in workflow/common.py."""

import hashlib
import json
from pathlib import Path
import re

import pytest

from workflow.common import (
    StepMetadataBuilder,
    assemble_run_provenance,
    collect_file_hash,
)

SHA256_RE = re.compile(r"^sha256:[0-9a-f]{64}$")


def test_collect_file_hash_full_64_hex_and_missing(tmp_path: Path):
    f = tmp_path / "sample.txt"
    payload = b"refscaff-bench provenance test\n"
    f.write_bytes(payload)

    expected = f"sha256:{hashlib.sha256(payload).hexdigest()}"
    digest = collect_file_hash(f)
    assert SHA256_RE.match(digest)
    assert len(digest) == 71  # "sha256:" (7) + 64 hex chars
    assert digest == expected

    missing = tmp_path / "missing.txt"
    assert collect_file_hash(missing, strict=False) == "sha256:unavailable"
    with pytest.raises(FileNotFoundError):
        collect_file_hash(missing, strict=True)


def test_step_metadata_builder_provenance_and_serialization(tmp_path: Path):
    cfg = tmp_path / "config.yaml"
    cfg.write_text("experiment:\n  id: exp-04\n", encoding="utf-8")
    manifest = tmp_path / "samples.tsv"
    manifest.write_text("sample_id\tgroup\norg1\tmarine\n", encoding="utf-8")
    out_fa = tmp_path / "Medusa.fasta"
    out_fa.write_text(">scf1\nACGTACGT\n", encoding="utf-8")

    builder = StepMetadataBuilder(step_number=2, metadata_dir=tmp_path / "logs")
    builder.record_start()
    builder.set_config_provenance(cfg, manifest)
    builder.set_inputs({"target_fasta": str(manifest)})
    builder.set_parameters({"scaffolder": "medusa", "random_rounds": 5})
    builder.add_tool_version("medusa", "1.6")
    builder.add_output_file(out_fa)
    builder.add_sample_result("default", "org1", {"status": "success", "outputs": {"medusa": str(out_fa)}})
    builder.add_sample_result("default", "org2", {"status": "failed", "errors": ["exit code 1"]})
    builder.auto_determine_status()
    builder.auto_set_summary()

    meta_path = builder.write()
    assert meta_path.is_file()
    data = json.loads(meta_path.read_text(encoding="utf-8"))

    assert data["step"]["status"] == "partial"
    assert data["step"]["started_at"].endswith("+00:00") or data["step"]["started_at"].endswith("Z")
    assert SHA256_RE.match(data["config"]["config_sha256"])
    assert SHA256_RE.match(data["config"]["manifest_sha256"])
    assert SHA256_RE.match(data["inputs"]["target_fasta"]["sha256"])
    assert SHA256_RE.match(data["outputs"]["files"][0]["sha256"])
    assert data["tool_versions"]["medusa"] == "1.6"
    assert data["sample_results"]["default"]["org1"]["status"] == "success"
    assert data["sample_results"]["default"]["org2"]["status"] == "failed"

    prov_path = tmp_path / "run_provenance.json"
    assemble_run_provenance([meta_path], prov_path, config_path=cfg, manifest_path=manifest)
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    assert SHA256_RE.match(prov["config_sha256"])
    assert SHA256_RE.match(prov["manifest_sha256"])
    assert len(prov["steps"]) == 1
    assert prov["steps"][0]["step"]["number"] == 2
