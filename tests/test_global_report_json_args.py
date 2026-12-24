"""Regression tests for JSON-or-file CLI parsing in generate_global_report.py."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import scripts.reporting.generate_global_report as ggr


def _make_large_entries(count: int = 70) -> list[dict[str, str]]:
    """Build >10 KB list of report entry dicts simulating large benchmarks."""
    entries = [
        {
            "condition_id": "REF_20",
            "sample_id": f"GCA_{i:09d}",
            "group": "Bacteria",
            "path": (
                f"/results/work/REF_20/GCA_{i:09d}/evaluation/quast/"
                f"segment_{i:04d}_{'x' * 60}/transposed_report.tsv"
            ),
        }
        for i in range(count)
    ]
    assert len(json.dumps(entries)) > 10_000
    return entries


def test_main_accepts_large_inline_json_without_stat(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    entries = _make_large_entries(70)
    raw_quast = json.dumps(entries)
    raw_bgc = json.dumps(entries[:2])
    captured: dict[str, object] = {}

    def _fake_generate(**kwargs: object) -> dict[str, Path]:
        captured.update(kwargs)
        return {}

    def _boom_is_file(self: Path) -> bool:
        raise OSError(36, "File name too long")

    monkeypatch.setattr(ggr, "generate_global_outputs", _fake_generate)
    monkeypatch.setattr(Path, "is_file", _boom_is_file)

    rc = ggr.main(
        [
            "--config",
            str(tmp_path / "config.yaml"),
            "--quast-json",
            raw_quast,
            "--bgc-json",
            raw_bgc,
            "--results-dir",
            str(tmp_path / "results"),
        ]
    )
    assert rc == 0
    assert captured["quast_entries"] == entries
    assert captured["bgc_entries"] == entries[:2]


def test_main_accepts_json_file_paths(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    entries = _make_large_entries(70)
    q_file = tmp_path / "q.json"
    b_file = tmp_path / "b.json"
    q_file.write_text(json.dumps(entries), encoding="utf-8")
    b_file.write_text("[]", encoding="utf-8")
    captured: dict[str, object] = {}

    def _fake_generate(**kwargs: object) -> dict[str, Path]:
        captured.update(kwargs)
        return {}

    monkeypatch.setattr(ggr, "generate_global_outputs", _fake_generate)

    rc = ggr.main(
        [
            "--config",
            str(tmp_path / "config.yaml"),
            "--quast-json",
            str(q_file),
            "--bgc-json",
            str(b_file),
            "--results-dir",
            str(tmp_path / "results"),
        ]
    )
    assert rc == 0
    assert captured["quast_entries"] == entries
    assert captured["bgc_entries"] == []


def test_load_json_or_file_edge_cases():
    assert ggr._load_json_or_file("  \n\t [1, 2, 3]") == [1, 2, 3]
    assert ggr._load_json_or_file("  {\"a\": 1}") == {"a": 1}
    assert ggr._load_json_or_file("[]") == []
    with pytest.raises(json.JSONDecodeError):
        ggr._load_json_or_file("nonexistent_not_json_path.json")
