"""Unit tests for scripts/run_scaffolder_isolated.py."""

import json
import os
from pathlib import Path
import stat
import subprocess
import sys

import pytest

from scripts.run_scaffolder_isolated import (
    build_nj_newick,
    parse_skani_sparse_to_distance_matrix,
    stage_ragout_unique_fastas,
    strip_ragout_prefixes,
)

RUNNER = Path(__file__).resolve().parent.parent / "scripts" / "run_scaffolder_isolated.py"


def _make_exe(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def test_build_nj_newick_known_4_taxon_tree_and_edge_cases():
    names = ["A", "B", "C", "D"]
    # Additive tree: ((A:0.02,B:0.02):0.05,(C:0.03,D:0.03):0.00)
    # Pairwise distances: d(A,B)=0.04, d(C,D)=0.06, d(A|B, C|D)=0.10
    dist = [
        [0.0, 0.04, 0.10, 0.10],
        [0.04, 0.0, 0.10, 0.10],
        [0.10, 0.10, 0.0, 0.06],
        [0.10, 0.10, 0.06, 0.0],
    ]
    nwk = build_nj_newick(names, dist)
    assert nwk.endswith(";")
    for taxon in names:
        assert taxon in nwk
    # A and B must form a cherry, C and D must form a cherry
    assert ("A:0.02" in nwk and "B:0.02" in nwk)
    assert ("C:0.03" in nwk and "D:0.03" in nwk)

    # 2-taxon and zero-distance clamping
    nwk2 = build_nj_newick(["target", "ref0"], [[0.0, 0.0], [0.0, 0.0]])
    assert nwk2 == "(target:1e-06,ref0:1e-06);"


def test_parse_skani_sparse_to_distance_matrix(tmp_path: Path):
    tsv = tmp_path / "skani.tsv"
    tsv.write_text(
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n"
        "/d/ref0.fna\t/d/target.fna\t97.50\t80.0\t75.0\n"
        "/d/ref1.fna\t/d/target.fna\t95.00\t70.0\t72.0\n",
        encoding="utf-8",
    )
    names = ["target", "ref0", "ref1"]
    mat = parse_skani_sparse_to_distance_matrix(tsv, names)
    assert mat[0][1] == pytest.approx(0.025)
    assert mat[1][0] == pytest.approx(0.025)
    assert mat[0][2] == pytest.approx(0.05)
    assert mat[1][2] == pytest.approx(0.5)  # fallback for unaligned pair


def test_stage_ragout_unique_fastas_and_prefix_stripping(tmp_path: Path):
    target = tmp_path / "target.fasta"
    target.write_text(">contig_1\nACGTACGT\n>contig_2\nTTTTGGGG\n", encoding="utf-8")
    guides = tmp_path / "guides"
    guides.mkdir()
    # Mixed extensions (.fna, .fasta, .fa) all with colliding header >contig_1
    (guides / "g1.fna").write_text(">contig_1\nAAAAACCCCC\n", encoding="utf-8")
    (guides / "g2.fasta").write_text(">contig_1\nGGGGTTTTTT\n", encoding="utf-8")
    (guides / "g3.fa").write_text(">contig_1\nCCCCCCCCCC\n", encoding="utf-8")

    staged_target, staged_refs = stage_ragout_unique_fastas(target, guides, tmp_path / "stage")
    assert len(staged_refs) == 3
    all_headers = []
    for p in [staged_target] + [rp for _, rp in staged_refs]:
        all_headers.extend(
            line[1:].strip().split()[0]
            for line in p.read_text(encoding="utf-8").splitlines()
            if line.startswith(">")
        )
    assert len(all_headers) == len(set(all_headers)) == 5
    assert "target__contig_1" in all_headers

    scaffolds_raw = tmp_path / "target_scaffolds.fasta"
    scaffolds_raw.write_text(">chr_ref0__contig_1\nACGTACGT\n>target__contig_2\nTTTTGGGG\n", encoding="utf-8")
    unplaced_raw = tmp_path / "target_unplaced.fasta"
    unplaced_raw.write_text(">target__contig_3\nATATATAT\n", encoding="utf-8")
    final_out = tmp_path / "ragout_final.fasta"
    strip_ragout_prefixes(scaffolds_raw, final_out, unplaced_fasta=unplaced_raw, include_unplaced=True)
    txt = final_out.read_text(encoding="utf-8")
    assert ">chr_contig_1" in txt
    assert ">contig_2" in txt
    assert ">contig_3" in txt
    assert "ref0__" not in txt and "target__" not in txt


def test_isolated_runner_medusa_multicsar_ragout_and_failure_capture(tmp_path: Path):
    mock_bin = tmp_path / "mock_bin"
    tools_dir = tmp_path / "tools"
    sanitized_dir = tmp_path / "sanitized"
    sanitized_dir.mkdir(parents=True, exist_ok=True)
    target = sanitized_dir / "target.fasta"
    target.write_text(">ctg1\nACGTACGTACGT\n", encoding="utf-8")
    guides = tmp_path / "guides"
    guides.mkdir()
    (guides / "g1.fna").write_text(">r1\nACGTACGTACGT\n", encoding="utf-8")

    # 1. Mock MeDuSa (also writes <input>_SUMMARY next to the -i path)
    _make_exe(
        mock_bin / "medusa",
        "#!/usr/bin/env python3\n"
        "import sys, pathlib\n"
        "args = sys.argv[1:]\n"
        "inp = args[args.index('-i') + 1]\n"
        "out = pathlib.Path(args[args.index('-o') + 1])\n"
        "assert '-d' in args and '-w2' in args\n"
        "pathlib.Path(inp + '_SUMMARY').write_text('medusa summary\\n', encoding='utf-8')\n"
        "out.write_text('>scf1\\nACGTACGTACGT\\n')\n",
    )

    # 2. Mock PHP + Multi-CSAR
    _make_exe(
        mock_bin / "php",
        "#!/usr/bin/env python3\n"
        "import sys, pathlib\n"
        "args = sys.argv[1:]\n"
        "outdir = pathlib.Path(args[args.index('-o') + 1])\n"
        "outdir.mkdir(parents=True, exist_ok=True)\n"
        "suf = 'nuc.ws' if '-w' in args else 'nuc'\n"
        "(outdir / f'multi-csar.{suf}.out.fna').write_text('>mc1\\nACGTACGTACGT\\n')\n",
    )
    (tools_dir / "Multi-CSAR").mkdir(parents=True)
    (tools_dir / "Multi-CSAR" / "multi-csar.php").write_text("<?php\n", encoding="utf-8")

    # 3. Mock Ragout (fail first synteny attempt, succeed second) + mock skani
    rag_state = tmp_path / "rag_calls.txt"
    _make_exe(
        mock_bin / "ragout",
        "#!/usr/bin/env python3\n"
        "import sys, pathlib\n"
        f"state = pathlib.Path({str(rag_state)!r})\n"
        "args = sys.argv[1:]\n"
        "rcp = pathlib.Path(args[0]).read_text()\n"
        "outdir = pathlib.Path(args[args.index('-o') + 1])\n"
        "outdir.mkdir(parents=True, exist_ok=True)\n"
        "if '5000,500,100' in rcp:\n"
        "    sys.stderr.write('synteny 5000 failed\\n')\n"
        "    sys.exit(1)\n"
        "(outdir / 'target_scaffolds.fasta').write_text('>chr_ref0__r1\\nACGTACGTACGT\\n')\n"
        "(outdir / 'target_unplaced.fasta').write_text('')\n",
    )
    _make_exe(
        mock_bin / "skani",
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv[1:]\n"
        "out = args[args.index('-o') + 1]\n"
        "with open(out, 'w') as fh:\n"
        "    fh.write('Ref\\tQuery\\tANI\\tAF1\\tAF2\\n')\n"
        "    fh.write('ref0.fasta\\ttarget.fasta\\t97.5\\t80\\t80\\n')\n",
    )

    env = dict(os.environ)
    env["PATH"] = f"{mock_bin}:{env.get('PATH', '')}"

    # Run MeDuSa
    med_out = tmp_path / "out_medusa.fasta"
    med_status = tmp_path / "status_medusa.json"
    r1 = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "medusa",
            "--condition-id", "c1", "--sample-id", "s1",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(med_out), "--status-json", str(med_status),
            "--workdir", str(tmp_path / "w_med"),
            "--params-json", json.dumps({"distance_estimation": True, "weighting_w2": True, "random_rounds": 5}),
        ],
        env=env, capture_output=True, text=True,
    )
    assert r1.returncode == 0, r1.stderr
    st1 = json.loads(med_status.read_text(encoding="utf-8"))
    assert st1["status"] == "SUCCESS" and st1["output_sha256"].startswith("sha256:") and len(st1["output_sha256"]) == 71
    # Verify MeDuSa target symlink & <input>_SUMMARY are strictly isolated inside w_med
    assert (tmp_path / "w_med" / "target.fasta").is_symlink()
    assert (tmp_path / "w_med" / "target.fasta_SUMMARY").is_file()
    assert not (sanitized_dir / "target.fasta_SUMMARY").exists()
    assert list(sanitized_dir.iterdir()) == [target]

    # Run Multi-CSAR
    mc_out = tmp_path / "out_mc.fasta"
    mc_status = tmp_path / "status_mc.json"
    r2 = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "multicsar",
            "--condition-id", "c1", "--sample-id", "s1",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(mc_out), "--status-json", str(mc_status),
            "--workdir", str(tmp_path / "w_mc"),
            "--tools-dir", str(tools_dir),
            "--params-json", json.dumps({"aligner": "nuc", "weighting": True}),
        ],
        env=env, capture_output=True, text=True,
    )
    assert r2.returncode == 0, r2.stderr
    assert json.loads(mc_status.read_text(encoding="utf-8"))["status"] == "SUCCESS"

    # Run Ragout auto_synteny (fallback) + auto_ani_nj
    rag_out = tmp_path / "out_rag.fasta"
    rag_status = tmp_path / "status_rag.json"
    r3 = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "ragout",
            "--condition-id", "c1", "--sample-id", "s1",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(rag_out), "--status-json", str(rag_status),
            "--workdir", str(tmp_path / "w_rag"),
            "--params-json", json.dumps({"tree_mode": "auto_synteny", "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]]}),
        ],
        env=env, capture_output=True, text=True,
    )
    assert r3.returncode == 0, r3.stderr
    assert ">chr_r1" in rag_out.read_text(encoding="utf-8")

    rag_nj_out = tmp_path / "out_rag_nj.fasta"
    rag_nj_status = tmp_path / "status_rag_nj.json"
    r4 = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "ragout",
            "--condition-id", "c1", "--sample-id", "s1",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(rag_nj_out), "--status-json", str(rag_nj_status),
            "--workdir", str(tmp_path / "w_rag_nj"),
            "--params-json", json.dumps({"tree_mode": "auto_ani_nj", "synteny_blocks_schedule": [[500, 100, 50]]}),
        ],
        env=env, capture_output=True, text=True,
    )
    assert r4.returncode == 0, r4.stderr
    assert ".tree =" in (tmp_path / "w_rag_nj" / "ragout.rcp").read_text(encoding="utf-8")

    # Failure & Timeout capture
    _make_exe(mock_bin / "medusa", "#!/usr/bin/env python3\nimport sys\nsys.stderr.write('boom')\nsys.exit(2)\n")
    fail_out = tmp_path / "fail.fasta"
    fail_status = tmp_path / "fail_status.json"
    r_fail = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "medusa",
            "--condition-id", "c1", "--sample-id", "s_fail",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(fail_out), "--status-json", str(fail_status),
            "--workdir", str(tmp_path / "w_fail"),
            "--capture-failure",
        ],
        env=env, capture_output=True, text=True,
    )
    assert r_fail.returncode == 0
    fst = json.loads(fail_status.read_text(encoding="utf-8"))
    assert fst["status"] == "FAILED" and fst["exit_code"] == 2 and "boom" in fst["stderr_tail"]
    assert not fail_out.exists()

    _make_exe(mock_bin / "medusa", "#!/usr/bin/env python3\nimport time\ntime.sleep(5)\n")
    to_status = tmp_path / "to_status.json"
    r_to = subprocess.run(
        [
            sys.executable, str(RUNNER),
            "--scaffolder", "medusa",
            "--condition-id", "c1", "--sample-id", "s_to",
            "--target-fasta", str(target), "--guides-dir", str(guides),
            "--output-fasta", str(tmp_path / "to.fasta"), "--status-json", str(to_status),
            "--workdir", str(tmp_path / "w_to"),
            "--timeout-sec", "1",
            "--capture-failure",
        ],
        env=env, capture_output=True, text=True,
    )
    assert r_to.returncode == 0
    tst = json.loads(to_status.read_text(encoding="utf-8"))
    assert tst["status"] == "TIMEOUT" and tst["exit_code"] == 124
