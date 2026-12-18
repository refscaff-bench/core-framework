#!/usr/bin/env python3
"""Isolated per-job runner for MeDuSa, Multi-CSAR, and Ragout with structured failure capture."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from typing import Any

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from workflow.common import (
    ALLOWED_SCAFFOLDERS,
    collect_file_hash,
    is_valid_fasta,
    utc_now_iso,
)

FASTA_EXTENSIONS = (".fna", ".fasta", ".fa")
RAGOUT_PREFIX_RE = re.compile(r"^(target|ref\d+)__")


def discover_guide_fastas(guides_dir: Path, panel_top_k: int | None = None) -> list[Path]:
    """Return sorted non-empty guide FASTAs (.fna/.fasta/.fa) optionally sliced to top_k."""
    if not guides_dir.is_dir():
        raise FileNotFoundError(f"Guides directory not found: {guides_dir}")
    guides = sorted(
        f for f in guides_dir.iterdir()
        if f.is_file() and f.suffix.lower() in FASTA_EXTENSIONS and f.stat().st_size > 0
    )
    if panel_top_k is not None:
        if panel_top_k < 1:
            raise ValueError(f"panel_top_k must be >= 1, got {panel_top_k}")
        guides = guides[:panel_top_k]
    if not guides:
        raise ValueError(f"No guide FASTAs found in {guides_dir}")
    return guides


def count_fasta_stats(fasta_path: Path) -> tuple[int, int]:
    """Return (contig_count, total_bp) for a FASTA file."""
    count = 0
    total_bp = 0
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        count += 1
        total_bp += len(rec.seq)
    return count, total_bp


def build_nj_newick(
    names: list[str],
    dist_matrix: list[list[float]],
    min_branch: float = 1e-6,
) -> str:
    """Construct a Newick tree string from a symmetric distance matrix via Neighbor-Joining."""
    n_init = len(names)
    if n_init < 2:
        raise ValueError("Neighbor-Joining requires at least 2 taxa")
    if len(dist_matrix) != n_init or any(len(row) != n_init for row in dist_matrix):
        raise ValueError("Distance matrix dimensions must match len(names)")

    nodes: dict[int, str] = {i: name for i, name in enumerate(names)}
    dist: dict[int, dict[int, float]] = {
        i: {j: float(dist_matrix[i][j]) for j in range(n_init)}
        for i in range(n_init)
    }
    active = list(range(n_init))
    next_id = n_init

    while len(active) > 2:
        n = len(active)
        row_sum = {i: sum(dist[i][j] for j in active if j != i) for i in active}

        best_key = (float("inf"), float("inf"))
        best_pair = (active[0], active[1])
        for idx_a in range(n):
            i = active[idx_a]
            for idx_b in range(idx_a + 1, n):
                j = active[idx_b]
                q_val = (n - 2) * dist[i][j] - row_sum[i] - row_sum[j]
                key = (round(q_val, 12), dist[i][j])
                if key < best_key:
                    best_key = key
                    best_pair = (i, j)

        i, j = best_pair
        d_ij = dist[i][j]
        branch_i = max(min_branch, 0.5 * d_ij + (row_sum[i] - row_sum[j]) / (2.0 * (n - 2)))
        branch_j = max(min_branch, d_ij - branch_i)

        new_node = next_id
        next_id += 1
        nodes[new_node] = f"({nodes[i]}:{branch_i:.8g},{nodes[j]}:{branch_j:.8g})"

        remaining = [k for k in active if k not in (i, j)]
        dist[new_node] = {new_node: 0.0}
        for k in remaining:
            d_nk = max(0.0, 0.5 * (dist[i][k] + dist[j][k] - d_ij))
            dist[new_node][k] = d_nk
            dist[k][new_node] = d_nk

        active = remaining + [new_node]

    a, b = active[0], active[1]
    half_ab = max(min_branch, 0.5 * dist[a][b])
    return f"({nodes[a]}:{half_ab:.8g},{nodes[b]}:{half_ab:.8g});"


def parse_skani_sparse_to_distance_matrix(
    tsv_path: Path | str,
    names: list[str],
    min_dist: float = 1e-6,
    fallback_dist: float = 0.5,
) -> list[list[float]]:
    """Parse `skani triangle -E` sparse output into a symmetric distance matrix (1 - ANI/100)."""
    n = len(names)
    mat = [[0.0 if i == j else fallback_dist for j in range(n)] for i in range(n)]

    def _match_idx(filepath: str) -> int | None:
        stem = Path(filepath).stem
        if stem in names:
            return names.index(stem)
        for idx, name in enumerate(names):
            if stem.startswith(name):
                return idx
        return None

    lines = Path(tsv_path).read_text(encoding="utf-8").splitlines()
    for line in lines[1:]:
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        i = _match_idx(parts[0])
        j = _match_idx(parts[1])
        if i is None or j is None or i == j:
            continue
        try:
            ani = float(parts[2])
        except ValueError:
            continue
        dist_val = max(min_dist, 1.0 - (ani / 100.0))
        mat[i][j] = dist_val
        mat[j][i] = dist_val
    return mat


def _write_prefixed_fasta(src: Path, dst: Path, prefix: str) -> None:
    records: list[SeqRecord] = []
    for rec in SeqIO.parse(str(src), "fasta"):
        if not rec.seq:
            continue
        new_id = f"{prefix}{rec.id}"
        rec.id = new_id
        rec.name = new_id
        rec.description = new_id
        records.append(rec)
    if not records:
        raise ValueError(f"Empty FASTA encountered while staging for Ragout: {src}")
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w", encoding="utf-8") as fh:
        SeqIO.write(records, fh, "fasta")


def stage_ragout_unique_fastas(
    target_fasta: Path,
    guides_dir: Path,
    staging_dir: Path,
    panel_top_k: int | None = None,
) -> tuple[Path, list[tuple[str, Path]]]:
    """Stage target and all guide FASTAs with unique sequence IDs required by Sibelia/Ragout."""
    staging_dir.mkdir(parents=True, exist_ok=True)
    staged_target = staging_dir / "target.fasta"
    _write_prefixed_fasta(target_fasta, staged_target, "target__")

    guides = discover_guide_fastas(guides_dir, panel_top_k=panel_top_k)
    staged_refs: list[tuple[str, Path]] = []
    for idx, guide_path in enumerate(guides):
        alias = f"ref{idx}"
        staged_ref = staging_dir / f"{alias}.fasta"
        _write_prefixed_fasta(guide_path, staged_ref, f"{alias}__")
        staged_refs.append((alias, staged_ref))
    return staged_target, staged_refs


def strip_ragout_prefixes(
    scaffolds_fasta: Path,
    output_fasta: Path,
    unplaced_fasta: Path | None = None,
    include_unplaced: bool = False,
) -> None:
    """Strip staging prefixes (`target__`, `refN__`) from Ragout outputs."""
    if not scaffolds_fasta.is_file() or scaffolds_fasta.stat().st_size == 0:
        raise ValueError(f"Ragout produced no scaffolds FASTA: {scaffolds_fasta}")

    out_records: list[SeqRecord] = []
    sources = [scaffolds_fasta]
    if include_unplaced and unplaced_fasta is not None and unplaced_fasta.is_file() and unplaced_fasta.stat().st_size > 0:
        sources.append(unplaced_fasta)

    for src in sources:
        for rec in SeqIO.parse(str(src), "fasta"):
            clean_id = re.sub(r"^chr_ref\d+__", "chr_", rec.id)
            clean_id = RAGOUT_PREFIX_RE.sub("", clean_id)
            rec.id = clean_id
            rec.name = clean_id
            rec.description = clean_id
            out_records.append(rec)

    if not out_records:
        raise ValueError(f"No valid records after stripping Ragout prefixes from {scaffolds_fasta}")

    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    with output_fasta.open("w", encoding="utf-8") as fh:
        SeqIO.write(out_records, fh, "fasta")


def _stage_guide_symlinks(guides: list[Path], refs_dir: Path) -> None:
    if refs_dir.exists():
        shutil.rmtree(refs_dir)
    refs_dir.mkdir(parents=True, exist_ok=True)
    for idx, g in enumerate(guides):
        ext = g.suffix or ".fna"
        (refs_dir / f"ref_{idx:03d}_{g.stem}{ext}").symlink_to(g.resolve())


def _run_subprocess(
    cmd: list[str],
    cwd: Path,
    timeout_sec: int,
) -> tuple[int, str, str, bool]:
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd),
            capture_output=True,
            text=True,
            timeout=timeout_sec,
        )
        return proc.returncode, proc.stdout, proc.stderr, False
    except subprocess.TimeoutExpired as exc:
        stderr = (exc.stderr or "") if isinstance(exc.stderr, str) else (exc.stderr.decode(errors="replace") if exc.stderr else "")
        stdout = (exc.stdout or "") if isinstance(exc.stdout, str) else (exc.stdout.decode(errors="replace") if exc.stdout else "")
        return 124, stdout, f"Command timed out after {timeout_sec}s\n{stderr}", True


def _execute_medusa(
    target_fasta: Path,
    guides: list[Path],
    output_fasta: Path,
    workdir: Path,
    params: dict[str, Any],
    timeout_sec: int,
) -> tuple[int, str, list[str], bool]:
    workdir_abs = workdir.resolve()
    cwd_dir = workdir_abs / "cwd"
    refs_dir = workdir_abs / "refs"
    cwd_dir.mkdir(parents=True, exist_ok=True)
    _stage_guide_symlinks(guides, refs_dir)

    # Stage a target symlink inside workdir so medusa writes <input>_SUMMARY here, not in sanitized/
    staged_target = workdir_abs / "target.fasta"
    if staged_target.exists() or staged_target.is_symlink():
        staged_target.unlink()
    staged_target.symlink_to(target_fasta.resolve())

    cmd = [
        "medusa",
        "-i", str(staged_target),
        "-f", str(refs_dir),
        "-o", str(output_fasta.resolve()),
        "-v",
    ]
    if params.get("distance_estimation"):
        cmd.append("-d")
    if params.get("weighting_w2"):
        cmd.append("-w2")
    random_rounds = params.get("random_rounds")
    if random_rounds is not None:
        cmd.extend(["-random", str(int(random_rounds))])

    rc, stdout, stderr, timed_out = _run_subprocess(cmd, cwd=cwd_dir, timeout_sec=timeout_sec)
    combined_err = (stderr or stdout)[-2000:]
    return rc, combined_err, cmd, timed_out


def _execute_multicsar(
    target_fasta: Path,
    guides: list[Path],
    output_fasta: Path,
    workdir: Path,
    tools_dir: Path,
    params: dict[str, Any],
    timeout_sec: int,
) -> tuple[int, str, list[str], bool]:
    mc_script = tools_dir / "Multi-CSAR" / "multi-csar.php"
    if not mc_script.is_file():
        return 127, f"Multi-CSAR entrypoint not found: {mc_script}", ["php", str(mc_script)], False

    refs_dir = workdir / "refs"
    out_dir = workdir / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    _stage_guide_symlinks(guides, refs_dir)

    aligner = params.get("aligner", "nuc")
    if aligner not in ("nuc", "pro"):
        raise ValueError(f"Unsupported Multi-CSAR aligner: {aligner!r}")

    cmd = [
        "php",
        str(mc_script.resolve()),
        "-t", str(target_fasta.resolve()),
        "-r", str(refs_dir.resolve()),
        "-o", str(out_dir.resolve()),
        f"--{aligner}",
    ]
    if params.get("weighting"):
        cmd.append("-w")

    rc, stdout, stderr, timed_out = _run_subprocess(cmd, cwd=workdir, timeout_sec=timeout_sec)
    if rc == 0:
        expected_name = f"multi-csar.{aligner}.ws.out.fna" if params.get("weighting") else f"multi-csar.{aligner}.out.fna"
        candidate = out_dir / expected_name
        if not candidate.is_file():
            matches = [
                f for f in sorted(out_dir.iterdir())
                if f.is_file() and f.suffix.lower() in (".fna", ".fasta") and f.name != target_fasta.name
            ]
            candidate = matches[0] if matches else candidate
        if candidate.is_file() and candidate.stat().st_size > 0:
            output_fasta.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(candidate, output_fasta)
        else:
            rc = 1
            stderr = f"{stderr}\nMulti-CSAR exited 0 but produced no output FASTA in {out_dir}"
    return rc, (stderr or stdout)[-2000:], cmd, timed_out


def _execute_ragout(
    target_fasta: Path,
    guides_dir: Path,
    output_fasta: Path,
    workdir: Path,
    params: dict[str, Any],
    timeout_sec: int,
    threads: int,
    panel_top_k: int | None,
    tree_newick: Path | None,
) -> tuple[int, str, list[str], bool]:
    staging_dir = workdir / "staged"
    ragout_out = workdir / "ragout_out"
    staged_target, staged_refs = stage_ragout_unique_fastas(
        target_fasta=target_fasta,
        guides_dir=guides_dir,
        staging_dir=staging_dir,
        panel_top_k=panel_top_k,
    )

    tree_mode = params.get("tree_mode", "auto_synteny")
    tree_line = ""
    if tree_mode == "provided":
        if tree_newick is None or not tree_newick.is_file():
            return 2, f"tree_mode='provided' requires valid Newick file, got {tree_newick}", ["ragout"], False
        tree_line = f".tree = {tree_newick.read_text(encoding='utf-8').strip()}"
    elif tree_mode == "auto_ani_nj":
        skani_out = workdir / "skani_triangle.tsv"
        fasta_inputs = [staged_target] + [rp for _, rp in staged_refs]
        names = ["target"] + [alias for alias, _ in staged_refs]
        sk_cmd = ["skani", "triangle", "-E", "-t", str(threads), "-o", str(skani_out)] + [str(p) for p in fasta_inputs]
        s_rc, s_out, s_err, s_to = _run_subprocess(sk_cmd, cwd=workdir, timeout_sec=timeout_sec)
        if s_rc != 0:
            return s_rc, (s_err or s_out)[-2000:], sk_cmd, s_to
        dist_mat = parse_skani_sparse_to_distance_matrix(skani_out, names)
        nwk = build_nj_newick(names, dist_mat)
        tree_line = f".tree = {nwk}"
    elif tree_mode != "auto_synteny":
        raise ValueError(f"Unsupported ragout tree_mode: {tree_mode!r}")

    recipe_lines = [
        ".target = target",
        f"target.fasta = {staged_target.resolve()}",
        f".references = {','.join(alias for alias, _ in staged_refs)}",
    ]
    for alias, ref_path in staged_refs:
        recipe_lines.append(f"{alias}.fasta = {ref_path.resolve()}")
    if tree_line:
        recipe_lines.append(tree_line)

    schedule = params.get("synteny_blocks_schedule") or [
        [5000, 500, 100],
        [1000, 500, 100],
        [500, 100, 50],
        [200, 50, 20],
    ]

    last_rc = 1
    last_err = ""
    last_cmd: list[str] = []
    timed_out = False
    start_t = time.monotonic()

    for blocks in schedule:
        elapsed = time.monotonic() - start_t
        remaining = max(1, int(timeout_sec - elapsed))
        if elapsed >= timeout_sec:
            return 124, f"Ragout exceeded total timeout {timeout_sec}s", last_cmd or ["ragout"], True

        recipe_path = workdir / "ragout.rcp"
        blocks_str = ",".join(str(int(b)) for b in blocks)
        recipe_path.write_text("\n".join(recipe_lines + [f".blocks = {blocks_str}"]) + "\n", encoding="utf-8")

        cmd = ["ragout", str(recipe_path.resolve()), "-o", str(ragout_out.resolve()), "--overwrite", "-t", str(threads)]
        if params.get("refine"):
            cmd.append("--refine")
        if params.get("solid_scaffolds"):
            cmd.append("--solid-scaffolds")
        if params.get("repeats"):
            cmd.append("--repeats")

        last_cmd = cmd
        rc, stdout, stderr, is_to = _run_subprocess(cmd, cwd=workdir, timeout_sec=remaining)
        last_rc = rc
        last_err = (stderr or stdout)[-2000:]
        if is_to:
            timed_out = True
            break
        scf_raw = ragout_out / "target_scaffolds.fasta"
        if rc == 0 and scf_raw.is_file() and scf_raw.stat().st_size > 0:
            strip_ragout_prefixes(
                scaffolds_fasta=scf_raw,
                output_fasta=output_fasta,
                unplaced_fasta=ragout_out / "target_unplaced.fasta",
                include_unplaced=bool(params.get("include_unplaced", False)),
            )
            return 0, "", cmd, False

    return last_rc, last_err, last_cmd, timed_out


def run_scaffolder_job(
    scaffolder: str,
    condition_id: str,
    sample_id: str,
    target_fasta: str | Path,
    guides_dir: str | Path,
    output_fasta: str | Path,
    status_json: str | Path,
    workdir: str | Path,
    timeout_sec: int = 14400,
    threads: int = 4,
    panel_top_k: int | None = None,
    tools_dir: str | Path | None = None,
    params: dict[str, Any] | None = None,
    tree_newick: str | Path | None = None,
) -> dict[str, Any]:
    """Execute one isolated (condition, sample, scaffolder) run and write job_status.json."""
    if scaffolder not in ALLOWED_SCAFFOLDERS:
        raise ValueError(f"Disallowed scaffolder '{scaffolder}'. Allowed: {ALLOWED_SCAFFOLDERS}")

    target_p = Path(target_fasta)
    guides_p = Path(guides_dir)
    out_p = Path(output_fasta)
    status_p = Path(status_json)
    work_p = Path(workdir)
    work_p.mkdir(parents=True, exist_ok=True)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    status_p.parent.mkdir(parents=True, exist_ok=True)

    if out_p.exists():
        out_p.unlink()

    resolved_tools = Path(tools_dir) if tools_dir is not None else Path(os.environ.get("REFSCFF_TOOLS_DIR", REPO_ROOT / "tools"))
    job_params = dict(params or {})
    t0 = time.monotonic()

    guides = discover_guide_fastas(guides_p, panel_top_k=panel_top_k)

    if scaffolder == "medusa":
        rc, stderr_tail, cmd, timed_out = _execute_medusa(target_p, guides, out_p, work_p, job_params, timeout_sec)
    elif scaffolder == "multicsar":
        rc, stderr_tail, cmd, timed_out = _execute_multicsar(target_p, guides, out_p, work_p, resolved_tools, job_params, timeout_sec)
    else:
        tree_p = Path(tree_newick) if tree_newick else None
        rc, stderr_tail, cmd, timed_out = _execute_ragout(
            target_p, guides_p, out_p, work_p, job_params, timeout_sec, threads, panel_top_k, tree_p
        )

    wall_seconds = round(time.monotonic() - t0, 3)
    valid = (rc == 0) and is_valid_fasta(out_p)
    if not valid and out_p.exists():
        out_p.unlink()

    if timed_out:
        status_label = "TIMEOUT"
        rc = 124
    elif valid:
        status_label = "SUCCESS"
    else:
        status_label = "FAILED"
        if rc == 0:
            rc = 1
            stderr_tail = f"{stderr_tail}\nOutput FASTA missing or invalid: {out_p}".strip()

    contigs, total_bp = count_fasta_stats(out_p) if valid else (0, 0)
    record: dict[str, Any] = {
        "timestamp_utc": utc_now_iso(),
        "condition_id": condition_id,
        "sample_id": sample_id,
        "scaffolder": scaffolder,
        "status": status_label,
        "exit_code": rc,
        "wall_seconds": wall_seconds,
        "command": cmd,
        "stderr_tail": stderr_tail[-1000:],
        "valid_fasta": valid,
        "output_path": str(out_p),
        "output_bytes": out_p.stat().st_size if valid else 0,
        "contig_count": contigs,
        "total_bp": total_bp,
        "output_sha256": collect_file_hash(out_p) if valid else "sha256:unavailable",
    }
    status_p.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Isolated scaffolder runner with structured failure capture.")
    p.add_argument("--scaffolder", required=True, choices=ALLOWED_SCAFFOLDERS)
    p.add_argument("--condition-id", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--target-fasta", required=True)
    p.add_argument("--guides-dir", required=True)
    p.add_argument("--output-fasta", required=True)
    p.add_argument("--status-json", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--timeout-sec", type=int, default=14400)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--panel-top-k", type=int, default=None)
    p.add_argument("--tools-dir", default=None)
    p.add_argument("--params-json", default="{}")
    p.add_argument("--tree-newick", default=None)
    p.add_argument("--capture-failure", action="store_true")
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    params = json.loads(args.params_json) if args.params_json else {}
    record = run_scaffolder_job(
        scaffolder=args.scaffolder,
        condition_id=args.condition_id,
        sample_id=args.sample_id,
        target_fasta=args.target_fasta,
        guides_dir=args.guides_dir,
        output_fasta=args.output_fasta,
        status_json=args.status_json,
        workdir=args.workdir,
        timeout_sec=args.timeout_sec,
        threads=args.threads,
        panel_top_k=args.panel_top_k,
        tools_dir=args.tools_dir,
        params=params,
        tree_newick=args.tree_newick,
    )
    if record["status"] == "SUCCESS" or args.capture_failure:
        return 0
    return int(record["exit_code"]) or 1


if __name__ == "__main__":
    sys.exit(main())
