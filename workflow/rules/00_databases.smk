"""Standalone database download workflow (defaults strictly to antiSMASH)."""

from pathlib import Path
import sys

_REPO_ROOT = str(Path(workflow.basedir).parent.parent)
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from workflow.dag_helpers import resolve_db_workflow_config

DB_CFG = resolve_db_workflow_config(config)
DB_DIR = DB_CFG["db_dir"]


rule all:
    input:
        DB_CFG["targets"],


rule prepare_antismash_db:
    output:
        ready=f"{DB_DIR}/antismash_db/.ready",
    params:
        outdir=lambda wildcards, output: str(Path(output.ready).parent),
    log:
        f"{DB_DIR}/logs/prepare_antismash_db.log",
    conda:
        "../../envs/antismash.yaml"
    shell:
        "mkdir -p {params.outdir} $(dirname {log}) && "
        "download-antismash-databases --database-dir {params.outdir} > {log} 2>&1 && "
        "touch {output.ready}"


rule prepare_deepbgc_db:
    output:
        ready=f"{DB_DIR}/deepbgc_db/.ready",
    params:
        outdir=lambda wildcards, output: str(Path(output.ready).parent),
    log:
        f"{DB_DIR}/logs/prepare_deepbgc_db.log",
    conda:
        "../../envs/deepbgc.yaml"
    shell:
        "mkdir -p {params.outdir} $(dirname {log}) && "
        "DEEPBGC_DOWNLOADS_DIR={params.outdir} deepbgc download > {log} 2>&1 && "
        "touch {output.ready}"
