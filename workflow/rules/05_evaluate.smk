from pathlib import Path


rule quast_benchmark:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
    output:
        report_tsv=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/evaluation/quast/report.tsv",
        transposed_tsv=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/evaluation/quast/transposed_report.tsv",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_evaluation_isolated.py"),
        outdir=lambda wildcards, output: str(Path(output.report_tsv).parent),
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_05_quast/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/quast.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--task quast "
        "--assemblies-manifest {input.assemblies_manifest:q} "
        "--output-dir {params.outdir:q} "
        "--threads {threads} > {log} 2>&1"


rule bgc_quast_benchmark:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
        quast_report=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/evaluation/quast/report.tsv",
        mining_statuses=lambda wildcards: CTX.sample_mining_status_targets(wildcards.condition_id, wildcards.sample_id),
    output:
        report_tsv=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/evaluation/bgc_quast/report.tsv",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_evaluation_isolated.py"),
        tools_dir=CTX.tools_dir,
        outdir=lambda wildcards, output: str(Path(output.report_tsv).parent),
        bgc_args=CTX.bgc_quast_args(),
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_05_bgc_quast/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/bgc_quast.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--task bgc_quast "
        "--assemblies-manifest {input.assemblies_manifest:q} "
        "--quast-report {input.quast_report:q} "
        "--mining-statuses {input.mining_statuses:q} "
        "--tools-dir {params.tools_dir:q} "
        "--output-dir {params.outdir:q} "
        "--threads {threads} "
        "{params.bgc_args} > {log} 2>&1"


rule ani_audit:
    input:
        sanitized_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
    output:
        ani_tsv=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/evaluation/ani/ani_summary.tsv",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_evaluation_isolated.py"),
        ani_method=CTX.ani_method,
        max_ani=CTX.anti_leakage_max_ani,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_05_ani/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/pyani_plus.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--task ani "
        "--sanitized-manifest {input.sanitized_manifest:q} "
        "--output-tsv {output.ani_tsv:q} "
        "--ani-method {params.ani_method:q} "
        "--anti-leakage-max-ani {params.max_ani} "
        "--threads {threads} > {log} 2>&1"
