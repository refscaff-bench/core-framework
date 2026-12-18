from pathlib import Path


rule scaffold_medusa:
    input:
        manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
        target=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/target.fasta",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/scaffold/medusa/job_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_scaffolder_isolated.py"),
        guides_dir=lambda wildcards: f"{CTX.work_root}/{wildcards.condition_id}/{wildcards.sample_id}/sanitized/guides",
        output_fasta=lambda wildcards, output: str(Path(output.status_json).parent / "scaffolds.fasta"),
        workdir=lambda wildcards, output: str(Path(output.status_json).parent / "workdir"),
        params_json=lambda wildcards: CTX.scaffolder_params_quoted(wildcards.condition_id, "medusa"),
        top_k_arg=lambda wildcards: CTX.panel_top_k_arg(wildcards.condition_id),
        timeout_sec=CTX.timeout_sec,
        tools_dir=CTX.tools_dir,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_02_medusa/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/medusa.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--scaffolder medusa "
        "--condition-id {wildcards.condition_id} "
        "--sample-id {wildcards.sample_id} "
        "--target-fasta {input.target:q} "
        "--guides-dir {params.guides_dir:q} "
        "--output-fasta {params.output_fasta:q} "
        "--status-json {output.status_json:q} "
        "--workdir {params.workdir:q} "
        "--timeout-sec {params.timeout_sec} "
        "--threads {threads} "
        "--tools-dir {params.tools_dir:q} "
        "--params-json {params.params_json} "
        "{params.top_k_arg} "
        "--capture-failure > {log} 2>&1"


rule scaffold_multicsar:
    input:
        manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
        target=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/target.fasta",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/scaffold/multicsar/job_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_scaffolder_isolated.py"),
        guides_dir=lambda wildcards: f"{CTX.work_root}/{wildcards.condition_id}/{wildcards.sample_id}/sanitized/guides",
        output_fasta=lambda wildcards, output: str(Path(output.status_json).parent / "scaffolds.fasta"),
        workdir=lambda wildcards, output: str(Path(output.status_json).parent / "workdir"),
        params_json=lambda wildcards: CTX.scaffolder_params_quoted(wildcards.condition_id, "multicsar"),
        top_k_arg=lambda wildcards: CTX.panel_top_k_arg(wildcards.condition_id),
        timeout_sec=CTX.timeout_sec,
        tools_dir=CTX.tools_dir,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_02_multicsar/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/multicsar.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--scaffolder multicsar "
        "--condition-id {wildcards.condition_id} "
        "--sample-id {wildcards.sample_id} "
        "--target-fasta {input.target:q} "
        "--guides-dir {params.guides_dir:q} "
        "--output-fasta {params.output_fasta:q} "
        "--status-json {output.status_json:q} "
        "--workdir {params.workdir:q} "
        "--timeout-sec {params.timeout_sec} "
        "--threads {threads} "
        "--tools-dir {params.tools_dir:q} "
        "--params-json {params.params_json} "
        "{params.top_k_arg} "
        "--capture-failure > {log} 2>&1"


rule scaffold_ragout:
    input:
        manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
        target=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/target.fasta",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/scaffold/ragout/job_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_scaffolder_isolated.py"),
        orchestrator_bin_dir=CTX.orchestrator_bin_dir,
        guides_dir=lambda wildcards: f"{CTX.work_root}/{wildcards.condition_id}/{wildcards.sample_id}/sanitized/guides",
        output_fasta=lambda wildcards, output: str(Path(output.status_json).parent / "scaffolds.fasta"),
        workdir=lambda wildcards, output: str(Path(output.status_json).parent / "workdir"),
        params_json=lambda wildcards: CTX.scaffolder_params_quoted(wildcards.condition_id, "ragout"),
        top_k_arg=lambda wildcards: CTX.panel_top_k_arg(wildcards.condition_id),
        tree_arg=lambda wildcards: CTX.ragout_tree_cli_arg(wildcards.condition_id, wildcards.sample_id),
        timeout_sec=CTX.timeout_sec,
        tools_dir=CTX.tools_dir,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_02_ragout/{{condition_id}}_{{sample_id}}.log",
    conda:
        "../../envs/ragout.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "PATH=\"$PATH:{params.orchestrator_bin_dir}\" "
        "{params.python_bin} {params.script} "
        "--scaffolder ragout "
        "--condition-id {wildcards.condition_id} "
        "--sample-id {wildcards.sample_id} "
        "--target-fasta {input.target:q} "
        "--guides-dir {params.guides_dir:q} "
        "--output-fasta {params.output_fasta:q} "
        "--status-json {output.status_json:q} "
        "--workdir {params.workdir:q} "
        "--timeout-sec {params.timeout_sec} "
        "--threads {threads} "
        "--tools-dir {params.tools_dir:q} "
        "--params-json {params.params_json} "
        "{params.top_k_arg} {params.tree_arg} "
        "--capture-failure > {log} 2>&1"
