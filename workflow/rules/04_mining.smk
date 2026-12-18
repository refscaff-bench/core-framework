rule stage_precomputed_antismash:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
        baseline_json=lambda wildcards: CTX.precomputed_antismash_path(wildcards.sample_id, wildcards.assembly),
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/mining/antismash/{{assembly}}/passthrough_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_mining_isolated.py"),
    log:
        f"{CTX.work_root}/logs/step_04_mining/antismash_passthrough_{{condition_id}}_{{sample_id}}_{{assembly}}.log",
    run:
        shell(
            "mkdir -p $(dirname {log}) && "
            "{params.python_bin} {params.script} "
            "--mode passthrough "
            "--tool antismash "
            "--assembly {wildcards.assembly:q} "
            "--baseline-json {input.baseline_json:q} "
            "--status-out {output.status_json:q} > {log} 2>&1"
        )


rule run_antismash:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/mining/antismash/{{assembly}}/mined_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_mining_isolated.py"),
        databases_dir=CTX.databases_dir,
        genefinding=CTX.antismash_genefinding,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_04_mining/antismash_{{condition_id}}_{{sample_id}}_{{assembly}}.log",
    conda:
        "../../envs/antismash.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--mode execute "
        "--tool antismash "
        "--assembly {wildcards.assembly:q} "
        "--assemblies-manifest {input.assemblies_manifest:q} "
        "--databases-dir {params.databases_dir:q} "
        "--antismash-genefinding {params.genefinding:q} "
        "--threads {threads} "
        "--status-out {output.status_json:q} > {log} 2>&1"


rule run_gecco:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/mining/gecco/{{assembly}}/mined_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_mining_isolated.py"),
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_04_mining/gecco_{{condition_id}}_{{sample_id}}_{{assembly}}.log",
    conda:
        "../../envs/gecco.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--mode execute "
        "--tool gecco "
        "--assembly {wildcards.assembly:q} "
        "--assemblies-manifest {input.assemblies_manifest:q} "
        "--threads {threads} "
        "--status-out {output.status_json:q} > {log} 2>&1"


rule run_deepbgc:
    input:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
    output:
        status_json=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/mining/deepbgc/{{assembly}}/mined_status.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("run_mining_isolated.py"),
        databases_dir=CTX.databases_dir,
    threads: CTX.threads_per_job
    log:
        f"{CTX.work_root}/logs/step_04_mining/deepbgc_{{condition_id}}_{{sample_id}}_{{assembly}}.log",
    conda:
        "../../envs/deepbgc.yaml"
    shell:
        "mkdir -p $(dirname {log}) && "
        "{params.python_bin} {params.script} "
        "--mode execute "
        "--tool deepbgc "
        "--assembly {wildcards.assembly:q} "
        "--assemblies-manifest {input.assemblies_manifest:q} "
        "--databases-dir {params.databases_dir:q} "
        "--threads {threads} "
        "--status-out {output.status_json:q} > {log} 2>&1"
