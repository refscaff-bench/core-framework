from pathlib import Path


rule standardize_sample:
    input:
        sanitized_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
        status_jsons=lambda wildcards: CTX.enabled_scaffolder_status_paths(wildcards.condition_id, wildcards.sample_id),
    output:
        assemblies_manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/assemblies_manifest.json",
        metadata=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/standardized/step_03_metadata.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("stage_standardized_assemblies.py"),
        outdir=lambda wildcards, output: str(Path(output.assemblies_manifest).parent),
        std_args=lambda wildcards: CTX.standardization_args(wildcards.condition_id),
    log:
        f"{CTX.work_root}/logs/step_03_standardize/{{condition_id}}_{{sample_id}}.log",
    run:
        shell(
            "mkdir -p $(dirname {log}) && "
            "{params.python_bin} {params.script} "
            "--condition-id {wildcards.condition_id} "
            "--sample-id {wildcards.sample_id} "
            "--sanitized-manifest {input.sanitized_manifest:q} "
            "--status-jsons {input.status_jsons:q} "
            "--output-dir {params.outdir:q} "
            "--metadata-out {output.metadata:q} "
            "{params.std_args} > {log} 2>&1"
        )
