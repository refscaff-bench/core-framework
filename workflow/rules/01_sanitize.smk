from pathlib import Path


rule sanitize_sample_inputs:
    input:
        lambda wildcards: CTX.sanitize_inputs(wildcards.sample_id),
    output:
        manifest=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/sanitization_manifest.json",
        target=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/target.fasta",
        metadata=f"{CTX.work_root}/{{condition_id}}/{{sample_id}}/sanitized/step_01_metadata.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("sanitize_sample_inputs.py"),
        target_fasta=lambda wildcards: CTX.sample_target_path(wildcards.sample_id),
        guides_dir=lambda wildcards: CTX.sample_guides_dir(wildcards.sample_id),
        extra_args=lambda wildcards: CTX.sanitize_extra_args(wildcards.condition_id, wildcards.sample_id),
        outdir=lambda wildcards, output: str(Path(output.manifest).parent),
    log:
        f"{CTX.work_root}/logs/step_01_sanitize/{{condition_id}}_{{sample_id}}.log",
    run:
        shell(
            "mkdir -p $(dirname {log}) && "
            "{params.python_bin} {params.script} "
            "--condition-id {wildcards.condition_id} "
            "--sample-id {wildcards.sample_id} "
            "--target-fasta {params.target_fasta:q} "
            "--guides-dir {params.guides_dir:q} "
            "--output-dir {params.outdir:q} "
            "--metadata-out {output.metadata:q} "
            "{params.extra_args} > {log} 2>&1"
        )
