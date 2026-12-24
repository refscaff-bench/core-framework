from pathlib import Path


rule generate_sample_plots:
    input:
        unpack(lambda wildcards: CTX.sample_plot_inputs(wildcards.condition_id, wildcards.sample_id)),
    output:
        manifest=f"{CTX.results_root}/plots/{{condition_id}}/{{sample_id}}/plots_manifest.json",
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("reporting/generate_plots.py"),
        outdir=lambda wildcards, output: str(Path(output.manifest).parent),
        bgc_arg=lambda wildcards: CTX.sample_plot_bgc_arg(wildcards.condition_id, wildcards.sample_id),
    log:
        f"{CTX.work_root}/logs/step_06_plots/{{condition_id}}_{{sample_id}}.log",
    run:
        shell(
            "mkdir -p $(dirname {log}) && "
            "{params.python_bin} {params.script} "
            "--condition-id {wildcards.condition_id} "
            "--sample-id {wildcards.sample_id} "
            "--quast-tsv {input.quast_tsv:q} "
            "{params.bgc_arg} "
            "--output-dir {params.outdir:q} > {log} 2>&1"
        )


rule aggregate_benchmark_report:
    input:
        CTX.global_report_inputs(),
    output:
        CTX.global_report_outputs(),
    params:
        python_bin=CTX.python_bin,
        script=CTX.script_path("reporting/generate_global_report.py"),
        config_path=lambda wildcards: str(CTX.config_path),
        results_dir=lambda wildcards, output: str(Path(output[0]).parent.parent),
        status_jsons_args=lambda wildcards: CTX.global_status_jsons_args(),
        step_meta_args=lambda wildcards: CTX.global_step_metadata_args(),
        plot_manifests_args=lambda wildcards: CTX.global_plot_manifests_args(),
    log:
        f"{CTX.work_root}/logs/step_06_global_report.log",
    run:
        quast_manifest, bgc_manifest = CTX.write_global_report_manifests(
            Path(str(log[0])).parent / "step_06_global_report_inputs"
        )
        shell(
            "mkdir -p $(dirname {log}) && "
            "{params.python_bin} {params.script} "
            "--config {params.config_path:q} "
            "--quast-json {quast_manifest:q} "
            "--bgc-json {bgc_manifest:q} "
            "--status-jsons {params.status_jsons_args} "
            "--step-metadata-jsons {params.step_meta_args} "
            "--plot-manifests {params.plot_manifests_args} "
            "--results-dir {params.results_dir:q} > {log} 2>&1"
        )
