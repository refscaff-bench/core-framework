# Stub rules inside workflow/rules/ so Snakemake 9 Conda environment hashes
# generated during image pre-bake match runtime rules/01..06*.smk 1:1.


rule _env_stub_medusa:
    output:
        temp(".snakemake_env_flags/medusa.done"),
    log:
        "logs/env_stubs/medusa.log",
    conda:
        "../../envs/medusa.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_multicsar:
    output:
        temp(".snakemake_env_flags/multicsar.done"),
    log:
        "logs/env_stubs/multicsar.log",
    conda:
        "../../envs/multicsar.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_ragout:
    output:
        temp(".snakemake_env_flags/ragout.done"),
    log:
        "logs/env_stubs/ragout.log",
    conda:
        "../../envs/ragout.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_quast:
    output:
        temp(".snakemake_env_flags/quast.done"),
    log:
        "logs/env_stubs/quast.log",
    conda:
        "../../envs/quast.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_bgc_quast:
    output:
        temp(".snakemake_env_flags/bgc_quast.done"),
    log:
        "logs/env_stubs/bgc_quast.log",
    conda:
        "../../envs/bgc_quast.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_antismash:
    output:
        temp(".snakemake_env_flags/antismash.done"),
    log:
        "logs/env_stubs/antismash.log",
    conda:
        "../../envs/antismash.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_pyani_plus:
    output:
        temp(".snakemake_env_flags/pyani_plus.done"),
    log:
        "logs/env_stubs/pyani_plus.log",
    conda:
        "../../envs/pyani_plus.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_gecco:
    output:
        temp(".snakemake_env_flags/gecco.done"),
    log:
        "logs/env_stubs/gecco.log",
    conda:
        "../../envs/gecco.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"


rule _env_stub_deepbgc:
    output:
        temp(".snakemake_env_flags/deepbgc.done"),
    log:
        "logs/env_stubs/deepbgc.log",
    conda:
        "../../envs/deepbgc.yaml"
    shell:
        "mkdir -p $(dirname {output}) $(dirname {log}) && printf 'ok\\n' > {output} 2> {log}"
