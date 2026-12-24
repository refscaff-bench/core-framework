FROM ubuntu:22.04

LABEL org.opencontainers.image.title="RefScaff-Bench Core Framework" \
      org.opencontainers.image.description="Universal Docker + Conda + Snakemake 9 reproducibility engine for reference-guided genome scaffolding and BGC recovery" \
      org.opencontainers.image.version="1.0.1" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.source="https://github.com/refscaff-bench/core-framework"

ENV DEBIAN_FRONTEND=noninteractive

# Layer 1: Minimal system dependencies, non-root researcher user, and runtime directories
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates \
        curl \
        bzip2 \
        git \
        patch \
        xz-utils \
        graphviz \
        procps \
        tini \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* \
    && groupadd --gid 1000 researcher \
    && useradd --uid 1000 --gid 1000 --create-home --shell /bin/bash researcher \
    && mkdir -p /opt/refscaff-bench /opt/conda /opt/snakemake_conda /workspace /data /config /results /databases

# Layer 2: Micromamba 2.8.1 + strict Conda CLI + orchestrator environment (Snakemake 9.22.0)
ARG MICROMAMBA_VERSION=2.8.1
COPY envs/orchestrator.yaml envs/locks/orchestrator.linux-64.pin.txt /opt/refscaff-bench/envs/
RUN mv /opt/refscaff-bench/envs/orchestrator.linux-64.pin.txt /tmp/orchestrator.linux-64.pin.txt \
    && curl -fsSL "https://micro.mamba.pm/api/micromamba/linux-64/${MICROMAMBA_VERSION}" \
        | tar -xj -C /usr/local bin/micromamba \
    && printf "channels:\n  - conda-forge\n  - bioconda\nchannel_priority: strict\n" > /opt/conda/.condarc \
    && MAMBA_ROOT_PREFIX=/opt/conda micromamba install -y -n base -c conda-forge conda=26.7.0 mamba \
    && MAMBA_ROOT_PREFIX=/opt/conda micromamba create -y -n orchestrator --file /tmp/orchestrator.linux-64.pin.txt \
    && rm -f /tmp/orchestrator.linux-64.pin.txt \
    && MAMBA_ROOT_PREFIX=/opt/conda micromamba clean --all -y \
    && /opt/conda/bin/conda clean --all -y \
    && chmod -R a+rX /opt/conda \
    && rm -rf /tmp/*

ENV MAMBA_ROOT_PREFIX=/opt/conda \
    PATH=/opt/conda/envs/orchestrator/bin:/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    REFSCFF_CONDA_PREFIX=/opt/snakemake_conda \
    REFSCFF_TOOLS_DIR=/opt/refscaff-bench/tools \
    CONDA_PKGS_DIRS=/tmp/conda-pkgs \
    XDG_CACHE_HOME=/tmp/xdg-cache \
    MPLCONFIGDIR=/tmp/matplotlib

# Layer 3: Split per-group pre-baked Snakemake 9 Conda environments (each layer < 2 GB for GHCR)
COPY envs/ /opt/refscaff-bench/envs/
COPY workflow/Snakefile_envs /opt/refscaff-bench/workflow/Snakefile_envs
COPY workflow/rules/00_env_stubs.smk /opt/refscaff-bench/workflow/rules/00_env_stubs.smk

RUN mkdir -p /tmp/conda-pkgs /tmp/xdg-cache /tmp/matplotlib \
    && cd /opt/refscaff-bench \
    && snakemake -s workflow/Snakefile_envs --sdm conda --conda-prefix /opt/snakemake_conda --conda-create-envs-only --cores 1 --config env_group=scaffolders \
    && conda clean --all -y \
    && micromamba clean --all -y \
    && chmod -R a+rX /opt/snakemake_conda \
    && rm -rf /tmp/* /opt/refscaff-bench/.snakemake /opt/refscaff-bench/.snakemake_env_flags /opt/refscaff-bench/logs

RUN mkdir -p /tmp/conda-pkgs /tmp/xdg-cache /tmp/matplotlib \
    && cd /opt/refscaff-bench \
    && snakemake -s workflow/Snakefile_envs --sdm conda --conda-prefix /opt/snakemake_conda --conda-create-envs-only --cores 1 --config env_group=ani_and_eval \
    && conda clean --all -y \
    && micromamba clean --all -y \
    && chmod -R a+rX /opt/snakemake_conda \
    && rm -rf /tmp/* /opt/refscaff-bench/.snakemake /opt/refscaff-bench/.snakemake_env_flags /opt/refscaff-bench/logs

RUN mkdir -p /tmp/conda-pkgs /tmp/xdg-cache /tmp/matplotlib \
    && cd /opt/refscaff-bench \
    && snakemake -s workflow/Snakefile_envs --sdm conda --conda-prefix /opt/snakemake_conda --conda-create-envs-only --cores 1 --config env_group=antismash \
    && conda clean --all -y \
    && micromamba clean --all -y \
    && chmod -R a+rX /opt/snakemake_conda \
    && rm -rf /tmp/* /opt/refscaff-bench/.snakemake /opt/refscaff-bench/.snakemake_env_flags /opt/refscaff-bench/logs

# Lean core image by default; pass --build-arg INCLUDE_OPTIONAL_MINERS=true for -full tag
ARG INCLUDE_OPTIONAL_MINERS=false
ENV REFSCFF_INCLUDE_OPTIONAL_MINERS=${INCLUDE_OPTIONAL_MINERS}
RUN if [ "${INCLUDE_OPTIONAL_MINERS}" = "true" ]; then \
        mkdir -p /tmp/conda-pkgs /tmp/xdg-cache /tmp/matplotlib \
        && cd /opt/refscaff-bench \
        && snakemake -s workflow/Snakefile_envs --sdm conda --conda-prefix /opt/snakemake_conda --conda-create-envs-only --cores 1 --config env_group=optional_miners \
        && conda clean --all -y \
        && micromamba clean --all -y \
        && chmod -R a+rX /opt/snakemake_conda \
        && rm -rf /tmp/* /opt/refscaff-bench/.snakemake /opt/refscaff-bench/.snakemake_env_flags /opt/refscaff-bench/logs; \
    fi

# Layer 4: SHA256-verified vendor tools (Multi-CSAR + BGC-QUAST v1.1.0)
COPY scripts/install_vendor_tools.sh /opt/refscaff-bench/scripts/install_vendor_tools.sh
COPY tools/patches/ /opt/refscaff-bench/tools/patches/
RUN bash /opt/refscaff-bench/scripts/install_vendor_tools.sh --prefix /opt/refscaff-bench/tools \
    && rm -rf /tmp/*

# Layer 5: Application source and permissions compatible with arbitrary `-u $(id -u):$(id -g)`
COPY . /opt/refscaff-bench/
RUN chmod -R a+rX /opt/refscaff-bench \
    && chown -R researcher:researcher /workspace /results

USER researcher
WORKDIR /workspace

ENTRYPOINT ["/usr/bin/tini", "--", "python", "/opt/refscaff-bench/main.py"]
CMD ["--help"]
