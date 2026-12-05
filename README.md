# RefScaff-Bench Core Framework

**Status:** Core structure initialized — awaiting HPC `/scratch` pipeline & environment sync.

Reproducible Snakemake and container orchestration layer for benchmarking reference-based genome assembly scaffolders (**MeDuSa**, **Multi-CSAR**, and **Ragout**) across bacterial isolates and metagenome-assembled genomes (MAGs).

- **Portal:** https://refscaff-bench.github.io
- **Documentation:** https://refscaff-bench.github.io/docs/getting_started/overview.html

## Drop-In Directory Layout
- `workflow/` — Snakemake `Snakefile`, rule modules, and Conda/container definitions
- `scripts/` — Data curation, anti-leakage guide selection, and QUAST / BGC-QUAST parsers
- `config/` — Benchmark configuration templates (`YAML`)
- `results/summary_tables/` — Aggregated benchmark summary tables (`TSV` / `CSV`)
- `data/raw/` — Local staging for sequences (automatically excluded by `.gitignore`)
