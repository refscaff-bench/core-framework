# RefScaff-Bench Core Framework


Reproducible Snakemake 9, Conda, and Docker pipeline for benchmarking reference-guided genome assembly scaffolders (**MeDuSa**, **Multi-CSAR**, and **Ragout**) across bacterial isolates and metagenome-assembled genomes (MAGs).

- **Portal:** https://refscaff-bench.github.io
- **Documentation:** https://refscaff-bench.github.io/docs/getting_started/overview.html
- **Release Tagging & Image Registry:** `ghcr.io/refscaff-bench/core-framework`

---

## Overview and Scientific Scope

`core-framework` provides a single, config-driven pipeline shared across RefScaff-Bench Experiments 01-04 and custom studies. Experiment repositories differ strictly through declarative `config.yaml` and `samples.tsv` inputs rather than forked workflow rules.

1. **Restricted scaffolder set:** Evaluates **MeDuSa** (`1.6`), **Multi-CSAR** (`8fd582c`), and **Ragout** (`2.3`) exclusively. Every `(condition_id, sample_id, scaffolder)` job executes inside an isolated working directory so intermediate MUMmer, Sibelia, or recipe artefacts never collide across parallel jobs.
2. **Graceful failure capture:** Individual MAG scaffolding timeouts or non-zero exits are recorded with exit code, wall-clock duration, output SHA256, and stderr tails in `results/summary_tables/failure_audit.tsv` without halting independent cohort jobs.
3. **Anti-leakage guide selection and pre-registered thresholds:** Reference guide panels must exclude non-self matches above `99.0%` ANI (`ani.anti_leakage_max_ani: 99.0`). All filtering cutoffs, ANI bands, and parameter grids are declared up front in `config.yaml`.
4. **Decoupled assembly evaluation:** **QUAST v5.3.0** runs immediately after scaffold standardization (`03_standardize.smk`), independent of secondary metabolite mining. It evaluates `Reference` alongside `GSA` (if provided), `Target`, and all valid scaffolded assemblies in a single invocation so `auNGA(Ref)` comes from the same run.
5. **Config-gated BGC mining:** Rules in `04_mining.smk` run only when `mining.enabled: true`. Mining defaults strictly to **antiSMASH v8.0.4** paired with **BGC-QUAST v1.1.0**, and supports precomputed antiSMASH JSON passthrough for baseline assemblies (`Reference`, `GSA`, `Target`).
6. **Canonical metrics:**
   - `auNGA_norm = auNGA(Assembly) / auNGA(Ref)` (or `NaN` when `auNGA(Ref) <= 0`)
   - `LostF1 = GSA_full_single - MH_full_single` (`F_single(GSA) - F_single(Target)`)
   - `CCF = (F_single_scaffolded - F_single_Target) / (F_single_GSA - F_single_Target)` (defined only when `F_single_GSA - F_single_Target > 0`; otherwise `NaN`)
7. **SHA256 provenance:** Every pipeline step records 64-character hexadecimal SHA256 digests of inputs, outputs, `config.yaml`, and `samples.tsv`, together with tool versions, parameters, UTC timestamps, and execution host metadata via `StepMetadataBuilder` into `results/provenance/run_provenance.json`.

---

## Quickstart with Docker

The container image sets `ENTRYPOINT ["/usr/bin/tini", "--", "python", "/opt/refscaff-bench/main.py"]` and pre-bakes the orchestrator environment, vendor tools (`Multi-CSAR`, `BGC-QUAST v1.1.0`), and the 7 core Snakemake Conda environments under `/opt/snakemake_conda`.

Pull the versioned image (published from git tag `v1.0.0`; `latest` tracks `main`):

```sh
docker pull ghcr.io/refscaff-bench/core-framework:1.0.0
```

Prepare four host directories in your working directory:

```text
.
├── config/      # config.yaml and samples.tsv
├── data/        # FASTAs, guide panels, optional precomputed antiSMASH JSONs / Newick trees
├── results/     # Output tables, provenance JSON, plots, and HTML report
└── databases/   # External antiSMASH (and optional DeepBGC) databases (only if mining.enabled: true)
```

Run commands as your current user (`-u $(id -u):$(id -g)`) with explicit volume mounts:

### 1. Download BGC Databases (Optional)

Skip this step when `mining.enabled: false` (Experiments 01-03) or when supplying precomputed antiSMASH JSONs for all mined assemblies. By default, only the `antismash` database is downloaded; `/databases` must be writable during this step:

```sh
docker run --rm -u $(id -u):$(id -g) \
  -v "$PWD/databases:/databases" \
  ghcr.io/refscaff-bench/core-framework:1.0.0 \
  download-dbs --db-dir /databases
```

### 2. Validate Configuration and DAG

Checks `config/config.yaml` against `config/schema.json`, verifies `samples.tsv` columns and referenced paths under `/data`, and runs a Snakemake DAG dry-run:

```sh
docker run --rm -u $(id -u):$(id -g) \
  -v "$PWD/config:/config:ro" \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/results:/results" \
  -v "$PWD/databases:/databases:ro" \
  ghcr.io/refscaff-bench/core-framework:1.0.0 \
  validate --config /config/config.yaml
```

### 3. Execute the Benchmark

Mounts `/config`, `/data`, and `/databases` read-only and writes frozen provenance, workdirs, summary tables, and offline HTML/PNG reports into `/results` (pass `--dry-run` to preview jobs or `--keep-going` to continue independent jobs if one fails):

```sh
docker run --rm -u $(id -u):$(id -g) \
  -v "$PWD/config:/config:ro" \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/results:/results" \
  -v "$PWD/databases:/databases:ro" \
  ghcr.io/refscaff-bench/core-framework:1.0.0 \
  run --config /config/config.yaml --cores 8
```

### 4. Inspect Run Status

Summarizes step provenance and `failure_audit.tsv` counts from an existing results directory:

```sh
docker run --rm -u $(id -u):$(id -g) \
  -v "$PWD/results:/results:ro" \
  ghcr.io/refscaff-bench/core-framework:1.0.0 \
  status --results /results
```

---

## Configuration Reference

### `samples.tsv` Manifest

Tab-separated manifest (template at `config/templates/samples.template.tsv`). Relative file and directory paths resolve against `paths.data_root` (`/data` in Docker).

| Column | Required | Description |
|---|---|---|
| `sample_id` | Yes | Unique sample or MAG identifier (e.g., `example_cami2_mag`). |
| `group` | Yes | Cohort, genus, or ecosystem stratum (e.g., `marine`, `gut`). |
| `target_fasta` | Yes | Draft isolate or MEGAHIT MAG contig FASTA to scaffold. |
| `guides_dir` | Yes | Directory containing non-self reference guide FASTAs (`.fna`, `.fasta`, `.fa`). |
| `reference_fasta` | Optional | Ground-truth reference FASTA (required for `auNGA_norm` and `BGC-QUAST` reference comparison). |
| `gsa_fasta` | Optional | Gold-Standard Assembly FASTA (required for `LostF1` and `CCF`). |
| `ref_antismash_json` | Optional | Precomputed `antiSMASH v8.0.4` JSON for `reference_fasta`. |
| `gsa_antismash_json` | Optional | Precomputed `antiSMASH v8.0.4` JSON for `gsa_fasta`. |
| `target_antismash_json` | Optional | Precomputed `antiSMASH v8.0.4` JSON for `target_fasta`. |
| `tree_newick` | Optional | Newick phylogeny file used when `ragout_params.tree_mode: "provided"`. |

### `config.yaml` Structure

Configurations are validated against `config/schema.json` (required top-level sections: `experiment`, `paths`, `scaffolders`, `conditions`; optional sections: `sanitization`, `ani`, `mining`, `execution`). Relative values in `paths` resolve against the directory containing `config.yaml`.

```yaml
experiment:
  id: exp-04
  title: CAMI2 MAG Scaffolding, GSA Ceiling, and BGC Recovery

paths:
  samples_tsv: /config/samples.tsv
  data_root: /data
  results_dir: /results
  work_dir: /results/work
  databases_dir: /databases

sanitization:
  allowed_alphabet: ATCGN
  replace_char: N
  enforce_unique_headers_for_ragout: true

scaffolders:
  enabled: [medusa, multicsar, ragout]

conditions:
  - condition_id: CAMI2_PANEL_15
    panel_top_k: 15
    ani_band: [90.0, 99.0]
    medusa_params: {distance_estimation: false, weighting_w2: false, random_rounds: 5}
    multicsar_params: {aligner: nuc, weighting: false}
    ragout_params:
      tree_mode: auto_ani_nj            # auto_synteny | auto_ani_nj | provided
      synteny_blocks_schedule: [[5000, 500, 100]]
      refine: false
      solid_scaffolds: false
      repeats: false
      include_unplaced: false
    standardization: {gap_padding_mode: native, fixed_gap_bp: 100}

ani:
  enabled: true
  method: skani
  anti_leakage_max_ani: 99.0

mining:
  enabled: true
  tools: [antismash]
  use_precomputed_baseline: true
  antismash_genefinding: prodigal
  bgc_quast: {merge_distance: 0, min_bgc_length: 0, edge_distance: 100, bgc_level: region}

execution:
  threads_per_job: 4
  scaffolder_timeout_sec: 14400
  keep_workdirs: false
```

### Experiment Templates

Ready-to-adapt YAML templates reside in `config/templates/`:

| Template | Experiment Scope | Mining / Databases |
|---|---|---|
| `config/templates/exp01_reference_count.yaml` | Reference panel scaling (`REF_05` to `REF_20`, native gaps). | `mining.enabled: false` (no `/databases` mount needed) |
| `config/templates/exp02_phylogenetic_distance.yaml` | Evolutionary ANI calibration (`ANI_95_97`, `ANI_97_99`) with `pyani_plus` / `skani` and `auto_ani_nj` trees. | `mining.enabled: false` |
| `config/templates/exp03_tool_parameters.yaml` | Scaffolder hyperparameter sweeps and `fixed` (`100` bp) vs. `native` N-gap padding sensitivity. | `mining.enabled: false` |
| `config/templates/exp04_mag_bgc_recovery.yaml` | CAMI2 MAG scaffolding, GSA ceiling, and antiSMASH BGC recovery (`LostF1`, `CCF`). | `mining.enabled: true` (`antismash` only) |

### Precomputed antiSMASH JSON Passthrough

When `mining.use_precomputed_baseline: true` (the default) and `samples.tsv` provides non-empty `ref_antismash_json`, `gsa_antismash_json`, or `target_antismash_json` paths, `04_mining.smk` stages and SHA256-verifies those baseline JSON files directly instead of re-running `antiSMASH v8.0.4` on `Reference`, `GSA`, or `Target`. Only scaffolded assemblies require fresh antiSMASH execution.

### Optional Miners (`GECCO` and `DeepBGC`, `-full` Image Tag)

By default, both the Docker build (`INCLUDE_OPTIONAL_MINERS=false`) and `mining.tools` (`["antismash"]`) keep the container lean by excluding `gecco` and `deepbgc`. To include `gecco=0.10.3` and `deepbgc=0.1.31`:

- **Docker:** Pull or build the `-full` image variant (`workflow_dispatch` with `include_optional_miners=true`, or `docker build --build-arg INCLUDE_OPTIONAL_MINERS=true ...`).
- **Databases:** DeepBGC requires downloading its model database explicitly via `download-dbs --tools antismash,deepbgc --db-dir /databases`.
- **Configuration:** Add `"gecco"` and/or `"deepbgc"` to `mining.tools` in `config.yaml`.

---

## Native Conda Execution Fallback (Without Docker)

Researchers running on Linux HPC clusters or workstations without Docker can reproduce the exact software stack using Micromamba or Conda (`channel_priority: strict` over `conda-forge` and `bioconda`).

1. **Create the orchestrator environment** from the platform-resolved lockfile `envs/locks/orchestrator.linux-64.pin.txt` (install `conda` alongside it if invoking Snakemake `--sdm conda` inside the same environment):

```sh
micromamba create -n refscaff-orchestrator --file envs/locks/orchestrator.linux-64.pin.txt
micromamba install -n refscaff-orchestrator -c conda-forge conda=26.7.0
micromamba activate refscaff-orchestrator
```

2. **Install SHA256-verified vendor tools** (`Multi-CSAR` with `tools/patches/multicsar_portable.patch` and `BGC-QUAST v1.1.0`):

```sh
bash scripts/install_vendor_tools.sh --prefix "$PWD/tools"
export REFSCFF_TOOLS_DIR="$PWD/tools"
```

3. **Adapt paths and validate / run:** Copy a template from `config/templates/`, update `paths` (`samples_tsv`, `data_root`, `results_dir`, `work_dir`, `databases_dir`) to local directories, and execute via `main.py` or Snakemake directly:

```sh
python main.py validate --config path/to/config.yaml --conda-prefix "$PWD/.snakemake_conda"
python main.py run --config path/to/config.yaml --conda-prefix "$PWD/.snakemake_conda" --cores 8
```

Equivalent direct Snakemake invocation (with optional pre-build of tool environments):

```sh
snakemake -s workflow/Snakefile_envs --sdm conda --conda-prefix "$PWD/.snakemake_conda" --conda-create-envs-only --cores 1
snakemake -s workflow/Snakefile --configfile path/to/config.yaml --sdm conda --conda-prefix "$PWD/.snakemake_conda" --cores 8
```

> **Note on `envs/*.yaml` vs. `envs/locks/*.linux-64.pin.txt`:** Snakemake `--sdm conda` resolves per-rule environments from the exact-pinned `envs/*.yaml` specifications so environment hashes match the pre-baked container layers (`workflow/rules/00_env_stubs.smk`). The `@EXPLICIT` files under `envs/locks/` capture full `linux-64` transitive dependency graphs for offline auditing or bit-identical manual environment creation (`conda create -p <prefix> --file envs/locks/<tool>.linux-64.pin.txt`).

---

## Exact Pinned Tool Versions

All Conda environments enforce `channel_priority: strict` over `conda-forge` and `bioconda`.

| Component | Environment / Source | Exact Pinned Versions |
|---|---|---|
| Container base & Conda CLI | `Dockerfile` | `ubuntu:22.04`, `micromamba` `2.8.1`, `conda` `26.7.0` |
| Orchestrator & CLI | `envs/orchestrator.yaml` | `python=3.11.15`, `snakemake=9.22.0`, `skani=0.3.2`, `ncbi-datasets-cli=18.32.0`, `biopython=1.87`, `pandas=2.2.3`, `numpy=1.26.4`, `scipy=1.17.1`, `matplotlib-base=3.10.9`, `seaborn=0.13.2`, `plotly=6.2.0`, `click=8.4.2`, `rich=15.0.0`, `pyyaml=6.0.3`, `jsonschema=4.23.0`, `pytest=8.4.0` |
| MeDuSa | `envs/medusa.yaml` | `medusa=1.6`, `python=2.7.15`, `openjdk=11.0.8`, `mummer=3.23`, `networkx=2.2`, `biopython=1.70`, `numpy=1.12.1`, `perl=5.32.1` |
| Multi-CSAR | `envs/multicsar.yaml` + `scripts/install_vendor_tools.sh` | `ablab-nthu/Multi-CSAR` commit `8fd582c040c473effa7c0a14f1aa15cd01f42496` (`multicsar_portable.patch`), `php=8.5.8`, `mummer=3.23`, `perl=5.32.1` |
| Ragout | `envs/ragout.yaml` | `ragout=2.3`, `sibelia=3.0.7`, `python=3.8.20`, `networkx=2.2` |
| ANI calculation | `envs/pyani_plus.yaml` | `pyani-plus==1.0.1`, `fastani=1.34`, `skani=0.3.2`, `mummer=3.23`, `blast=2.17.0`, `python=3.12.13`, `click==8.4.2`, `perl=5.32.1` |
| Contiguity evaluation | `envs/quast.yaml` | `quast=5.3.0`, `minimap2=2.31`, `blast=2.16.0`, `glimmerhmm=3.0.4`, `openjdk=25.0.2`, `python=3.12.13`, `matplotlib-base=3.11.0`, `perl=5.32.1` |
| antiSMASH | `envs/antismash.yaml` | `antismash=8.0.4`, `prodigal=2.6.3`, `hmmer=3.4`, `diamond=2.2.4`, `blast=2.17.0`, `python=3.12.13`, `biopython=1.81`, `numpy=2.2.5`, `scipy=1.15.2`, `scikit-learn=1.6.1`, `matplotlib-base=3.10.1`, `perl=5.32.1` |
| BGC-QUAST | `envs/bgc_quast.yaml` + `scripts/install_vendor_tools.sh` | `gurevichlab/bgc-quast` `1.1.0`, `python=3.12.13`, `pandas=3.0.5`, `biopython=1.87`, `numpy=2.5.1`, `scipy=1.18.0`, `matplotlib-base=3.10.5`, `seaborn=0.13.2`, `pyyaml=6.0.3` |
| GECCO *(optional, `-full`)* | `envs/gecco.yaml` | `gecco==0.10.3`, `pyhmmer==0.12.0`, `pyrodigal==3.7.1`, `hmmer=3.3.2`, `prodigal=2.6.3`, `python=3.10.20` |
| DeepBGC *(optional, `-full`)* | `envs/deepbgc.yaml` | `deepbgc=0.1.31`, `hmmer=3.4`, `prodigal=2.6.3`, `python=3.7.12`, `biopython=1.79`, `numpy=1.16.1`, `pandas=0.24.1`, `scipy=1.2.0`, `scikit-learn=0.21.3`, `matplotlib-base=2.2.3`, `pyyaml=6.0` |

---

## Repository Layout and Testing

- `main.py`: Click + Rich CLI (`validate`, `run`, `download-dbs`, `status`)
- `workflow/`: `Snakefile`, `Snakefile_envs`, `common.py` (`StepMetadataBuilder`), `config_validator.py`, `dag_helpers.py`, and `rules/00_databases.smk`-`06_report.smk`
- `scripts/`: Input sanitization, isolated scaffolder/miner/evaluator runners, `metrics/compute_benchmark_metrics.py`, `reporting/`, and `install_vendor_tools.sh`
- `config/`: `schema.json` and Experiment 01-04 configuration templates (`config/templates/`)
- `envs/`: Exact-pinned Conda YAML files and `envs/locks/*.linux-64.pin.txt` explicit lockfiles
- `tools/patches/`: `multicsar_portable.patch` applied at vendor install time
- `tests/`: Unit, CLI, provenance, metric, and Snakemake dry-run test suite (`pytest tests -v`)

Run the full test suite in the orchestrator environment:

```sh
pytest tests -v
```

---

## Citation and License

If you use `core-framework` in your research, please cite the software metadata in [`CITATION.cff`](CITATION.cff). Released under the [MIT License](LICENSE).
