# GWAMA meta-analysis

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25072035.svg)](https://doi.org/10.5281/zenodo.25072035)

## Overview

A Nextflow DSL2 pipeline that meta-analyses GWAS summary statistics from several cohorts (ancestry groups, sex strata, biobanks) with [GWAMA](https://genomics.ut.ee/en/tools/gwama). You name one or more analyses, each a list of cohorts, and the phenotypes to combine. For every analysis and phenotype the pipeline runs a fixed-effects meta-analysis (or random-effects, for the analyses you list) with genomic control on each input, and writes the result as GWAS-SSF summary statistics with heterogeneity statistics, Manhattan and QQ plots, and tables of suggestive hits and sample sizes. It reads the per-cohort output of the SAIGE family or PLINK 2.0 GWAS pipelines directly. Toolkit category: meta-analysis.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml` for a meta-analysis of SAIGE family GWAS output (GWAS-SSF columns):

```yaml
analyses:
  ALL: [AFR, EUR, EAS]
  AFR_EUR: [AFR, EUR]
random_effect_analyses: [ALL]
bin_pheno_list: [T2D]
quant_pheno_list: [LDL]
sumstats_pattern: /path/to/saige_gwas/{cohort}/Sumstats/{cohort}.{pheno}.gwas.saige.gz
outdir: results
```

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/gwama-meta-analysis:<version>`; the version matches the pipeline release tag. It contains GWAMA 2.2.2, Python with pandas, and [NEAT-Plots](https://github.com/PMBB-Informatics-and-Genomics/NEAT-Plots).

## Inputs

One summary statistics file per cohort and phenotype, found through `--sumstats_pattern`: a path or URL in which `{cohort}` and `{pheno}` are replaced by each cohort named in `--analyses` and each phenotype in `--bin_pheno_list` and `--quant_pheno_list`. Relative paths are resolved from the launch directory. A cohort and phenotype pair whose file doesn't exist is skipped, logged as a warning and listed in `Summary/sumstats_dropped.txt`; the analyses that include it run on the cohorts that remain.

Files are tab-separated (gzip allowed), one row per variant. The default `--input_col_names` reads the [summary statistics standard v0](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/sumstats.md) (GWAS-SSF) column names: `variant_id`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency`, `n`, `chromosome`, `base_pair_location`, and optionally `odds_ratio`, `ci_lower`, `ci_upper`, `n_cases`, `n_controls`. Names are matched exactly and then ignoring case. For other layouts, pass a map from the GWAMA column to your column, for example PLINK-style names:

```yaml
input_col_names:
  MARKERNAME: ID
  EA: A1
  NEA: A2
  BETA: BETA
  SE: SE
  EAF: A1_FREQ
  N: OBS_CT
  CHR: '#CHROM'
  POS: POS
```

What each trait type needs:

- **Binary** (`--bin_pheno_list`): `OR` with `OR_95L` and `OR_95U`, or `OR` and `SE` (of log OR), or `BETA` (log OR) and `SE`. GWAMA meta-analyses odds ratios.
- **Quantitative** (`--quant_pheno_list`): `BETA` and `SE`.
- **Always**: `MARKERNAME`, `EA`, `NEA`, `CHR`, `POS`. `MARKERNAME` must name the same variant in every cohort (an rsID, or `chr:pos:ref:alt` on the same build). `N` (or `N_CASE` + `N_CTRL`) gives the meta-analysis sample size, and `EAF` enables the `--min_meta_input_EAF` filter.

## Parameters

<!-- params:start -->
### Meta-analysis scheme

Which cohorts are combined, for which phenotypes, and how.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--analyses` | object |  | yes | Meta-analyses to run: each key is an analysis name, each value the list of cohorts it combines, e.g. {ALL: [AFR, EUR, EAS], AFR_EUR: [AFR, EUR]}. A cohort may be in several analyses. |
| `--random_effect_analyses` | array | `[]` |  | Analyses (keys of analyses) run with GWAMA's random-effects correction (--random). The others are fixed-effects. |
| `--bin_pheno_list` | array | `[]` |  | Binary phenotypes. GWAMA meta-analyses odds ratios; inputs need OR with a 95% CI, OR and SE, or BETA (log OR) and SE. |
| `--quant_pheno_list` | array | `[]` |  | Quantitative phenotypes. Inputs need BETA and SE. |

### Inputs

Where each cohort's summary statistics are and how their columns are named.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--sumstats_pattern` | string |  | yes | Path or URL of one cohort's summary statistics, with {cohort} and {pheno} placeholders, e.g. 'gwas/{cohort}/Sumstats/{cohort}.{pheno}.gwas.saige.gz'. Relative paths are resolved from the launch directory. Files must be tab-separated (gzip allowed). Cohort/phenotype pairs whose file is missing are skipped and listed in Summary/sumstats_dropped.txt. |
| `--input_col_names` | object | `{"MARKERNAME": "variant_id", "EA": "effect_allele", "NEA": "other_allele", "BETA": "beta", "SE": "standard_error", "OR": "odds_ratio", "OR_95L": "ci_lower", "OR_95U": "ci_upper", "EAF": "effect_allele_frequency", "N": "n", "N_CASE": "n_cases", "N_CTRL": "n_controls", "CHR": "chromosome", "POS": "base_pair_location"}` |  | Maps GWAMA input columns (keys: MARKERNAME, EA, NEA, BETA, SE, OR, OR_95L, OR_95U, EAF, N, N_CASE, N_CTRL, CHR, POS) to the column names in the input files. The default reads GWAS-SSF (sumstats standard v0) names. Names are matched exactly, then ignoring case; unmapped or absent columns are skipped. MARKERNAME, EA, NEA, CHR and POS are required. MARKERNAME must identify the same variant across cohorts. |
| `--min_meta_input_EAF` | number | `0.05` |  | Drop input variants whose effect allele frequency is below this or above 1 minus this (applied per cohort, when EAF is mapped). |

### Output

Where results go and how they are summarised.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--outdir` | string | `results` |  | Output directory. |
| `--p_cutoff_summarize` | number | `1e-05` |  | P-value threshold for the suggestive-hits tables (Meta/Suggestive/ and Summary/gwama_meta_all_suggestive.csv). |
| `--skip_postprocessing_errors` | boolean | `false` |  | Keep going when a Manhattan/QQ plot task fails, instead of stopping the run. |
<!-- params:end -->

## Outputs

Everything is written under `--outdir`. The full list with columns is in [`docs/outputs.json`](docs/outputs.json).

| Path | Format | Contents |
|---|---|---|
| `Meta/Sumstats/<analysis>.<pheno>.meta.gz` | GWAS-SSF (gzipped TSV) | Meta-analysis summary statistics: the standard columns (`chromosome` without `chr`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency`, `p_value`, `variant_id`, `n`), then `odds_ratio` (binary only), `ci_lower`, `ci_upper`, `z`, `q_statistic`, `q_p_value`, `i2`, `n_studies` and `effects` (direction per cohort, `?` = absent). For binary traits `beta` is log(OR). Sorted by chromosome and position. |
| `Meta/Suggestive/<analysis>.<pheno>.meta_filtered.txt` | TSV | Rows with `p_value` <= `--p_cutoff_summarize`, with `analysis` and `phenotype` columns in front. |
| `Meta/<analysis>/<pheno>.{sumstats.in,meta.gc.out,meta.log.out}` | text | GWAMA's input list, per-cohort genomic-control lambdas and log. |
| `Plots/<analysis>.<pheno>.{manhattan.png,qq.png,qq.csv}` | PNG, CSV | Manhattan and QQ plots, and the QQ plot points. |
| `Summary/gwama_meta_all_suggestive.csv` | CSV | All suggestive rows of every analysis and phenotype. |
| `Summary/gwama_meta_analysis_sizes.csv` | CSV | Per analysis and phenotype: `n_cohorts`, `cohorts` (those with a file), `n_samples` (largest `n` of any variant). |
| `Summary/sumstats_dropped.txt` | TSV | Expected inputs that were not found (`cohort`, `phenotype`, `path`). |

Every run also writes `manifest.json` to the output directory. It records the pipeline name and version, the I/O standard version, the start time, the parameters used and a list of the output files. Its format is defined by [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json).

## Profiles and platforms

| Profile | What it sets |
|---|---|
| `docker` | Runs every task in the image with Docker, as your user. |
| `singularity` | Runs every task in the image with Singularity/Apptainer. |
| `slurm`, `lsf` | Generic executors with no queue or account; add yours with `-c my.config`. |
| `test` | The core test data (small, from `pmbb-nf-toolkit-test-data` release assets) and resource caps for a 2-CPU, 7 GB machine. |

Tested on: local Docker (`platforms_tested` in [`toolkit.yml`](toolkit.yml)).

Resources come from the nf-core style labels in [`conf/base.config`](conf/base.config). GWAMA and the plots hold every variant in memory: `RUN_GWAMA` asks for 32 GB and `PLOT_META_RESULTS` for 24 GB, sized for biobank-scale imputed GWAS. Lower them with `-c` for smaller inputs.

## Testing

```bash
nextflow run . -profile test,docker --outdir results          # core test data, real run
nextflow run . -profile test -stub-run --outdir /tmp/stub     # stub run, no container needed
nf-test test --tag core                                        # core tier (every PR)
nf-test test                                                   # core + extended
```

The tests read simulated summary statistics with known true effects from [pmbb-nf-toolkit-test-data](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data) release assets by URL, and check that the planted signals come out of the meta-analysis. See [`tests/README.md`](tests/README.md) for what each test asserts.

## Upgrading

From the legacy `pmbb-nf-toolkit-gwama-meta-analysis` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-gwama-meta-analysis-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis` once before `nextflow run ... -r v1.0.0`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis` (or under `$NXF_HOME/assets/` if you set it).
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-gwama-meta-analysis-legacy`.

From the workbench `GWAMA_META` pipeline:

- Inputs are found through `--sumstats_pattern` instead of `<launch dir>/<cohort>/Sumstats/<cohort>.<pheno><sumstats_suffix>`. The old layout is `--sumstats_pattern '{cohort}/Sumstats/{cohort}.{pheno}<suffix>'`.
- The default `--input_col_names` reads GWAS-SSF names. Old configs that pass their own map keep working.
- Output meta sumstats use GWAS-SSF column names (`chromosome`, `base_pair_location`, `effect_allele`, `p_value`, …) instead of GWAMA's (`CHR`, `POS`, `reference_allele`, `p-value`, …). `logOR` and `logOR_standard_error` are now `beta` and `standard_error`. `i2` is kept.
- Summary tables use lower-case column names; the sizes table gains `n_cohorts` and `cohorts`. `sumstats_dropped.txt` moved to `Summary/` and is a TSV with a header.
- Removed: `annotate` and the `biofilter_*` params (no gene annotation for now), `my_python`, `gwama_path`, `sumstats_suffix`, and `Summary/gwama_meta_params.json` (the parameters are in `manifest.json`).

If this pipeline was moved to a new repository or reset (a "swap") and you previously pulled it with Nextflow, the cached copy may be stale. Clear it before running again:

```bash
nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis
```

## Citation

Cite the repository and the release tag you used (see [`CITATION.cff`](CITATION.cff)); a Zenodo DOI is added from v1.0.0. Please also cite GWAMA: Mägi R, Morris AP. GWAMA: software for genome-wide association meta-analysis. *BMC Bioinformatics* 2010;11:288.

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-gwama-meta-analysis/releases).
