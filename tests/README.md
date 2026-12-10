# Tests

`nf-test test --tag core` runs the core tier (every PR); `nf-test test` adds the extended case.
The stub run is `nextflow run . -profile test -stub-run --outdir /tmp/stub`.

| Test | Tier | Inputs | What it checks |
|---|---|---|---|
| test profile (POP1-3) | core | `syn-gwas-sumstats-hm3-v1`: POP1-3 × `bin_PHENO1`, `quant_PHENO1` (legacy PLINK-style column names) | Fixed (`ALL`) and random-effects (`JUST_23`) runs; GWAS-SSF columns, sorting, no `chr` prefix; planted APOE and TCF7L2 signals at p < 5e-8 with the true sign; sample-size table; manifest; snapshot of the four meta files and two summary tables |
| GWAS-SSF inputs | core | `core-sim-sumstats-panel-v1`: EUR, AFR, EAS × `bt1`, `qt1` | The default `input_col_names` reads GWAS-SSF files; the same planted signals by `variant_id` |
| legacy no_annot + missing cohort | extended | `syn-gwas-sumstats-hm3-v1`: POP1-3 × `bin_PHENO1`, `bin_PHENO2` | Port of the workbench `test_config_gwama_no_annot`; an analysis naming a cohort with no files (POP4) lists it in `sumstats_dropped.txt` and runs on POP1 only |

## Test data feasibility (CONVENTIONS.md, Test data rule)

| | |
|---|---|
| Datasets | `SYN_GWAS_SUMSTATS_HM3` (release `syn-gwas-sumstats-hm3-v1`, POP1-3) and `CORE_SIM_SUMSTATS_PANEL` (release `core-sim-sumstats-panel-v1`, EUR/AFR/EAS) in `pmbb-nf-toolkit-test-data`, read by URL |
| Source and licence | Simulated GWAS summary statistics (no real association data, nothing PMBB-derived) on public HapMap 3.3 / 1000 Genomes GRCh38 variant IDs; the test-data repo licence. See each dataset's `PROVENANCE.md` |
| Size | core: 6 files of 1.0-1.4 MB (hm3) + 6 files of 1.2-2.2 MB (core-sim); extended: 6 hm3 files |
| CI runtime | about 40 s per core test locally (Docker, image already built); under 2 min for the core tier plus the image build on a runner |
| Option used | 1/2 (small simulated data from the shared chr1/2/10/19/22 panel); option 3 is not needed |

The workbench `test_data/` held simulated sumstats in the same layout (`{cohort}.{pheno}.sumstats.sim.txt.gz`); `syn-gwas-sumstats-hm3-v1` replaces them with the same names and columns (binary files now also have OR, and `#CHROM` is `chr`-prefixed, which the pipeline strips). Nothing from the old `test_data/` is copied.
