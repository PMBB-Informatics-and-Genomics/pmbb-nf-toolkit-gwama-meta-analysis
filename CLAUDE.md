# pmbb-nf-toolkit-gwama-meta-analysis

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- Image works under Singularity: tools on the image's ENV PATH (no entrypoint/activation), `procps` installed, and `docker/smoke.sh` checks every tool and package (CONVENTIONS.md, Image rule).
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- One workflow in `main.nf`: find inputs → `MUNGE_SUMSTATS` (per cohort × phenotype) → `RUN_GWAMA` → `FORMAT_META_SUMSTATS` (per analysis × phenotype) → `FILTER_META_SUMSTATS`, `PLOT_META_RESULTS` → `MAKE_SUMMARY_TABLES`. `checkParams()` in `main.nf` enforces what the schema can't (non-empty `analyses`, `{cohort}`/`{pheno}` in `sumstats_pattern`, required `input_col_names` keys).
- Inputs are found through `--sumstats_pattern` (path or URL with `{cohort}` and `{pheno}`), opened with Nextflow `file()` so https URLs stage. Missing files are skipped and listed in `Summary/sumstats_dropped.txt`; an analysis then runs on the cohorts that exist (`groupTuple(remainder: true)`).
- `input_col_names` maps GWAMA input columns to input column names; the default reads GWAS-SSF (sumstats standard v0). The munge script falls back to a case-insensitive match (SAIGE family writes `N`, GWAS-SSF says `n`).
- Output meta sumstats are GWAS-SSF (`Meta/Sumstats/<analysis>.<pheno>.meta.gz`; manifest format `gwas-ssf`). For binary traits `beta` = log(OR) and `standard_error` = (log OR − log OR_95L) / 1.96, as in the workbench. The gzip is written with mtime 0, and the binary `beta`/`standard_error` (numpy `log`, whose last bit differs between CPUs) are written with 8 significant digits, so the bytes are the same on every machine and the core test snapshots them. Regenerate the snapshot (`nf-test test --tag core --update-snapshot`) when the output format changes on purpose.
- `manifest.json` formats must be in the I/O standard v0 manifest schema enum (`gwas-ssf`, `tsv`, `csv`, `png`, `html`, `other`, …); there is no `txt` or `json`.
- Biofilter annotation (`annotate`, `biofilter_*`) was removed in the port; plots and the suggestive table have no gene names. `my_python`, `gwama_path` and `sumstats_suffix` are gone: tools come from the image `PATH`, and `sumstats_pattern` replaces the `<launchDir>/<cohort>/Sumstats/<cohort>.<pheno><suffix>` layout.
- The image installs GWAMA 2.2.2 from bioconda and NEAT-Plots (`neat_plots` package, pinned commit) from its GitHub archive. Plots import `neat_plots.manhattan_plot` directly, so no `manhattan-plot/` shim or `PYTHONPATH` is needed.
