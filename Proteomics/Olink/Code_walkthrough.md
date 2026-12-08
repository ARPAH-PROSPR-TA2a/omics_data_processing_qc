# Code Walkthrough

Technical details for the config-driven Olink QC pipeline (`Code/pipeline/`).

## Overview

The pipeline operates on **long-format raw Olink NPX data** (CSV or Parquet, e.g. CARDIA-style long CSV or ANTHEM-style extended NPX Parquet) and is driven by an R config (`config.R` or a study-specific config such as `config_anthem_clocks.R`). ANTHEM files used during development are local test fixtures only; original `Data/` files are never modified and no ANTHEM-derived values are embedded in shared code.

One config `trial_token` drives both output roots, the core CDP folder, and every canonical detail filename:

```
Output/private_<trial_token>/                       # private/quarantined; DO NOT SHARE
Output/qc_share_<trial_token>/
  fast_qc_<trial_token>/                            # CORE CDP upload folder
  sample_qc/, pca_info/, protein_metadata/,
  imputation_info/, clock_info/                     # detail-only diagnostics
```

High-level flow (`Main.R`):

1. **Load config** and call `resolve_output_paths()` / `reset_output_tree()` (`output_paths.R`). Both trial roots are regenerated; raw inputs are untouched.
2. **Ingest & normalize** long-format input (`olink_io_utils.R`): read CSV/Parquet, validate/map configured columns (including required `sample_col` and selected `value_col` such as `NPX` or `PCNormalizedNPX`), and apply `exclude_samples` / `exclude_samples_file`.
3. **Quantitative sample QC** (`olink_sample_qc.R`) on assay rows: per-sample median plus Q1/Q3-derived IQR checks against separate study mean ± `cutoff` SD bands. Shareable IDs are masked; private per-sample details retain real IDs.
4. **Dataset-level gate:** require **>80%** of evaluated samples to pass the median metric and **>80%** to pass the IQR metric (Q1 and Q3 both within their own bands). Individual flags do not trigger automatic sample removal.
   - **Fail:** print worst offending sample IDs/reasons and simulated minimum removal counts, save only QC diagnostics, then **stop before PCA, analysis-ready data, imputation, clocks, and the core CDP folder**. No recommendation CSV is written.
   - **Pass:** continue with all samples remaining after explicit exclusions and configured assay/SAMPLE filters.
5. **PCA diagnostics** (`olink_calculate_pca.R`, `olink_pca_plots.R`) on that eligible sample set; masked scores/plots go to `pca_info/` and are mirrored into `fast_qc_<trial>/` with generic upload filenames. Real-ID scores and the full object stay in `pca_details/`. PCA requires visual review (clustering / no anomalous batch structure).
6. **One analysis-ready dataset:** build the protein × sample matrix in memory for all eligible samples, KNN-impute by default, and write exactly one private `analysis_ready/Olink_analysis_ready.csv`. No raw post-QC or non-imputed duplicate is saved. ID-free imputation reports go to `imputation_info/`; sample-level details stay private.
7. **Proteomic clocks (optional):** if `run_clocks` is enabled, run pretrained clocks on the same eligible/assay-ready samples. Final results are combined into `analysis_ready/Olink_clocks.csv` with `Olink_clocks_README.md`; clock-labeled QC and imputation details go under `qc_details/`; ID-free definitions/summaries and Age-vs-clock plots go to `clock_info/`. No training is performed; clock failures are isolated per clock.
8. **Core CDP folder:** write exactly seven files to `qc_share_<trial>/fast_qc_<trial>/`. No zip is created.

## Components

### `Main.R` (entry point)

- Sources helpers relative to the script location; loads `config` from a CLI-provided path, `./config.R`, or an in-memory `config` list.
- Validates required settings (`trial_token`, `input_file`, `sample_col`, `value_col`) and builds deterministic paths via `resolve_output_paths()`.
- Implements the dataset-level quantitative gate, screen-only failure diagnostics, and output routing described above.
- Passes `qc_result$analysis_samples` (all samples remaining after explicit exclusions) to PCA, the in-memory analysis matrix, and clock orchestration; `qc_result$passed_samples` remains diagnostic only.
- Writes one consistent masked-ID map across QC and PCA shareable outputs; real IDs are confined to private artifacts.
- Writes the core CDP folder (`fast_qc_<trial>/`) from the same in-memory objects as the canonical detail files, so contents mirror exactly while filenames match the upload specification.
- Does not create a zip. Optional PCA object/duplicate/sidecar files are not generated.

### `output_paths.R` (deterministic layout)

- `resolve_output_paths(config)` returns all private/share roots, detail subdirectories, and `fast_qc_root` / `fast_qc_plots` from `trial_token` and `output_root` (default `"Output"`).
- `cdp_filename(paths, suffix)` returns `<trial>_<suffix>` for canonical detail files. Core CDP files intentionally use generic names without this prefix.
- `reset_output_tree(paths)` deletes and recreates only this trial's derived roots, including the core CDP folder.

### `olink_io_utils.R` (I/O and normalization helpers)

- **`read_olink_input()` / `read_parquet_file()`:** reads `.csv` via `read.csv(..., check.names = FALSE)` or `.parquet` via `arrow::read_parquet()` (fallback `nanoparquet::read_parquet()`).
- **`validate_required_columns()` / `apply_sample_exclusions()`:** enforce required columns and remove configured/external exclusion IDs before QC.
- **`build_protein_metadata()`:** extracts unique analyte-level rows for the shareable protein metadata output.
- **`build_analysis_matrix_from_long()`:** builds the protein × sample matrix in memory from long assay/SAMPLE rows for all analysis-eligible samples, preserving `NA` cells for explicit imputation. Duplicate protein/sample pairs are averaged.
- **`write_analysis_imputation_outputs()`:** reuses `knn_impute_matrix()` on the transposed matrix, returns the imputed matrix, and writes explicit files: shareable summary/protein list/report and private sample-level details. A protein missing in every sample falls back to protein median then cohort median, recorded in private details.

### `olink_annotation.R` (Uhlen tissue-enrichment annotation)

- **`load_olink_annotation_inputs()`:** reads vendored `uhlen_s2_tissue_enriched.csv` (ENSG-keyed) and `uniprot_to_ensembl.csv` (`UNIPROT -> ENSEMBL`), both under `Code/pipeline/annotations/`.
- **`build_olink_annotation(meta_df)`:** enriches the protein metadata. UniProt values are split on `[_;, ]` (multi-UniProt Olink rows), control tokens (`EXT/INC/AMP`) are treated as missing, each UniProt is mapped to ENSG(s), and ENSGs are looked up in the Uhlen table.
- **Output columns:** `ENSG_ID`, `Uhlen_description`, `Uhlen_display_name`, `enriched_tissue`, `tissue_annotation_status`.
- **Statuses:** `annotated`, `not_tissue_enriched`, `no_ensg_mapping`, `control_or_missing_uniprot`.
- **`annotation_coverage()`:** status-count summary written as `<trial>_olink_protein_metadata_coverage.csv`.

### `olink_sample_qc.R` (quantitative sample QC)

1. Filter to configured assay rows with non-missing sample and value.
2. Per sample compute `sample_median`, `sample_q1`, `sample_q3`, and `sample_iqr = Q3 - Q1`.
3. Compute separate study bands for `sample_median`, `sample_q1`, and `sample_q3`, each as `mean ± cutoff*SD`.
4. **Median metric** passes when `sample_median` is inside its band. **IQR metric** passes only when both `sample_q1` and `sample_q3` are inside their own bands (not a band on `sample_iqr` itself).
5. Evaluate dataset-level gates independently: `n_pass_median / n > min_pass_fraction` and `n_pass_iqr / n > min_pass_fraction`.
6. Rank offenders by positive band excess and simulate removing worst offenders until each failing gate clears the threshold; bands are recomputed after each simulated removal.
7. Return `summary`, masked `per_sample`, `passed_samples`, `analysis_samples`, real-ID `failure_recommendations`, `dataset_qc`, and `id_map`. The recommendations table is written only to `private_<trial>/qc_details/sample_qc_details/Olink_sample_qc_details.csv` and printed on failure; no CSV is written to the share tree.

### `olink_calculate_pca.R` (PCA computation)

1. Filter to configured assay/SAMPLE rows with non-missing sample, analyte ID, and value.
2. Pivot long → wide (sample × analyte) and form a numeric matrix.
3. Drop analytes with high missingness (>10%, or >5% for small n ≤ 88).
4. Median-impute remaining missing values per analyte (if enabled).
5. `prcomp(..., scale. = TRUE, center = TRUE)`; return scores (PC1–PC5), variance explained, loadings, the `prcomp` object, protein counts, proteins removed, and missingness threshold used.
6. `masked_scores` are provided; `Main.R` replaces their labels with the QC masked-ID map so QC and PCA share consistent masks.

### `olink_pca_plots.R` (visualization)

- Merges masked PCA scores with masked per-sample metadata and produces ggplot scatter plots per color variable.
- Hides legends when a categorical variable has many levels or when `show_legend = FALSE`.
- Pure visualization; no QC gating logic and no real IDs in plot inputs.

### `clock_preprocess.R`, `clock_utils.R`, `clock_module.R` (pretrained clocks module)

#### `clock_preprocess.R`

- `knn_impute_matrix()`: distance-weighted KNN with optional column scaling; used for analysis-ready imputation and partially missing clock proteins.
- `rint_transform_matrix()`: rank-based inverse normal transform per protein; used by ProtPhenoAge.
- `zscore_matrix()`: per-protein centering/scaling; used by Garst.
- `impute_rint_matrix()` remains as a legacy helper; ProtPhenoAge no longer imputes via KNN.

#### `clock_utils.R`

- **Sample metadata:** loads Sample ID + Age joined by normalized Sample ID (handles variants like `OKC001 - Pre` vs `OKC001-Pre`); no subject_id, birth dates, or sample dates.
- **Matrix builders:** build samples × Assay matrices from long assay/SAMPLE rows for `clocks_value_col` (default `config$value_col`), preserving `NA` so downstream preprocessing chooses the fill strategy.
- **Feature alignment:** `match_feature_names()` / `align_clock_features()` map required predictors to available Assay names case-insensitively with optional aliases.
- **Missing-feature policy:** `prepare_clock_matrix()` implements partially missing → KNN; entirely absent → `clock_absent_protein_fill = "zero"` (or an external reference median when supplied for raw-scale clocks); `keep_native_missing = TRUE` → `NA` for XGBoost native handling. For z-scored clocks (Garst), the absent protein is set to `0` at the scaling step, not filled with a raw NPX value: a constant column has `SD = 0`, so `(x - mean) / SD` is undefined, and the standardized value is set directly to the neutral `0`. The strict strategy exists for sensitivity analyses only.
- **Reporting:** `write_coverage_report()`, `write_clock_imputation_details()`, `write_clock_definitions()`, and Age-vs-clock plots. No manifest files are produced.
- **Interpretation helpers:** `add_age_difference()` computes `clock − Age`; `age_adjusted_residual()` computes within-cohort `lm(score ~ Age)` residuals for Garst scores.

#### `clock_module.R`

Orchestrates configured clocks with vendored local assets under `pipeline/clocks/` (see `clocks/SOURCES.md`). The pipeline resolves clock assets relative to its own folder, so the whole `pipeline/` directory is self-contained. Runner functions return results plus QC/imputation objects; the orchestrator writes them to deterministic locations:

- Final results: `analysis_ready/Olink_clocks.csv` (one combined file) plus `analysis_ready/Olink_clocks_README.md`; all non-key columns are prefixed with the clock key.
- QC details: `qc_details/clock_details/<clock>/` (`<clock>_clock_coverage_report.csv`, clock-labeled dropped samples, Python log, error/warning files when present).
- Imputation: `qc_details/imputation_details/clock_imputation_details/<clock>/` (`<clock>_clock_imputation_summary.csv`, `<clock>_clock_imputation_details.csv`).
- Shareable: `<trial>_olink_clock_definitions.csv`, `<trial>_olink_clock_imputation_summary.csv`, `<trial>_olink_clock_summary.csv`, and `<trial>_olink_clock_plots/` in `clock_info/`.

Clock-specific notes:

- **Geominne OrganAge:** local coefficients; Bladder excluded; gen1 hazard-like, gen2 years via Gompertz conversion with cohort mean Age. Missing proteins use the zero fill (or a supplied reference median).
- **Kuo PAC:** vendored Age + 128-predictor function. Missing predictors (e.g. `adamts16`, `itga2`, `klk3` in the ANTHEM fixture) are filled neutrally and reported.
- **Garst ProtFI/ProtMort:** vendored ProtBiom. KNN for partially missing proteins, z-score preprocessing by default, zero-fill after z-scoring for absent proteins. Raw scores are primary; age residuals are exploratory.
- **ProtPhenoAge:** vendored XGBoost model + Python script. Missing features stay `NA` for learned default branches; RINT is applied per protein. The transient Python input/output files are created with `tempfile()` and deleted after the run; no preprocessed input copy is written to outputs.

## Quantitative QC gate (enforced in `Main.R`)

- **Criteria (both required):** `n_pass_median / n_evaluated > min_pass_fraction` and `n_pass_iqr / n_evaluated > min_pass_fraction` (default: both >80%), using the selected `value_col`. The median band and the Q1/Q3 bands are separate; IQR pass requires Q1 and Q3 both inside their own bands.
- **On failure:** masked shareable QC diagnostics and private real-ID sample details are saved; console lists worst offending samples with real IDs/reasons plus minimum removal counts for the median gate, IQR gate, and both gates. Pipeline exits before PCA/plots/analysis-ready data/imputation/clocks/core CDP folder.
- **On pass:** PCA diagnostics, one imputed analysis-ready dataset, and (if enabled) clocks are generated for all samples remaining after explicit exclusions/assay/SAMPLE filters. Individual QC-failing samples are not silently removed. PCA clustering/batch structure remains a **visual review** requirement.

## Output separation

### `qc_share_<trial>` (shareable)

#### Core CDP upload folder: `fast_qc_<trial>/`

Exactly seven files, written from the same objects as the detail copies:

```text
olink_sample_qc_summary.csv
sample_qc_per_sample_masked.csv
variance_explained.csv
pca_scores_masked.csv
pca_loadings_masked.csv
plots/pca_PlateID.png
plots/pca_SampleQC.png
```

No zip file is produced. Optional PCA duplicates, metabolite-named count files, PCA-object exports, and count/threshold sidecars are not generated.

#### Detail-only diagnostics

- `sample_qc/<trial>_olink_sample_qc_summary.csv`, `<trial>_olink_qc_per_sample.csv` (masked IDs)
- `pca_info/<trial>_olink_pca_summary.csv`, `<trial>_olink_variance_explained.csv`, `<trial>_olink_pca_loadings.csv`, `<trial>_olink_pca_scores.csv` (masked), `<trial>_olink_qc_plots/`
- `protein_metadata/<trial>_olink_protein_metadata.csv`, `<trial>_olink_protein_metadata_coverage.csv` (Uhlen tissue-enrichment annotation + coverage)
- `imputation_info/<trial>_olink_imputation_summary.csv`, `<trial>_olink_imputed_proteins.csv`, `<trial>_olink_imputation_report.txt` (no SampleIDs)
- `clock_info/<trial>_olink_clock_definitions.csv`, `<trial>_olink_clock_imputation_summary.csv`, `<trial>_olink_clock_summary.csv`, `<trial>_olink_clock_plots/` (Age and clock estimates only)

### `private_<trial>` (QUARANTINED, DO NOT SHARE)

- `analysis_ready/Olink_analysis_ready.csv` (single imputed matrix; OlinkID rows × eligible sample columns)
- `analysis_ready/Olink_clocks.csv` (combined clock results with clock-prefixed columns) plus `analysis_ready/Olink_clocks_README.md`
- `qc_details/sample_qc_details/Olink_sample_qc_details.csv` (real IDs)
- `qc_details/imputation_details/Olink_imputation_details.csv` and `<clock>_clock_imputation_details.csv` / `<clock>_clock_imputation_summary.csv`
- `qc_details/clock_details/<clock>/` (`<clock>_clock_coverage_report.csv`, clock-labeled dropped samples, logs, errors/warnings)
- `pca_details/Olink_pca_scores.csv` (real IDs), optional `Olink_pca_object.rds`

Protein/analyte metadata and ID-free summaries/plots are shareable; all subject-level expression matrices/scores, private imputation details, and per-sample clock outputs are private/quarantined.

## Clock interpretation rules

- Age-type clocks: `PAC_proteomic_age`, `protphenoage`, and Geominne gen2 years. Their difference columns are **clock − Age**.
- Geominne gen1 and Garst `ProtFI`/`ProtMort` are **not** age in years. Gen1 is hazard-like; Garst scores are frailty/mortality scores. Age and within-cohort residuals are provided for interpretation only.
- All clock outputs are exploratory QC outputs here, not validated clinical estimates.

## Dependencies

- R (>= 4.0)
- `ggplot2` (plots), `tidyr` (pivoting)
- `arrow` (recommended) or `nanoparquet` for `.parquet` inputs
- Optional (clocks): `pkgload` recommended for loading vendored ProtBiom (Garst); Python 3 with `pandas`, `numpy`, `scipy`, `scikit-learn`, `xgboost` for ProtPhenoAge. Vendored pretrained assets and attributions are documented in `pipeline/clocks/SOURCES.md`.
