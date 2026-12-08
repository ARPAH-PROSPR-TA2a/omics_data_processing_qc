# Olink QC Pipeline

Config-driven quality control pipeline for **long-format raw Olink proteomics data** (CSV or Parquet). It runs quantitative sample QC, enforces pass/fail gates, and (when quantitative QC passes) writes one private, imputed analysis-ready dataset plus shareable QC/PCA/clock diagnostics for CDP upload.

## Installation

1. Install R (version 4.0 or higher recommended).
2. Install required R packages:
   ```r
   install.packages(c("ggplot2", "tidyr"))
   ```
3. For Parquet inputs, install a parquet reader (at least one):
   ```r
   install.packages("arrow")        # recommended
   # or: install.packages("nanoparquet")
   ```
   Both readers are detected automatically by the pipeline.
4. For optional proteomic clocks, provide a Python environment with `pandas`, `numpy`,
   `scipy`, `scikit-learn`, and `xgboost` (ProtPhenoAge). Set `config$python_bin`
   to that interpreter (e.g. `".venv-clocks/bin/python"`). Clock code/models/weights
   and annotation references are vendored inside `pipeline/` (`clocks/`, `annotations/`);
   no network access is needed at run time.
5. Pipeline files (the whole `pipeline/` folder is self-contained and copy/pasteable):
   - `Main.R` (entry point)
   - `config.R` (run configuration template)
   - `output_paths.R` (trial-token-driven output tree and CDP filename helper)
   - `olink_io_utils.R`, `olink_sample_qc.R`, `olink_calculate_pca.R`, `olink_pca_plots.R`, `olink_annotation.R`
   - `clock_preprocess.R`, `clock_utils.R`, `clock_module.R` (optional pretrained proteomic clocks module)
   - `annotations/` (Uhlen tissue-enrichment + UniProt/ENSG mapping CSVs + builder)
   - `clocks/` (vendored clock code/models/weights + `SOURCES.md`)

## Supported input data

- **Formats:** `.csv` or `.parquet` (`config$input_format = "auto" | "csv" | "parquet"`).
- **Structure:** **long-format raw Olink NPX exports** (one row per sample × analyte/measurement), such as:
  - CARDIA-style long CSV (e.g. columns like `SAMPLE_ID`, `OlinkID`, `NPX`, `PCNormalizedNPX`, `AssayType`, `SampleType`, `PlateID`, `SampleQC`, ...)
  - ANTHEM-style extended NPX Parquet (e.g. columns like `SampleID`, `OlinkID`, `UniProt`, `Assay`, `AssayType`, `Panel`, `NPX`, `PCNormalizedNPX`, `SampleQC`, ...)
- **Sample column is required:** set `config$sample_col` explicitly (e.g. `"SAMPLE_ID"` for CARDIA, `"SampleID"` for ANTHEM).
- **Value column:** set `config$value_col` to the measurement to use for QC/PCA/export (e.g. `"NPX"` or `"PCNormalizedNPX"`).
- Wide matrices with protein columns as headers are not assumed/supported; provide raw long-format files.
- ANTHEM data used during development are a **local test fixture only**. They are not embedded in shared code/artifacts, and original `Data/` files are never modified.

### Typical long-format columns (examples)

| Column | Description | Example |
|--------|-------------|---------|
| sample column (`config$sample_col`) | Sample identifier | `SAMPLE_ID` / `SampleID` |
| `OlinkID` | Protein/analyte identifier | `OID45518` |
| `Assay` | Protein/analyte name | `IL6` |
| `UniProt` | UniProt ID (if present) | `P05231` |
| `NPX`, `PCNormalizedNPX` | Expression values (select via `value_col`) | numeric |
| `AssayType` | Assay type | `assay`, `ext_ctrl`, ... |
| `SampleType` | Sample type | `SAMPLE`, control types |
| `PlateID`, `SampleQC` | Batch/QC metadata | varies |

By default, quantitative QC and PCA use rows where `AssayType == assay_keep` (default `"assay"`) and, for PCA/analysis filtering, `SampleType == sample_type_keep` (default `"SAMPLE"`), as configured.

## Configuration and running

1. Copy/edit `Code/pipeline/config.R` for your run (or use a study-specific config such as `config_anthem_clocks.R`).
2. Set **`trial_token`** (the one study/run identifier) and optionally `output_root` (default `"Output"`). The token drives both output roots and every CDP filename. No study name is hardcoded in shared pipeline code.
3. Run from the command line:
   ```bash
   Rscript Code/pipeline/Main.R Code/pipeline/config.R
   ```
   If no path is given, `Main.R` looks for `config.R` (cwd or script directory) or an existing `config` object.

### Key config fields (`config.R`)

- **Run identity/outputs:** `trial_token` (**required**), `output_root` (default `"Output"`).
- **Input:** `input_file`, `input_format` (`"auto"|"csv"|"parquet"`).
- **Columns (required mapping):** `sample_col` (**required**), `value_col` (`"NPX"` or `"PCNormalizedNPX"`), `olink_id_col` (default `"OlinkID"`), `assay_type_col`, `assay_keep`, `sample_type_col`, `sample_type_keep`, `assay_col`, `protein_metadata_cols`.
- **Rerun/exclusions:** `exclude_samples` (character vector) and/or `exclude_samples_file` (path; one sample ID per line, or a CSV/TSV with a column matching `sample_col` or the first column). Excluded samples are removed before QC.
- **QC gate:** `cutoff = 3`, `min_pass_fraction = 0.80`.
- **PCA/plots:** `pca_color_vars`, `show_legend`, `save_full_pca_object`.
- **Analysis-ready imputation (default ON):** `impute_analysis_ready_matrix = TRUE`, `analysis_impute_method = "knn"`, `analysis_impute_k = 10`, `analysis_impute_scale = TRUE`, `analysis_impute_weighted = TRUE`. Exactly one dataset is written: `Olink_analysis_ready.csv`.
- **Proteomic clocks (optional, pretrained):** `run_clocks`, `sample_meta_file`, `sample_meta_id_col`, `sample_meta_age_col`, `protein_meta_file`, `clocks_value_col`, per-clock toggles (`clock_geominne_organage`, `clock_kuo_pac`, `clock_garst_protfi`, `clock_protphenoage`), plus:
  - `python_bin`, `garst_impute_k`, `garst_scale`, `clock_protein_aliases`
  - Missing-feature strategy: `clock_missing_feature_strategy = "neutral_fill"` (default; `"strict"` available), `clock_reference_medians_file` (optional external reference medians), `clock_absent_protein_fill = "zero"`, `clock_knn_k`, `clock_knn_scale`, `clock_knn_weighted`
  - Shareable plots: `clock_create_plots = TRUE`

## Quantitative QC gate and rerun workflow

Sample-level QC is computed on assay rows using `value_col`. The median and IQR are **separate** metrics, and each is evaluated independently:

1. **Median metric:** the per-sample median must lie within the study mean ± `cutoff` SD of sample medians.
2. **IQR metric:** the sample's `Q1` **and** `Q3` must each lie within their own study mean ± `cutoff` SD band. A sample passes the IQR metric only when both tails pass; one combined IQR threshold gate is used.

The dataset-level gate requires **strictly more than `min_pass_fraction`** (default **>80%**) of evaluated samples to pass the median metric **and** strictly more than 80% to pass the IQR metric. A sample flagged for either metric is diagnostic; it is **not automatically removed**. When the gates pass, downstream steps use all eligible samples remaining after explicit `exclude_samples` / `exclude_samples_file` exclusions and the configured assay/SAMPLE filters, including samples that failed an individual QC metric.

Behavior:
- **If either dataset-level gate is NOT met:** the pipeline prints failing samples with real IDs, reasons, worst-offender ranking, and simulated minimum removal counts, saves masked shareable QC diagnostics plus private real-ID sample details, and **stops before PCA, analysis-ready data, imputation, clocks, and the core CDP folder**. There is no `qc_failure_recommendations.csv`; recommendations are screen-only.
  - **Action:** add the listed offending sample IDs to `config$exclude_samples` or `config$exclude_samples_file`, then rerun until both metrics exceed the threshold. Removals are never applied silently.
- **If both gates ARE met:** the pipeline proceeds to generate PCA diagnostics, one imputed analysis-ready dataset, and (if enabled) clocks.

**PCA (qualitative):** PCA outputs are generated for review. PCA must be **visually reviewed** for expected biological clustering and no anomalous batch structure before QC is considered complete (this is not auto-verified).

## Outputs and privacy/quarantine

Every run regenerates only its own trial tree:

```
Output/
  private_<trial_token>/
    analysis_ready/
      Olink_analysis_ready.csv           # the ONLY analysis dataset (imputed)
      Olink_clocks.csv                   # combined clock results
      Olink_clocks_README.md
      clocks/                            # empty clock subfolders retained
    qc_details/
      sample_qc_details/Olink_sample_qc_details.csv
      imputation_details/Olink_imputation_details.csv
      imputation_details/clock_imputation_details/<clock>/<clock>_clock_imputation_*.csv
      clock_details/<clock>/<clock>_clock_*.csv
    pca_details/
      Olink_pca_scores.csv
      Olink_pca_summary.csv
      Olink_pca_object.rds
  qc_share_<trial_token>/
    fast_qc_<trial_token>/              # CORE CDP UPLOAD FOLDER
      olink_sample_qc_summary.csv
      sample_qc_per_sample_masked.csv
      variance_explained.csv
      pca_scores_masked.csv
      pca_loadings_masked.csv
      plots/
        pca_PlateID.png
        pca_SampleQC.png
    sample_qc/                          # detail-only diagnostics
    pca_info/                           # detail-only diagnostics
    protein_metadata/                   # detail-only diagnostics
    imputation_info/                    # detail-only diagnostics
    clock_info/                         # detail-only diagnostics
```

All paths and filenames are lowercase `snake_case`. Raw input files under `Data/` are never modified.

### Shareable outputs — `Output/qc_share_<trial>/`

There are two tiers inside the share tree.

#### 1. Core CDP upload folder — `fast_qc_<trial>/`

This is the **only folder to upload to CDP**. It contains exactly these seven files, with generic filenames and no trial prefix:

```text
fast_qc_<trial>/
  olink_sample_qc_summary.csv
  sample_qc_per_sample_masked.csv
  variance_explained.csv
  pca_scores_masked.csv
  pca_loadings_masked.csv
  plots/
    pca_PlateID.png
    pca_SampleQC.png
```

These files are written from the same in-memory objects as the detail copies, so contents mirror exactly. All sample IDs in this folder are masked. There is no zip file.

#### 2. Detail-only diagnostics

The remaining folders in `qc_share_<trial>/` are for inspection only and are **not** part of the CDP upload:

| Directory | Files |
|-----------|-------|
| `sample_qc/` | `<trial>_olink_sample_qc_summary.csv`, `<trial>_olink_qc_per_sample.csv` |
| `pca_info/` | `<trial>_olink_pca_summary.csv`, `<trial>_olink_pca_loadings.csv`, `<trial>_olink_pca_scores.csv` (**masked**), `<trial>_olink_variance_explained.csv`, `<trial>_olink_qc_plots/` |
| `protein_metadata/` | `<trial>_olink_protein_metadata.csv`, `<trial>_olink_protein_metadata_coverage.csv` |
| `imputation_info/` | `<trial>_olink_imputation_summary.csv`, `<trial>_olink_imputed_proteins.csv`, `<trial>_olink_imputation_report.txt` (**no SampleIDs**) |
| `clock_info/` | `<trial>_olink_clock_definitions.csv`, `<trial>_olink_clock_imputation_summary.csv`, `<trial>_olink_clock_summary.csv`, `<trial>_olink_clock_plots/` |

Optional PCA duplicates, metabolite-named count files, PCA-object exports, and count/threshold sidecars are no longer generated. Real-ID PCA scores and the full PCA object remain private.

### Private/quarantined outputs — `Output/private_<trial>/` (**DO NOT SHARE**)

- `analysis_ready/Olink_analysis_ready.csv` — one protein × sample NPX matrix for all eligible samples after exclusions/filters, with analysis-ready KNN imputation applied. No raw post-QC or non-imputed duplicate is written.
- `analysis_ready/Olink_clocks.csv` — one combined per-sample clock result file with clock-prefixed columns and one shared `Age`.
- `analysis_ready/Olink_clocks_README.md` — column meanings, interpretation caveats, and provenance pointer.
- `qc_details/sample_qc_details/Olink_sample_qc_details.csv` — per-sample pass/fail detail with real IDs, reasons, severity ranks, and simulated removal sets.
- `qc_details/imputation_details/Olink_imputation_details.csv` — sample/protein-level imputation details for the analysis dataset.
- `qc_details/imputation_details/clock_imputation_details/<clock>/` — `<clock>_clock_imputation_details.csv` and `<clock>_clock_imputation_summary.csv`.
- `qc_details/clock_details/<clock>/` — `<clock>_clock_coverage_report.csv`, dropped-sample reports, Python logs, and any clock-labeled error/warning files.
- `pca_details/Olink_pca_scores.csv` — real-ID PCA scores; `Olink_pca_object.rds` is the full PCA object when `save_full_pca_object = TRUE`.

## Protein/analyte annotation (Uhlen tissue enrichment)

The shareable protein metadata is enriched with organ-of-origin/tissue-enrichment
information from the Uhlen tissue-enriched table (S2), matching the SomaScan
pipeline convention.

- **Join key (Olink):** `UniProt` (from the Olink export) is mapped to Ensembl
  gene IDs (`ENSG_ID`) via a vendored `uniprot_to_ensembl.csv` crosswalk, then
  ENSG is looked up in the vendored `uhlen_s2_tissue_enriched.csv`.
- **Multi-UniProt rows:** underscore/comma/semicolon-separated UniProt IDs are
  split and mapped; mapped ENSGs/tissues are reported as `|`-joined unique
  values (deterministic order).
- **Controls/missing:** `EXT/INC/AMP` control rows (or missing UniProt) are
  labeled `control_or_missing_uniprot`.
- **Added columns:** `ENSG_ID`, `Uhlen_description`, `Uhlen_display_name`,
  `enriched_tissue`, `tissue_annotation_status`.
- **Status values (explicit):** `annotated` (tissue-enriched match),
  `not_tissue_enriched` (ENSG mapped but not in the Uhlen tissue-enriched set),
  `no_ensg_mapping` (UniProt present but no ENSG mapping),
  `control_or_missing_uniprot`.
- **Coverage:** `protein_metadata/<trial>_olink_protein_metadata_coverage.csv`
  reports counts per status.
- **Vendored inputs (runtime reads CSVs only, no Bioconductor needed):**
  `Code/pipeline/annotations/uhlen_s2_tissue_enriched.csv`,
  `Code/pipeline/annotations/uniprot_to_ensembl.csv`. Regenerate with:
  ```bash
  Rscript Code/pipeline/annotations/build_annotation_inputs.R [source_xlsx]
  ```
  (requires `readxl`, `org.Hs.eg.db`, `AnnotationDbi`.)

## Analysis-ready imputation

- Default: **ON**. Uses the same reusable KNN routine as clock preprocessing (`knn_impute_matrix`).
- The matrix is built in memory after exclusions/assay/SAMPLE filtering, imputed, and written once as `Olink_analysis_ready.csv`.
- Shareable imputation outputs contain **no SampleIDs**: aggregate summary, list of imputed proteins, and a text report.
- A private details file contains SampleID/protein-level rows for troubleshooting.
- A protein that is entirely absent after QC cannot be KNN-imputed; it is filled with the protein median when available, otherwise the cohort-wide panel median, and this fallback is reported in the private details.

## Proteomic clocks module (optional, pretrained)

When `config$run_clocks = TRUE` and quantitative QC has **passed**, the pipeline runs pretrained clocks at the end of the run. No model training is performed.

- **Self-contained package:** the `Code/pipeline/` folder contains all pipeline code plus vendored clock code/models/weights (`clocks/`) and annotation references (`annotations/`). Copy this folder into a repo/project and run `Rscript pipeline/Main.R pipeline/config.R` (or from inside the folder). No paths outside `pipeline/` are required for code/assets.
- **Assets and attribution:** clock code/assets are vendored under `pipeline/clocks/` with provenance and citations in `pipeline/clocks/SOURCES.md`. Retain all attributions/citations and comply with upstream license/terms (e.g. ProtPhenoAge upstream is CC BY-NC-ND 4.0).
- **Privacy:** final per-sample results and all supporting details stay private; ID-free definitions, summaries, and plots are written to `clock_info/`.
- **Inputs:** uses the same eligible samples remaining after explicit exclusions as the analysis matrix (not just individually passing samples) and `config$clocks_value_col` (defaults to `config$value_col`; `NPX` or `PCNormalizedNPX`). Data are reshaped/filtered to samples × Assay matrices. Protein mapping comes from the input data or `config$protein_meta_file` when provided.
- **Sample metadata (age-dependent clocks):** clocks needing age use `config$sample_meta_file` with **Sample ID + Age**, joined by Sample ID (`config$sample_meta_id_col`, defaults to `config$sample_col`; `config$sample_meta_age_col`, default `"Age"`). **No `subject_id` and no birth/sample dates** are required or used. Age-dependent: Geominne OrganAge, Kuo PAC, Garst ProtFI (ProtMort itself does not require age but is run in the same module). ProtPhenoAge does not need Age for prediction, but Age is joined when available to compute `protphenoage - Age`.

### Missing clock proteins/features

Clocks do **not** hard-fail when one or a few predictors are missing. Behavior is explicit and reported in the shareable `<trial>_olink_clock_imputation_summary.csv` and private `<clock>_clock_imputation_details.csv` / `<clock>_clock_imputation_summary.csv` files. The shareable summaries include `n_proteins_required` and `n_proteins_in_panel` for each clock:

- **Partially missing proteins:** KNN across analysis-eligible samples (`clock_knn_k`, scaled/weighted by default).
- **Proteins absent from the panel:** `clock_absent_protein_fill = "zero"` (default). A zero contributes nothing to the score. For z-scored linear scores (Garst when `garst_scale = TRUE`), the absent protein is **set to 0 at the scaling step**, not filled with a raw value first: a constant column has `SD = 0`, so `(x - mean) / SD` is undefined, and the standardized value is set directly to the neutral `0` (`0 × β = 0`). For the raw-NPX hazard models (Geominne, Kuo), the raw value is set to `0`, so the protein's hazard multiplier is `exp(0) = 1` (no effect). If `clock_reference_medians_file` is supplied, those medians are used instead for the raw-scale clocks.
- **ProtPhenoAge:** **no imputation by design.** Missing model features remain `NA` so the vendored XGBoost model uses its learned missing/default split direction. The transient Python input file is created in the R temp directory and deleted after the model call; no preprocessed input copy appears in outputs.
- **Geominne:** never dropped for missing proteins; absent predictors get the zero fill described above (or the supplied reference median).
- **Kuo PAC:** estimates are still produced when one/few of the 128 predictors are absent; zero-filled predictors contribute `exp(0) = 1` and are reported as assumptions, not measured values.
- `clock_missing_feature_strategy = "strict"` is available for sensitivity analyses, but is not the default.

### Supported clocks (vendored, pretrained)

- **Geominne OrganAge** (`clock_geominne_organage`): organ-specific clocks from local `coefficients.rds`/`organ_proteins.rds` (Bladder excluded per model). Outputs gen1 and gen2 predictions plus gen2 years. **gen1 is a hazard-like prediction, not age**; **gen2 years** are converted via the published Gompertz formula using the cohort mean Age as baseline and are exploratory.
- **Kuo PAC** (`clock_kuo_pac`): PAC proteomic age from the vendored function (Age + 128 predictors). `PAC_proteomic_age` is in **years**; `PAC_minus_age = PAC_proteomic_age - Age`.
- **Garst ProtFI/ProtMort** (`clock_garst_protfi`): vendored ProtBiom package/data. **ProtFI and ProtMort are frailty/mortality scores, not ages.** Raw scores are retained, and `ProtFI_age_residual` / `ProtMort_age_residual` are added from within-cohort `lm(score ~ Age)` for interpretation only; these residuals are **exploratory and not portable** across studies. ProtFI requires Age; ProtMort is scored when possible.
- **ProtPhenoAge** (`clock_protphenoage`): pretrained UKB XGBoost model (185 features) via the vendored Python script. `protphenoage` is in **years**; `protphenoage_minus_age = protphenoage - Age` when Age metadata are available. Preprocessing is RINT per protein with XGBoost native missing handling (no KNN).

Age-type clocks report the difference as **clock − Age**. Non-age scores are labeled as such and are not given `clock - Age` columns.

Clock runs are isolated per clock: a failure in one clock is reported and does not prevent others or invalidate QC outputs.

## Core functions

- **`read_olink_input` / helpers (`olink_io_utils.R`):** read CSV/Parquet long-format inputs, validate/map columns, apply exclusions, build protein metadata, build the analysis matrix in memory, KNN-impute it, and write ID-free vs private imputation reports.
- **`resolve_output_paths` / `reset_output_tree` / `cdp_filename` (`output_paths.R`):** deterministic trial-token-driven private/share roots, the `fast_qc_<trial>/` core CDP folder, detail-only subdirectories, and canonical detail filenames.
- **`olink_sample_qc` (`olink_sample_qc.R`):** per-sample median QC plus Q1/Q3-based IQR QC on assay rows (`cutoff` SD), dataset-level pass gates, and worst-offender/minimum-removal diagnostics (screen and private details only).
- **`olink_calculate_pca` (`olink_calculate_pca.R`):** filters assay/SAMPLE rows, handles missingness/imputation, and computes PCA (`prcomp`) returning scores/loadings/variance.
- **`olink_pca_plots` (`olink_pca_plots.R`):** generates PCA scatter plots colored by metadata variables.
- **`clock_preprocess.R`:** shared KNN imputation, RINT, and z-scoring helpers.
- **`clock_utils.R`:** sample ID/Age alignment, protein mapping, feature alignment/neutral fills, coverage helpers, age differences/residuals, clock definitions, and shareable Age-vs-clock plots.
- **`clock_module.R`:** vendored-clock runners and orchestration with final results split from QC/imputation details.

## Examples (config snippets)

ANTHEM extended NPX Parquet (local development fixture; paths reflect current setup):
```r
config$trial_token <- "anthem"
config$output_root <- "Output"
config$input_file <- "Data/ANTHEM/omics/Miller_ANTHEM_Olink_Extended_NPX.parquet"
config$sample_col <- "SampleID"
config$value_col  <- "PCNormalizedNPX"  # or "NPX"
config$sample_meta_file <- "Data/ANTHEM/clinical/Miller_ANTHEM_MetaData_Covariates_Olink_V1.csv"
config$sample_meta_age_col <- "Age"
```

CARDIA long CSV:
```r
config$trial_token <- "cardia"
config$input_file <- "Data/CARDIA/CARDIA_OlinkHT_NPX_c2_20240617.csv"
config$sample_col <- "SAMPLE_ID"
config$value_col  <- "NPX"              # or "PCNormalizedNPX" if desired
```

## Contact

For questions or issues, contact: cpr2139@cumc.columbia.edu
