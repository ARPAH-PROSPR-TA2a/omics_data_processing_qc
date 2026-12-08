# ==============================================================================
# Olink QC Pipeline Configuration
# Edit this file for each run, then run: Rscript Main.R config.R
# (or source/run Main.R with this config in the working context)
# ==============================================================================

config <- list(
  # --- Run identity and outputs (required) ---
  # One token drives Output/private_<trial_token>, Output/qc_share_<trial_token>,
  # the fast_qc_<trial_token>/ core CDP folder, and canonical detail filenames.
  trial_token = "study_token",
  output_root = "Output",

  # --- Input (required) ---
  # Path to raw long-format Olink data (.csv or .parquet), e.g. ANTHEM parquet or CARDIA CSV
  input_file = "path/to/input.csv",
  # "auto", "csv", or "parquet"
  input_format = "auto",

  # --- Column mapping (sample_col is required) ---
  sample_col = "SAMPLE_ID",      # e.g. "SAMPLE_ID" (CARDIA) or "SampleID" (ANTHEM)
  value_col = "NPX",             # e.g. "NPX" or "PCNormalizedNPX"
  olink_id_col = "OlinkID",
  assay_col = "Assay",
  assay_type_col = "AssayType",
  assay_keep = "assay",
  sample_type_col = "SampleType",
  sample_type_keep = "SAMPLE",

  # --- Rerun / exclusions (remove reported failing samples, then rerun) ---
  exclude_samples = character(), # e.g. c("S001", "S002")
  exclude_samples_file = NULL,   # optional path: one sample ID per line (or CSV with header matching sample_col)

  # --- Quantitative QC gate (kept as current behavior) ---
  cutoff = 3,
  min_pass_fraction = 0.80,

  # --- Analysis-ready imputation (default ON) ---
  # Exactly one private dataset is written:
  #   <output_root>/private_<trial_token>/analysis_ready/Olink_analysis_ready.csv
  # Imputation uses the shared KNN routine. No raw post-QC or non-imputed
  # duplicate matrix is written.
  impute_analysis_ready_matrix = TRUE,
  analysis_impute_method = "knn",     # currently only "knn" supported
  analysis_impute_k = 10,
  analysis_impute_scale = TRUE,
  analysis_impute_weighted = TRUE,

  # --- PCA / plots ---
  pca_color_vars = c("PlateID", "SampleQC"),
  show_legend = TRUE,
  save_full_pca_object = TRUE,

  # --- Optional column overrides ---
  # Extra metadata columns to include in shareable protein metadata when present
  protein_metadata_cols = c("OlinkID", "Assay", "UniProt", "Panel"),

  # --- Proteomic clocks (pretrained; post-QC-pass only; outputs PRIVATE/QUARANTINED) ---
  # Runs only when quantitative QC passes. Final results go to
  #   <output_root>/private_<trial_token>/analysis_ready/Olink_clocks.csv (plus README)
  # Clock QC details go under qc_details/clock_details/ and imputation details
  # under qc_details/imputation_details/clock_imputation_details/.
  run_clocks = FALSE,
  # Sample metadata for age-dependent clocks: must provide Sample ID + Age per sample
  # (joined by Sample ID). No subject_id and no birth/sample dates required.
  sample_meta_file = NULL,          # path to CSV/TSV/Parquet with Sample ID and Age
  sample_meta_id_col = NULL,        # defaults to config$sample_col if NULL
  sample_meta_age_col = "Age",
  # Optional external protein/analyte mapping file (else derived from input data)
  protein_meta_file = NULL,
  clocks_value_col = NULL,          # defaults to config$value_col if NULL
  # Per-clock toggles (set to TRUE to run; require assets in clocks/ vendored in this pipeline folder)
  clock_geominne_organage = FALSE,  # needs Age
  clock_kuo_pac = FALSE,            # needs Age
  clock_garst_protfi = FALSE,       # ProtFI needs Age; ProtMort does not
  clock_protphenoage = FALSE,       # no Age required by model input
  # Optional clock settings
  python_bin = "python3",           # for ProtPhenoAge
  garst_impute_k = 5,               # KNN k for partially missing Garst proteins
  garst_scale = TRUE,               # z-score per protein for Garst input

  # Missing clock proteins/features (default: neutral fill, never hard-fail for 1-2 proteins)
  clock_missing_feature_strategy = "neutral_fill", # "neutral_fill" or "strict"
  clock_reference_medians_file = NULL, # optional CSV/parquet: Assay/feature + median/value
  clock_reference_medians_id_col = NULL,
  clock_reference_medians_value_col = NULL,
  clock_absent_protein_fill = "zero", # entirely absent protein: 0 (neutral, no score contribution)
  clock_knn_k = 10,                 # KNN k for partially missing clock proteins
  clock_knn_scale = TRUE,
  clock_knn_weighted = TRUE,
  clock_protein_aliases = NULL,     # optional named list for name mapping overrides

  # Shareable clock plots (Age vs clock estimate; no IDs/other metadata)
  clock_create_plots = TRUE
)
