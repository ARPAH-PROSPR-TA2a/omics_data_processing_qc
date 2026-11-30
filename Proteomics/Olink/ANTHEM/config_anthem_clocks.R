# ANTHEM end-to-end config (QC + pretrained clocks)
# This dataset is a local development/test fixture only; it is not distributed
# with the pipeline and no ANTHEM-derived values are embedded in shared code.
config <- list(
  # Trial token drives Output/private_anthem, Output/qc_share_anthem, the
  # fast_qc_anthem/ core CDP folder, and all anthem_* detail filenames. Do not
  # hardcode ANTHEM inside shared pipeline code.
  trial_token = "anthem",
  output_root = "Output",

  input_file = "Data/ANTHEM/omics/Miller_ANTHEM_Olink_Extended_NPX.parquet",
  input_format = "auto",

  sample_col = "SampleID",
  value_col = "PCNormalizedNPX",
  olink_id_col = "OlinkID",
  assay_col = "Assay",
  assay_type_col = "AssayType",
  assay_keep = "assay",
  sample_type_col = "SampleType",
  sample_type_keep = "SAMPLE",

  exclude_samples = character(),
  exclude_samples_file = NULL,

  cutoff = 3,
  min_pass_fraction = 0.80,

  # One imputed Olink_analysis_ready.csv is written in private_anthem/analysis_ready/.
  impute_analysis_ready_matrix = TRUE,
  analysis_impute_method = "knn",
  analysis_impute_k = 10,
  analysis_impute_scale = TRUE,
  analysis_impute_weighted = TRUE,

  pca_color_vars = c("PlateID", "SampleQC"),
  show_legend = TRUE,
  save_full_pca_object = TRUE,
  protein_metadata_cols = c("OlinkID", "Assay", "UniProt", "Panel"),

  run_clocks = TRUE,
  sample_meta_file = "Data/ANTHEM/clinical/Miller_ANTHEM_MetaData_Covariates_Olink_V1.csv",
  sample_meta_id_col = "SampleID",
  sample_meta_age_col = "Age",
  protein_meta_file = NULL,
  clocks_value_col = NULL,

  clock_geominne_organage = TRUE,
  clock_kuo_pac = TRUE,
  clock_garst_protfi = TRUE,
  clock_protphenoage = TRUE,

  python_bin = ".venv-clocks/bin/python",
  garst_impute_k = 5,
  garst_scale = TRUE,

  clock_missing_feature_strategy = "neutral_fill",
  clock_reference_medians_file = NULL,
  clock_reference_medians_id_col = NULL,
  clock_reference_medians_value_col = NULL,
  clock_absent_protein_fill = "cohort_panel_median",
  clock_knn_k = 10,
  clock_knn_scale = TRUE,
  clock_knn_weighted = TRUE,
  clock_protein_aliases = NULL,

  clock_create_plots = TRUE
)
