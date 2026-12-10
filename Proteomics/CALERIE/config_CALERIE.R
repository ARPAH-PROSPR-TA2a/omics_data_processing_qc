# ============================================================================
# SomaScan + OrganAge pipeline configuration - CALERIE
#
# This is the config used to run the CALERIE cohort. It is passed to the
# unified pipeline by ./CALERIE_Main.R:
#   Rscript Proteomics/CALERIE/CALERIE_Main.R [project_root]
#
# Four chunks, in order:
#   1. Data loading
#   2. Phenotype + replicates
#   3. PCA
#   4. Clocks (OrganAge + Tanaka)
#
# QC thresholds are FIXED in somascan_qc_gate.R and are not configurable.
# ============================================================================


# --- 1. DATA LOADING --------------------------------------------------------
# One study_name drives Output/private_<study_name> and Output/qc_share_<study_name>.
config <- list(
  study_name      = "CALERIE",
  output_root     = "Output/",

  # Input ADAT (.adat). Must contain SampleType / SampleId and seq.* analytes.
  # Point this at the ANML-normalized (.anmlSMP) ADAT: OrganAge consumes its raw
  # ANML-normalized RFU values directly.
  adat_file       = "Output/Data/CALERIE_fixed_names.adat",

  # FALSE (default): required QC gates are enforced and halt on failure.
  # TRUE: all QC still runs and is written, but nothing halts (report-only).
  ignore_FAST_QC  = FALSE,

  sample_id_col     = "SampleId",
  sample_type_col   = "SampleType",
  sample_type_value = "Sample",

  # Sample IDs to drop before QC (also settable via a one-ID-per-line file).
  exclude_samples      = character(),
  exclude_samples_file = NULL,

  # Analysis-ready values are KNN-imputed (k = 10; see somascan_imputation.R).
  # FALSE (default): write only the imputed matrix.
  # TRUE: also write a non-imputed (NA-preserving) copy alongside it.
  write_raw_analysis_ready = FALSE
)


# --- 2. PHENOTYPE + REPLICATES ---------------------------------------------
# pheno_file = NULL reads Age and Sex directly from the ADAT columns named by
# pheno_age_col / pheno_sex_col. Set pheno_file to a CSV/TSV/XLSX to supply
# phenotype data keyed by pheno_id_col instead.
#
# Sex is recoded to Sex_F: female_codes -> 1, male_codes -> 0, missing -> NA.
#
# Replicate QC runs only if BOTH replicate columns are set (not NA). It computes
# all-pairs and mean Pearson r; it is skipped when either is NA.
config$phenotype <- list(
  pheno_file    = "Output/Data/CALERIE_proteomic_pheno.csv",
  pheno_id_col  = "Soma_Link_ID",
  pheno_age_col = "Age",
  pheno_sex_col = "Sex",

  female_codes  = c("F", "Female"),
  male_codes    = c("M", "Male"),

  replicate_subject_col = "Clinical_Link_ID",   # e.g. "SubjectID"
  replicate_time_col    = "Time_Point"    # e.g. "TimePoint"
)


# --- 3. PCA -----------------------------------------------------------------
# PCA plots and variance tables are ALWAYS generated. PCA is visual review only
# and never gates the pipeline. Subject identifiers are refused as color vars.
config$pca <- list(
  color_vars = c("PlateId", "SlideId", "Sex_F"),
  n_pcs      = 4
)


# --- 4. CLOCKS (ORGANAGE + TANAKA) -----------------------------------------
# OrganAge is required when run_organage = TRUE. If it cannot run (unsupported
# assay version, missing Python/package, or estimation failure) the pipeline
# stops and tells you to set run_organage = FALSE.
#
# output_mode = "minimal": SampleId, Age, Sex_F, Predicted_Age, Organ
# output_mode = "full"   : also yhat_lowess, AgeGap, AgeGap_zscored
#
# include_cognition = FALSE (default) drops the 12 Cognition[TISSUE] clocks;
# TRUE keeps all 25 organs.
config$organage <- list(
  run_organage      = TRUE,
  python_bin        = Sys.getenv(
    "ORGANAGE_PYTHON",
    unset = "/Users/calenryan/Library/CloudStorage/OneDrive-ColumbiaUniversityIrvingMedicalCenter/CPR/Academic/CPR_personal_project_folders/Proteomics/Somascan/organage_env/bin/python"
  ),
  output_mode       = "minimal",
  include_cognition = FALSE
)

# Tanaka 76-protein clock (Tanaka et al., Aging Cell 2018). Computed from the
# KNN-imputed log2 matrix as intercept + sum(weight * log10(RFU)).
# CALERIE_Main.R sets SOMASCAN_PIPELINE_DIR so this resolves to the pipeline's
# bundled weights regardless of the project root.
config$tanaka <- list(
  run_tanaka   = TRUE,
  weights_file = file.path(
    Sys.getenv("SOMASCAN_PIPELINE_DIR", unset = "Code/pipeline"),
    "annotations", "tanaka_76_weights.csv"
  )
)
