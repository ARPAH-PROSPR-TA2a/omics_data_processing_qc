# SomaScan QC + OrganAge pipeline

One config-driven pipeline that:

1. reads a SomaScan `.adat` plus phenotype data,
2. runs QC (LOD, normalization, technical replicates, PCA),
3. on pass, writes an analysis-ready human-only log2 matrix (samples × SeqId),
   KNN-imputed to match the Olink pipeline,
4. writes a SeqId → protein annotation map with organ-of-origin,
5. computes the Tanaka 76-protein clock, and
6. runs OrganAge from a pinned Python environment.

## Quick start

Run from the project root:

```bash
Rscript Code/pipeline/Main.R Code/pipeline/config.R
```

By default `config.R` points at `Data/example_data_v4.1_plasma.adat`.
Set `config$adat_file` to the ANML-normalized (`.anmlSMP`) ADAT; OrganAge reads
its raw ANML-normalized RFU values directly.

## Configuration (four chunks)

| Chunk | What it controls |
|---|---|
| 1. Data loading | `study_name`, `output_root`, `adat_file`, `ignore_FAST_QC`, sample columns, exclusions, `write_raw_analysis_ready` |
| 2. Phenotype + replicates | phenotype source/columns, sex recoding, replicate subject/time columns |
| 3. PCA | color variables and number of PCs reported |
| 4. Clocks (OrganAge + Tanaka) | whether to run each clock, Python path, OrganAge output mode, Cognition clocks |

QC thresholds are fixed in `somascan_qc_gate.R` and are not configurable:

- LOD: SNR > 2; ≥80% of proteins above LOD per sample; ≥80% of samples pass.
- Normalization: all three `NormScale_*` within 0.4–2.5 for ≥95% of samples.
- Technical replicates: all replicate-pair Pearson r ≥ 0.95.
- PCA: visual review only, never gates.

### `ignore_FAST_QC`

- `FALSE` (default): every required check is enforced; failure stops before the
  analysis-ready matrix and OrganAge.
- `TRUE`: every check still runs and is written, but nothing halts. Gate results
  are labelled report-only.

PCA plots are always generated, in both modes.

### Replicate QC

Runs only when both `replicate_subject_col` and `replicate_time_col` are set.
It always reports both all-pairs and mean Pearson r. If either is `NA`, the
replicate chunk is skipped and recorded as `NOT_APPLICABLE`.

Both names are columns of the **phenotype file** (or of the ADAT when
`pheno_file = NULL`). When a phenotype file is used, its values are attached by
`SampleId` and take precedence over any same-named ADAT column, so the phenotype
names/values dictate replicate grouping.

### Sex recoding

`female_codes` → `Sex_F = 1`, `male_codes` → `Sex_F = 0`, missing → `NA`.
Unmapped values raise an error so they can be added to config.

## Imputation

The analysis-ready matrix is KNN-imputed with the same method as the Olink
pipeline (`k = 10`, columns z-scored for distance, inverse-distance-weighted
neighbors). This fills partially missing values only; observed values are never
changed. A protein that is entirely missing is filled with its median, then the
cohort median, then `0`.

`write_raw_analysis_ready = FALSE` (default) writes only the imputed matrix.
Set it to `TRUE` to also write `…_human_log2_seqid_raw.csv` (NAs preserved).
Both stay private. The Tanaka score always uses the imputed matrix.

The OrganAge input is also rescued before it is written. OrganAge reads raw RFU
and its `add_data()` drops any row with an `NA`, so non-finite or non-positive
RFU cells are KNN-imputed (`k = 10`, log2 space, same z-scored/inverse-distance
method as above) and back-transformed to RFU. Observed RFU values are preserved
exactly. Analytes with no observed value at all cannot be imputed and are
dropped and reported; the per-organ coverage table then shows whether an organ
lost a required model protein. Per-cell details are private; the share tree gets
only the summary and the dropped-analyte list.

## Outputs

```text
Output/private_<study_name>/            # subject-level data; DO NOT SHARE
  analysis_ready/
    <study>_human_log2_seqid.csv              # KNN-imputed
    <study>_human_log2_seqid_raw.csv          # only if write_raw_analysis_ready = TRUE
    <study>_human_log2_seqid_annotation.csv
    <study>_sample_metadata.csv
  tanaka/
    <study>_tanaka_76protein_scores.csv
    <study>_tanaka_76protein_coverage.csv
    <study>_tanaka_imputation_details.csv     # only when something was imputed
  organage/
    inputs/
      <study>_organage_metadata.csv
      <study>_organage_proteins_rfu.csv        # RFU; KNN-rescued cells
    <study>_organage_results_long.csv
    <study>_organage_organ_coverage.csv
    <study>_organage_run_meta.json
    <study>_organage_run.log
  qc_details/
    lod_per_sample.csv, norm_per_sample.csv, techrep_pairs.csv,
    techrep_groups.csv, pca_scores.csv, sample_id_map.csv
    imputation_details/<study>_imputation_details.csv
    imputation_details/<study>_organage_imputation_details.csv
  qc_failure_recommendations.csv        # only when a required check fails
  run_manifest.txt

Output/qc_share_<study_name>/           # NO subject-level data
  qc_core/                              # aggregate + masked per-sample tables
    lod_per_analyte.csv/.rds            # per-analyte LOD: SeqId, AptName, LOD
  qc_plots/                             # LOD, norm, techrep, PCA plots
  protein_metadata/
    <study>_analyte_annotation.csv
    <study>_analyte_annotation_coverage.csv
  imputation_info/                      # summary, protein list, report
  tanaka_info/                          # summary + masked per-sample scores
  organage_info/                        # ID-free aggregate OrganAge summary
  <study>_run_manifest.txt
```

The shareable tree drops `SubjectID` / `TimePoint` and masks sample labels as
`Sample_001…`. The only link back to real IDs is the private `sample_id_map.csv`.
The pipeline refuses to write a shareable table that still contains a subject
identifier, including subject-like names such as `ParticipantID` or `Donor_Id`.

## Annotation map

One row per analyte:

`SeqId, AptName, Target, TargetFullName, EntrezGeneID, EntrezGeneSymbol, UniProt,
SomaId, Organism, Type, Dilution, ENSG_ID, Uhlen_description, Uhlen_display_name,
enriched_tissue, tissue_annotation_status`

`enriched_tissue` is the tissue where the protein's mRNA is expressed at least
5× other tissues (Uhlen S2). Human proteins are mapped Entrez → ENSG → Uhlen;
the rest stay `NA` with an explicit status (`not_tissue_enriched`,
`no_ensg_mapping`, `non_human`).

Vendored inputs live in `Code/pipeline/annotations/`. Regenerate them with:

```bash
Rscript Code/pipeline/annotations/build_annotation_inputs.R
Rscript Code/pipeline/annotations/build_tanaka_weights.R
```

## Tanaka 76-protein clock

`Tanaka et al., Aging Cell 2018` (Table S4), vendored as
`annotations/tanaka_76_weights.csv`.

```text
Predicted_Age = intercept + Σ(weight × log10(RFU))
AgeGap        = Predicted_Age − Age
```

- Values come from the KNN-imputed log2 matrix, converted with
  `log10 = log2 / log2(10)`.
- Protein identifiers map by `SeqId.<apt>_<suffix>` → AptName → `SeqId`, with a
  `SOMAID` fallback for aptamers renamed between assay versions (e.g. ALB).
- A required protein absent from the panel is set to `0` on the log10 scale, so
  its weighted contribution is exactly `0` (reported in the coverage table).
- The published intercept is used as-is (no recalibration). Absolute scores are
  assay/cohort-dependent; the manifest and summary report the observed offset.
- `run_tanaka = FALSE` skips the clock. It stops only if none of the 76 terms
  map to the ADAT.
- Private: per-sample scores and coverage. Share: aggregate summary plus
  `Sample_###`-masked scores.

## OrganAge

- Input: all analytes, raw ANML-normalized RFU (not log2), samples × SeqId.
- Metadata passed to the package: only `SampleId`, `Age`, `Sex_F`.
- The manifest records whether ReportConfig contains an `anmlSMP` step; the
  pipeline warns (but does not stop) if the ADAT does not look ANML-normalized.
- Default output (`output_mode = "minimal"`):
  `SampleId, Age, Sex_F, Predicted_Age, Organ`.
- `output_mode = "full"` adds `yhat_lowess, AgeGap, AgeGap_zscored`.
- `include_cognition = FALSE` (default) drops the 12 `Cognition*` clocks, leaving
  13 organs. Set it to `TRUE` to keep all 25.
- Supported assay versions: `v4`, `v4.1`, `v5`.
- If OrganAge cannot run when `run_organage = TRUE`, the pipeline stops and
  tells you to set `config$organage$run_organage = FALSE`.

Python environment: see `requirements-organage.txt`.

## QC failure workflow

On failure the pipeline stops (unless `ignore_FAST_QC = TRUE`) and writes
`private_<study>/qc_failure_recommendations.csv` with the minimum worst
offenders to exclude. Add those IDs to `config$exclude_samples` (or a file via
`exclude_samples_file`) and rerun.
