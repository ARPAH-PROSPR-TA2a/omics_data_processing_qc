# Code walkthrough

Technical notes for `Code/pipeline/`. Start with `README.md` for usage.

## Modules

| File | Responsibility |
|---|---|
| `Main.R` | Orchestrator: config → ADAT → exclusions → phenotype → annotation → QC → gate → analysis-ready → imputation → Tanaka → OrganAge → manifest |
| `config.R` | Four-chunk configuration |
| `output_paths.R` | `private_<study>` / `qc_share_<study>` tree, reset, CSV writers |
| `somascan_io.R` | `read_adat`, assay-version detection, phenotype ingest, sex recode, exclusions |
| `somascan_annotation.R` | SeqId → protein map + Entrez → ENSG → Uhlen tissue merge |
| `somascan_imputation.R` | Olink-parity KNN imputation (analysis-ready, OrganAge RFU, Tanaka); zero-fill for absent clock proteins |
| `somascan_tanaka.R` | Tanaka 76-protein clock: weight loading, SeqId mapping, scoring |
| `somascan_qc_gate.R` | Fixed thresholds, gate table, worst-offender recommendations |
| `somascan_qc_plots.R` | LOD / normalization / replicate plots, share-safe PCA plot builder |
| `somascan_outputs.R` | Analysis-ready matrix, OrganAge inputs, imputation/Tanaka writers, sanitization guard |
| `organage_run.py` | CLI shim around `CreateOrganAgeObject` (`--exclude-organ-prefix`) |
| `annotations/` | Vendored tissue, Entrez→Ensembl, and Tanaka tables + generators |
| `somascan_*_qc.R` | Existing LOD / norm / techrep / PCA modules, reused unchanged |

## Assay version

Read from `attr(adat, "Header.Meta")$HEADER$AssayVersion`, falling back to the
`Title` header and then the filename. Normalized to `v4`, `v4.1`, or `v5`.
OrganAge also accepts only those three.

## Analysis-ready matrix

- Human proteins only: `Organism == "Human" & Type == "Protein"`.
- Columns renamed from `AptName` (`seq.10000.28`) to `SeqId` (`10000-28`).
- Values: `log2(RFU)`; non-positive/non-finite RFU become `NA`.
- Rows: all non-excluded Sample rows, one per `SampleId`.
- Duplicate SeqIds (rare) are averaged with a report.
- Missing cells are KNN-imputed (`k = 10`, scaled, weighted) exactly as in the
  Olink pipeline; observed values are untouched. An all-missing protein falls
  back to median → cohort median → `0`.
- `write_raw_analysis_ready = TRUE` also writes the NA-preserving copy.

## Tanaka clock

- Weights: `annotations/tanaka_76_weights.csv` (76 terms + published intercept).
- Mapping: `SeqId.<apt>_<suffix>` → AptName → `SeqId`; `SOMAID` fallback.
  AptName wins when both resolve, because it matches the published term even
  when an aptamer's SOMAID changed between assay versions. A warning fires only
  if the two resolve to different genes.
- Input: the KNN-imputed log2 matrix, converted to log10.
- Absent required protein → `0` on the log10 scale (neutral contribution).
- No recalibration: the intercept is used as published.

## OrganAge inputs

- All `seq.*` analytes (not human-only), raw RFU, no log transform.
- Only samples with non-missing `Age` and `Sex_F`.
- Metadata restricted to `SampleId`, `Age`, `Sex_F`: `add_data()` calls
  `.dropna()` across metadata + proteins, so extra columns would drop samples.
- Non-finite or non-positive RFU cells are KNN-imputed in log2 space (`k = 10`,
  z-scored columns, inverse-distance weighted) and back-transformed to RFU;
  observed values are preserved exactly. This is the same method as the
  analysis-ready matrix.
- Analytes with **no** observed value at all cannot be imputed and are dropped
  (and reported) so `add_data()` does not drop whole samples. The per-organ
  coverage table shows whether an organ lost a required model protein.

## QC gate mechanics

Thresholds are constants at the top of `somascan_qc_gate.R`. `run_qc_checks()`
always runs every check inside `tryCatch`, builds a gate table, and sets:

- `required_pass`: all required checks passed (PCA is not required).
- `gate_enforced`: `!config$ignore_FAST_QC`.
- `overall_pass`: `required_pass` when enforced, otherwise `TRUE`.

A failed required check writes recommendations but only halts when enforced.

## Shareable/private split

- All tables destined for `qc_share_<study>` are masked and passed through
  `assert_share_safe()`, which refuses any `SubjectID` / `TimePoint` /
  configured replicate-subject column, plus subject-like names such as
  `ParticipantID` or `Donor_Id`.
- Replicate pair/group tables in the share drop subject/time columns entirely.
- PCA scores are masked and subject columns removed; PCA plots are rebuilt from
  the masked scores so ggplot objects never carry real IDs.
- The OrganAge share summary is per-organ aggregate only (no sample rows).
- Tanaka share output is the aggregate summary plus `Sample_###`-masked scores.
- The private tree keeps real IDs plus `sample_id_map.csv`.

## Adding a new study

1. Copy `config.R` or edit it in place.
2. Set `study_name`, `adat_file`, and either use ADAT Age/Sex or a `pheno_file`.
3. Set `replicate_subject_col` / `replicate_time_col` if replicate samples exist.
4. Run `Rscript Code/pipeline/Main.R Code/pipeline/config.R`.
5. On gate failure, add recommended IDs to `exclude_samples` and rerun.
