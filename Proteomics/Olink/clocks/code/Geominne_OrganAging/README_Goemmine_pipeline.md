# Proteomic Organ-Aging Clock Pipeline (Template)

A reusable R pipeline that scores samples with the proteomic organ-aging clocks
from Goeminne et al. (["organAging"](https://github.com/ludgergoeminne/organAging))
and produces per-organ biological-age predictions in log-hazard units and in
years (via Gompertz law).

This is a template — it reads all inputs from a folder you point it at, uses
only open-source R packages, and contains no code specific to any particular
data-access system.

## What it does

For each trial you configure it:
1. Reads the proteomics measurements + metadata from a folder.
2. Optionally renames Olink `OID*` columns to Assay names using an analyte
   metadata table.
3. Resolves each subject's chronological `AGE` — either taken directly from
   a pre-computed column in the metadata, or computed from a birth date and
   sample collection date.
4. Reports how many proteins in the dataset overlap with each individual
   organ clock (per generation), so you can see coverage before scoring.
5. Scores each sample against every organ clock (gen1 and gen2) from the
   organAging release.
6. Converts gen2 log-hazard predictions to years using Gompertz law.
7. Writes an `.rds` bundle with `gen1`, `gen2`, `gen2_years`, `metadata`,
   and `coverage`.

## Inputs

Point `data_dir` at a folder containing:

| File                | Purpose                                                            |
|---------------------|--------------------------------------------------------------------|
| `measurements.*`    | Wide table: `SUBJID` + one column per protein `Assay`.             |
| `metadata.*`        | `SUBJID` + either `AGE`, or a birth date + sample collection date. |
| `analyte_meta.*`    | *(optional)* `ANALYTEID, Assay` — for OlinkID -> Assay renaming.   |

Formats auto-detected from extension: `.parquet`, `.csv`, `.tsv`, `.rds`,
`.sas7bdat`.

## Configuration

Edit `trial_configs` at the top of `calc_parp_template.R`. Each entry looks like:

```r
EXAMPLE_TRIAL = list(
  data_dir              = "data/example_trial",
  measurements_file     = "measurements.parquet",
  metadata_file         = "metadata.parquet",
  analyte_meta_file     = "analyte_meta.parquet",   # or NULL
  output_dir            = "results/example_trial",
  output_filename       = "predicted_ages.rds",

  # Age: either use a pre-computed column, or compute from two dates.
  age_source            = "dates",                  # "dates" or "column"
  age_col               = "AGE",                    # when age_source = "column"
  birth_date_col        = "BRTHDTC",                # when age_source = "dates"
  sample_date_col       = "ADT",                    # when age_source = "dates"
  date_format           = "ymd",                    # "ymd" or "dmy_adt"

  rename_olinkid_to_assay = FALSE
)
```

Add more list entries for additional trials — the script loops over all of them.

## Running

```r
source("calc_parp_template.R")
```

Requires: `tidyverse`, `arrow`, and optionally `haven` (for `.sas7bdat`).

## Outputs

For each trial, `<output_dir>/<output_filename>` is a list with:

- `gen1`, `gen2`: each a list of `predicted` (organ -> numeric vector) and
  `residual` (organ -> numeric vector, residuals of `lm(predicted ~ AGE)`).
- `gen2_years`: gen2 predictions converted to years via Gompertz law.
- `metadata`: `SUBJID` and computed `AGE` for the samples that were scored.
- `coverage`: a list with `gen1` and `gen2` tibbles reporting, per organ,
  the number of clock proteins (`n_clock`), how many were found in the
  dataset (`n_found`), how many were missing (`n_missing`), the percentage
  found (`pct_found`), and the list of missing protein names.

The console also prints a per-organ coverage summary during each run.

## Reference

Goeminne LJE et al. Organ-specific proteomic clocks predict age-related disease
and mortality. https://github.com/ludgergoeminne/organAging
