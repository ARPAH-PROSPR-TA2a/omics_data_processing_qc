# CALERIE SomaScan

Study-level runner and configuration for the CALERIE SomaScan QC + OrganAge
run. The pipeline itself is shared and lives in `../SomaScan/`.

## Run

From the CALERIE project root (the folder containing `Output/`):

```bash
Rscript <path-to-repo>/Proteomics/CALERIE/CALERIE_Main.R
```

Or pass the project root explicitly:

```bash
Rscript <path-to-repo>/Proteomics/CALERIE/CALERIE_Main.R /path/to/CALERIE/ARPAH
```

`CALERIE_PROJECT_ROOT` can also be set in the environment instead of passing an
argument.

## Files

- `CALERIE_Main.R` - thin runner; calls `../SomaScan/Main.R` with the CALERIE config.
- `config_CALERIE.R` - CALERIE settings (ADAT, phenotype, PCA, OrganAge, Tanaka),
  in the same four chunks as every study config.

## Outputs

Written under the project root:

- `Output/private_CALERIE/` - subject-level data; do not share.
- `Output/qc_share_CALERIE/` - shareable QC tree; no subject-level data.

Environment overrides:

- `ORGANAGE_PYTHON` - path to the OrganAge Python interpreter.
- `SOMASCAN_PIPELINE_DIR` - set automatically by `CALERIE_Main.R` so bundled
  inputs such as the Tanaka weights resolve from the shared pipeline.
