# Olink Clock Assets — Sources, Attribution, and Provenance

This directory contains **vendored/pretrained clock assets and code** used by the Olink QC pipeline clock module. Assets are stored locally to avoid runtime dependence on upstream repositories. **No model training is performed**; clocks use pre-established weights/coefficients as provided by the original authors.

When using these clocks, cite the original publications and repositories below and comply with any applicable licenses/terms.

---

## 1. Garst ProtFI / ProtMort (ProtBiom)

- **What:** `ProtBiom` R package (prediction functions and bundled coefficient/fallback data: `ProtFIcoef_tbl`, `ProtMortcoef_tbl`, `highcor_tbl`).
- **Local path:** `code/Garst_ProtFI/ProtBiom/` (vendored package source, incl. `R/`, `data/*.rda`, `DESCRIPTION`, `LICENSE*`).
- **Upstream repository:** https://github.com/swiergarst/ProtFI (package subdir `ProtBiom`)
- **Retrieved:** 2026-11-20 from `https://codeload.github.com/swiergarst/ProtFI/tar.gz/refs/heads/master` (default branch `master`; repo metadata at retrieval indicated `pushed_at` 2026-03-12T13:33:28Z).
- **Citation:** Swier Garst et al. (ProtFI / ProtMort). doi: https://doi.org/10.1101/2025.09.19.25336152. Please also cite the ProtBiom repository.
- **License:** MIT (see `code/Garst_ProtFI/ProtBiom/LICENSE` and `LICENSE.md` as vendored).
- **Notes:** Method requires imputed data (original KNN k=5) and appropriately standardized predictors; missing proteins may be replaced via bundled strongest-correlate map (UKB cardiometabolic) per package logic.

## 2. Geominne OrganAge (organAging)

- **What:** Organ-specific proteomic aging clock coefficients and organ protein definitions (`coefficients.rds`, `organ_proteins.rds`) and local adaptation of the provided pipeline template.
- **Local paths:**
  - Model assets: `code/Geominne_OrganAging/models/coefficients.rds`, `code/Geominne_OrganAging/models/organ_proteins.rds`
  - Pipeline template/script: `code/Geominne_OrganAging/Goemmine_pipeline.R`, `code/Geominne_OrganAging/README_Goemmine_pipeline.md`
- **Upstream repository:** https://github.com/ludgergoeminne/organAging
- **Retrieved (model assets):** 2026-11-20 from
  - `https://raw.githubusercontent.com/ludgergoeminne/organAging/main/data/rds/coefficients.rds`
  - `https://raw.githubusercontent.com/ludgergoeminne/organAging/main/data/rds/organ_proteins.rds`
- **Citation:** Goeminne LJE et al. Organ-specific proteomic clocks predict age-related disease and mortality. https://github.com/ludgergoeminne/organAging
- **License/terms:** Refer to the upstream repository for license and usage terms; retain attribution when using.
- **Notes:** The upstream template fetched these assets from GitHub at runtime; the pipeline adaptation loads the vendored local copies instead. Bladder is dropped per the published model logic.

## 3. Kuo PAC (Proteomic Aging Clock)

- **What:** PAC proteomic age calculation (self-contained R function with hardcoded Gompertz parameters/coefficients for age + 128 proteins) and example data/README.
- **Local path:** `code/Kuo_PAC/pac_proteomic_age.R`, `code/Kuo_PAC/Kuo_PAC_README.md`, `code/Kuo_PAC/pac_example_data.csv`
- **Upstream/publication source:** Code and description as provided with the publication materials (local copy in this repository).
- **Citation:** Kuo CL, Chen Z, Liu P, Pilling LC, Atkins JL, Fortinsky RH, Kuchel GA, Diniz BS. Proteomic aging clock (PAC) predicts age-related outcomes in middle-aged and older adults. *Aging Cell*. 2024; e14195. doi: https://doi.org/10.1111/acel.14195. PMID: 38747160.
- **License/terms:** Refer to the original publication/materials for terms; retain attribution when using.
- **Notes:** Developed on UKB Olink Explore 3072; requires age and the specified protein predictors with matching names.

## 4. ProtPhenoAge (UKB XGBoost model)

- **What:** Pretrained UKB ProtPhenoAge XGBoost model and inference script (185 protein features; no training performed here).
- **Local paths:**
  - Model: `code/ProtPhenoAge/model/ProtPhenoAge_UKB.json`
  - Script: `code/ProtPhenoAge/script/ProtPhenoAge4UKB.py`
- **Upstream repository:** https://github.com/WangYfly-NJMU/ProtPhenoAge
- **Retrieved:** 2026-11-20 from
  - `https://raw.githubusercontent.com/WangYfly-NJMU/ProtPhenoAge/main/model/ProtPhenoAge_UKB.json`
  - `https://raw.githubusercontent.com/WangYfly-NJMU/ProtPhenoAge/main/script/ProtPhenoAge4UKB.py`
- **Citation:** Wang Y, Sun Y, Yang F, et al. ProtPhenoAge: Integrating plasma proteomics to predict Aging-Related disease Risks. *Journal of Advanced Research*. 2026. doi: https://doi.org/10.1016/j.jare.2026.05.022. Paper: https://www.sciencedirect.com/science/article/pii/S2090123226004170
- **License/terms:** Upstream states **CC BY-NC-ND 4.0** (© 2026 The Authors). Sharing permitted with attribution; commercial use and distribution of modified material are not permitted per upstream notice. Review upstream license/terms before use/redistribution.
- **Notes:** Inputs must match training preprocessing scale (within-cohort missing-value imputation, e.g. KNN k=10, and RINT per protein) with protein features aligned by symbol name.

---

**General:** This `SOURCES.md` documents provenance at time of retrieval. Verify upstream terms for your use case and retain all required attributions/citations in outputs and documentation.
