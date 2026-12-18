# eGDR and Elevated PTH in NHANES — Analysis Code

This repository contains the core analysis code for the manuscript:

**Estimated Glucose Disposal Rate and Elevated Parathyroid Hormone in US Adults: Association, Mediation by 25-Hydroxyvitamin D and Uric Acid, Mortality Risk, and Temporally Validated Prediction in NHANES, With External Validation in a Chinese Hospital Cohort**

## Environment

- R 4.5.2 (tested versions: `survey` 4.5, `survival` 3.8.3, `rms` 8.2.1, `glmnet` 5.2, `ranger` 0.18.0, `xgboost` 3.2.1.1, `mice` 3.19.0, `mediation` 4.5.1, `ggplot2` 4.0.4, `patchwork` 1.3.2, `pROC` 1.19.1, `dplyr` 1.2.1)
- Python 3.x (pandas, numpy) for NHANES XPT download/merge utilities

## Data

- NHANES 2003–2006 laboratory, examination, questionnaire, and prescription-medication files and the NCHS 2019 Linked Mortality Files are publicly available from the CDC/NCHS website (https://www.cdc.gov/nchs/nhanes/ and https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/).
- The Chinese hospital cohort data are not publicly available because of institutional privacy regulations.

## Pipeline overview

All scripts reside at the repository root (GitHub web upload flattens folders).

| Script | Purpose |
|---|---|
| `scripts/s00_download.py` | Download NHANES XPT files (discovery cycles 2003–2006) |
| `s01_merge_clean.R` | Merge modules; derive eGDR (Williams formula), eGFR (CKD-EPI 2021), outcomes; exclusions |
| `s02_assoc.R` | Primary survey-weighted logistic models (eGDR → elevated PTH), tertiles, RCS |
| `s03_mort.R` | Survey-weighted Cox models for all-cause and cardiovascular mortality |
| `s04_mediation.R`, `s04c_med2_vitd.R` | Counterfactual mediation via 25(OH)D (bootstrap) |
| `s07_ml.R` | Prediction models (logistic, LASSO, random forest, XGBoost) with temporal validation |
| `s08_shap_dca.R` | SHAP feature importance and decision-curve analysis |
| `s23_model_restructure.R` | Final adjustment sets (NEW M3) for association and mortality |
| `s28_download_ext.py`, `s28_external_validation.R` | NHANES 1999–2018 external cohort build and mortality external validation |
| `s33_joint_mediation.R` | Joint two-mediator model (25(OH)D + uric acid) |
| `s35_composite_figs.R` | Composite figures (Figure 2 A/B, Figure 4 A–D) |
| `s37_china_build.py` | Chinese hospital cohort assembly and unit harmonization |
| `s38_china_validate.R` | Locked-model external validation in the Chinese cohort |
| `s40_evalues.R` | E-values for unmeasured confounding (VanderWeele & Ding 2017) |
| `s39_china_preds.R` | Export locked-model predicted probabilities for the Chinese cohort |
| `s41_china_upgrade.R`, `s41b_mice_diag.R`, `s41c_ipw.R` | Chinese-cohort replication upgrade: protocol-based covariate set, designated continuous outcome, prevalence-matched cut point, MICE diagnostics, inverse-probability weighting |
| `s41d_figS1_render.R`, `s42_china_baseline_dca.R`, `s42d_figS2_recal.R` | Supplementary Figure 1 (eGDR distributions), Supplementary Table S1 statistics, and Supplementary Figure 2 (Chinese-cohort decision-curve and calibration analyses) |

## Reproduction notes

- Suggested run order follows the script numbering: s00 → s01 → s02 → s03 → s04 (+s04c) → s07 → s08 → s23 → s28 → s33 → s35 → s37 → s38 → s39 → s40 → s41 (+s41b/c/d) → s42 (+s42c/d). Discovery-cohort scripts (s00–s35, s40) require only public NHANES data; Chinese-cohort scripts (s37–s42) require the institutional dataset, which is not publicly available.
- File paths inside the scripts reflect the authors' local environment and must be adjusted before rerunning.
- Outputs (estimates, figures) referenced in the manuscript are reproduced by the scripts above; intermediate iteration scripts used during development are omitted for clarity.

## License

MIT License (see `LICENSE`).

## Contact

Corresponding author: Hao Yu (yuhao198005@sina.com); Yu Bao (kazuobaoyu@126.com).
