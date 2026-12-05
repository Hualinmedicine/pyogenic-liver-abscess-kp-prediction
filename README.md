# Culture-detected Klebsiella pneumoniae in pyogenic liver abscess

Run commands from the repository root with R 4.5.2. Install readxl, glmnet, pROC, lpSolve, pmsampsize, rms, Hmisc, car, ggplot2, patchwork, dplyr, readr and openxlsx. External model updating also uses Python with NumPy, pandas and openpyxl.

## Inputs and execution

Supply private Excel workbooks, first sheet, one patient per row. The candidate column names and allowed levels are listed in model/revision_bootstrap_core.R under default_bootstrap_config. Use original laboratory units, binary values 0/1 and location 1/2/3 (right/left/bilateral). Outcome kp = 1 indicates culture-detected KP. The primary development and validation workbooks contain 344 and 202 complete cases. Use a separate fresh output directory for each cohort and analysis version. Checkpoints and predictions contain participant-level information and belong outside the public repository.

    Rscript design/sample_size.R
    Rscript model/main.R development.xlsx external.xlsx results/primary
    Rscript predictors/selection.R development.xlsx results/selection
    Rscript predictors/continuous_rcs.R development.xlsx results/splines
    Rscript predictors/categorical.R development.xlsx
    Rscript sensitivity/nonlinear_terms.R development.xlsx
    Rscript figures/nomogram.R development.xlsx results/nomogram
    Rscript figures/performance.R results/primary results/figures

Each baseline script takes a workbook and prints the analysis tables. Use the corresponding complete-case workbook for development.R and external.R. For cohort_comparison.R stack both cohorts and add cohort coded 0 for development and 1 for external validation.

Use the same model entry point with the corresponding restricted workbooks for the two sensitivity analyses:

    Rscript model/main.R positive_dev.xlsx positive_ext.xlsx results/positive culture_positive
    Rscript model/main.R mono_dev.xlsx mono_ext.xlsx results/mono exclude_polymicrobial_kp

For the expanded external validation supply the full eligible workbook followed by the complete-case workbook. For the inclusion comparison, the input folder contains data202.xlsx, data43.xlsx and data245.xlsx.

    Rscript external/all_eligible.R results/primary data245.xlsx data202.xlsx results/eligible
    Rscript external/inclusion.R eligible_workbooks results/primary results/inclusion.xlsx
    python external/model_updating.py external.xlsx results/primary results/updating

## Predictor selection and interpretation

Use raw ast, alt and crea. In each bootstrap training sample, discard constant predictors and recompute Spearman correlations. At absolute rho >= 0.70 retain the first member of each ordered pair: WBC/NEU, Hb/RBC, ALT/AST, DBIL/TBIL, creatinine/BUN, SBP/DBP and CRP/PCT. Below the threshold both remain eligible. The original sample retained 33 predictors and 34 parameters because nominal abscess location requires two indicators. Use the one-standard-error penalty from ten-fold cross-validation, then refit unpenalized logistic regression and estimate the Youden cutoff within the training sample.

The original linear analysis selects disease duration, CRP, previous abdominal surgery and cholecystitis at lambda = 0.07050418. The spline sensitivity analysis adds nonlinear terms for ALT and creatinine and tunes its own penalty using the same folds. On the study workbook it selects age as well as the four primary predictors at lambda = 0.05853381. Neither ALT nor creatinine is selected.

The primary bootstrap uses 1,000 outer resamples. Read final estimates from evaluable_model_inner_refit/performance_with_95CI.csv and evaluability counts from outer_inclusion.csv in that directory. The revised raw-scale workflow requires fresh validation results. Archived counts and confidence intervals computed with a different design matrix should be checked before publication.
