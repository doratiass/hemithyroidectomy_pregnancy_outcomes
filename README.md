# Pregnancy Outcomes After Partial Thyroidectomy / Hemithyroidectomy

## Overview

This repository implements R analysis workflows for related biomedical research projects examining pregnancy after partial thyroidectomy / hemithyroidectomy.

Based on the available scripts, the project includes code related to:

- Thyroid function surveillance during pregnancy after partial thyroidectomy.
- Gestational hypothyroidism and pregnancy outcomes following hemithyroidectomy.

The scripts prepare pregnancy cohort data, define thyroid function and pregnancy-related variables, apply study-specific exclusion criteria, generate descriptive tables and figures, perform matching, and fit statistical models for the pregnancy outcomes analysis.

## My Role

The code reflects data science and statistical programming work for data processing, cohort construction, code organization, computational analysis, modeling, table/figure generation, and project documentation.

## Repository Structure

- `scripts/00 - funcs.R`: Current helper file used by the active workflows. It includes the pregnancy outcomes helper functions and consolidated legacy surveillance helpers.
- `scripts/00 - funcs_old.R`: Older helper file retained for reference. After consolidation, the current scripts should no longer need to source this file.
- `scripts/01 - pregnancy surv.R`: Thyroid function surveillance workflow. It reads the older joint cohort CSV, creates the surveillance cohort, and generates descriptive tables and TSH/FT4 surveillance figures.
- `scripts/02 - pregnancy_outcomes.R`: Main pregnancy outcomes workflow. It reads `data/raw_data.rds`, creates analysis cohorts, performs matching, creates tables, and fits GEE/Cox models.
- `scripts/03 - preg_outcomes_revision.R`: Revision and sensitivity analyses for the pregnancy outcomes study, including thyroid cancer, TPO, and repeated pregnancy analyses.
- `figs/`: Figure files already present in the repository.
- `admin/`: Manuscript, table, figure, presentation, and revision materials.

## Data

The analysis depends on local data files that are referenced by the scripts but are not included in this repository snapshot.

Referenced inputs include:

- `data/old/cohort_joint.csv`
- `data/raw_data.rds`
- Commented raw CSV import paths: `data/cohort_first.csv` and `data/cohort_last.csv`

The code uses pregnancy registry-style variables, demographic covariates, thyroid function tests, thyroid medication variables, autoimmune/medical history variables, date variables, gestational timing variables, exposure indicators for hemithyroidectomy / partial thyroidectomy, and pregnancy outcome variables.

No sensitive row-level data are included in this README.

## Analysis Workflow

Based on the scripts, the workflow appears to include:

- Loading required R packages and helper functions.
- Cleaning variable names and preparing cohort variables.
- Deriving pregnancy timing, thyroid testing, thyroid medication, thyroid antibody, FT4, and TSH indicators.
- Defining hemithyroidectomy / control exposure groups.
- Applying manuscript-specific exclusion criteria.
- Creating descriptive summary tables.
- Creating thyroid surveillance figures by pregnancy year.
- Performing propensity score matching for the pregnancy outcomes analysis.
- Creating inverse probability / censoring weights for observed TSH testing.
- Fitting GEE models for gestational hypothyroidism.
- Fitting Cox models for time-varying pregnancy outcomes.
- Running sensitivity and revision analyses.

## How to Run

The scripts appear designed to be run from the repository root, with paths such as `scripts/00 - funcs.R`, `data/raw_data.rds`, and `export/table_1.html`.

Required packages used across the scripts include:

`tidyverse`, `survival`, `splines`, `gtsummary`, `ggsurvfit`, `MatchIt`, `WeightIt`, `geepack`, `forestploter`, `grid`, `lme4`, `lmerTest`, `patchwork`, `ggalluvial`, `scales`, `janitor`, `broom`, `rstatix`, and `gt`.

Most likely execution order:

```r
source("scripts/00 - funcs.R")
source("scripts/01 - pregnancy surv.R")
source("scripts/02 - pregnancy_outcomes.R")
source("scripts/03 - preg_outcomes_revision.R")
```

`03 - preg_outcomes_revision.R` appears to depend on objects created by `02 - pregnancy_outcomes.R`, including `matched_df`, `tv_df_matched`, and `pb_model`, so it should be run after script 02 in the same R session unless those objects are loaded another way.

## Outputs

The scripts write or generate:

- HTML tables in `export/`, including `table_1.html` and `table_2.html`.
- PDF surveillance figures in `export/`, including `graph_1_bw.pdf` and supplementary graph files.
- R model objects and plots displayed in the R session.
- Commented code paths for saving processed cohort objects such as `data/raw_data.rds` and `data/cohorts.RData`.

The `export/` directory may need to be created locally before running scripts that save tables or figures.

## Reproducibility Notes

- No random seed is set in the main scripts. Matching uses `MatchIt::matchit()` with nearest-neighbor matching; reproducibility should be checked if any stochastic settings are introduced.
- The analysis depends on private local data files with specific variable names and date formats.
- Several paths are hard-coded relative to the repository root.
- `03 - preg_outcomes_revision.R` appears to require objects created by `02 - pregnancy_outcomes.R`.
- `03 - preg_outcomes_revision.R` contains a call to `fit_models()`, but that helper is not defined in the current helper files.
- `01 - pregnancy surv.R` includes exploratory FT4 code that references `cohort_2017`; that object is only created if the commented cohort creation call is restored with `object_name = "cohort_2017"`.
- `00 - funcs_old.R` is retained as a reference file but is no longer required by the current workflow after helper consolidation into `00 - funcs.R`.

## Limitations

This README describes the computational workflow and should not be interpreted as a scientific conclusion. The analysis depends on the structure, completeness, and validity of the underlying data. Manuscript-specific exposure definitions, outcome definitions, exclusion criteria, and modeling assumptions should be confirmed with the PI, domain experts, and final study protocol before reuse.

The repository contains scripts from two related manuscripts. They should not be interpreted as one unified analysis unless the specific manuscript context and workflow are confirmed.

## Contact / Citation

Related publications/manuscripts:

- Allon R, Atias D, Ben-Basat N, Melamed G, Saciuk Y, Patalon T. Thyroid Function Testing During Pregnancy After Partial Thyroidectomy Versus the General Population: A Nationwide Retrospective Cohort. *Endocrine Practice*. 2025.
- Atias D, Allon R, Ben-Basat N, Kovo M, Melamed G, Saciuk Y, Patalon T. Gestational Hypothyroidism and Pregnancy Outcomes Following Hemithyroidectomy: A Nationwide Matched Cohort Study. *The Journal of Clinical Endocrinology & Metabolism*. 2026; dgag235.

For project-specific questions, add the appropriate project contact or repository maintainer here.
