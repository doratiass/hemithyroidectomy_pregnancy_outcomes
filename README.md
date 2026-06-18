# Pregnancy Outcomes After Hemithyroidectomy

## Overview

This repository implements R analysis workflows for related biomedical research projects examining pregnancy after hemithyroidectomy.

- Thyroid function surveillance during pregnancy after partial thyroidectomy.
- Gestational hypothyroidism and pregnancy outcomes following hemithyroidectomy.

## Repository Structure

- `scripts/00 - funcs.R`: Current helper file used by the active workflows. It includes the pregnancy outcomes helper functions and consolidated legacy surveillance helpers.
- `scripts/01 - pregnancy surv.R`: Thyroid function surveillance workflow. It reads the cohort CSV, creates the surveillance cohort, and generates descriptive tables and TSH/FT4 surveillance figures.
- `scripts/02 - pregnancy_outcomes.R`: Main pregnancy outcomes workflow. It reads `raw_data`, creates analysis cohorts, performs matching, creates tables, and fits GEE/Cox models.
- `scripts/03 - preg_outcomes_revision.R`: Revision and sensitivity analyses for the pregnancy outcomes study, including thyroid cancer, TPO, and repeated pregnancy analyses.
- `figs/`: Figure files already present in the repository.

## Data

The analysis depends on local data files that are referenced by the scripts but are not included in this repository snapshot.

The code uses pregnancy registry-style variables, demographic covariates, thyroid function tests, thyroid medication variables, autoimmune/medical history variables, date variables, gestational timing variables, exposure indicators for hemithyroidectomy / partial thyroidectomy, and pregnancy outcome variables.

## Analysis Workflow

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

## Limitations

This README describes the computational workflow and should not be interpreted as a scientific conclusion. The analysis depends on the structure, completeness, and validity of the underlying data. Manuscript-specific exposure definitions, outcome definitions, exclusion criteria, and modeling assumptions should be confirmed with the PI, domain experts, and final study protocol before reuse.

The repository contains scripts from two related manuscripts. They should not be interpreted as one unified analysis unless the specific manuscript context and workflow are confirmed.

## Contact / Citation

Related publications/manuscripts:

- Allon R, Atias D, Ben-Basat N, Melamed G, Saciuk Y, Patalon T. Thyroid Function Testing During Pregnancy After Partial Thyroidectomy Versus the General Population: A Nationwide Retrospective Cohort. *Endocrine Practice*. 2025.
- Atias D, Allon R, Ben-Basat N, Kovo M, Melamed G, Saciuk Y, Patalon T. Gestational Hypothyroidism and Pregnancy Outcomes Following Hemithyroidectomy: A Nationwide Matched Cohort Study. *The Journal of Clinical Endocrinology & Metabolism*. 2026; dgag235.

For project-specific questions, add the appropriate project contact or repository maintainer here.
