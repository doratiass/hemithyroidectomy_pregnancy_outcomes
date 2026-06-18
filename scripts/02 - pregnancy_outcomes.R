# ============================================================================ #
# Script: 02 - pregnancy_outcomes.R
# Purpose: Build matched pregnancy outcomes cohorts after hemithyroidectomy,
#          estimate gestational hypothyroidism and pregnancy outcome models, and
#          generate manuscript tables/figures.
# Inputs: data/raw_data.rds; helper functions from scripts/00 - funcs.R.
# Outputs: export/table_1.html, export/table_2.html, model summaries, and forest
#          plot objects displayed in the R session.
# Notes: The raw CSV import and raw_data.rds creation code is retained as a
#        commented reproducibility pathway; the active workflow reads
#        data/raw_data.rds.
# ============================================================================ #

library(tidyverse)
library(ggsurvfit)
library(gtsummary)
library(MatchIt)
library(geepack)

source("scripts/00 - funcs.R")

# ============================================================================ #
# Data Loading -----------------------------------------------------------------
# ============================================================================ #

raw_data <- clean_cohort(
  bind_rows(
    read_csv("data/cohort_first.csv", show_col_types = FALSE) %>%
      mutate(`preg-gct last value` = as.numeric(`preg-gct last value`)),
    read_csv("data/cohort_last.csv", show_col_types = FALSE) %>%
      mutate(`preg-gct last value` = as.numeric(`preg-gct last value`))
  )
)

# ============================================================================ #
# Create Analysis Cohorts ------------------------------------------------------
# ============================================================================ #

df <- create_cohort(raw_data)
tv_df <- create_cohort(raw_data, long = TRUE)

# ============================================================================ #
# Matching ---------------------------------------------------------------------
# ============================================================================ #

ps_matched <- matchit(
  group ~ dmg_country_of_birth +
    dmg_district +
    dmg_periphery +
    dmg_ses +
    med_celiac +
    med_lupus +
    med_ra +
    med_cvd +
    preg_age +
    preg_year +
    preg_counter +
    preg_prev_abortion,
  data = df,
  ratio = 5,
  method = "nearest",
  distance = "glm",
  exact = ~ preg_counter + dmg_periphery,
  caliper = c(0.5, preg_year = 1, preg_age = 2),
  std.caliper = c(TRUE, FALSE, FALSE)
)

(match_sum <- summary(ps_matched))
plot(match_sum)

matched_df <- match.data(ps_matched, drop.unmatched = TRUE)

matched_df %>%
  group_by(group) %>%
  summarise(n = n(), id = length(unique(id)))

tv_df_matched <- tv_df %>%
  filter(tv_id %in% matched_df$tv_id) %>%
  left_join(matched_df %>% select(tv_id, subclass), by = "tv_id")

# ============================================================================ #
# Generate Tables --------------------------------------------------------------
# ============================================================================ #

tbl_1 <- match_tbl_1(df, matched_df)
gt::gtsave(as_gt(tbl_1), filename = paste0("export/table_1.html"))


tbl_2 <- match_tbl_2(df, matched_df)
gt::gtsave(as_gt(tbl_2), filename = paste0("export/table_2.html"))

# ============================================================================ #
# Fit Models -------------------------------------------------------------------
# ============================================================================ #

gh_model <- gee_fit(matched_df)
pb_model <- cox_fit(tv_df_matched)

forest_plot(forest_data(gh_model, pb_model))

# ---------------------------------------------------------------------------- #
## Model Comparisons -----------------------------------------------------------
# ---------------------------------------------------------------------------- #

pb_0 <- cox_fit(
  tv_df_matched,
  covs = c("group * tri_2", "cluster(id)", "strata(subclass)")
)
pb_1 <- cox_fit(
  tv_df_matched,
  covs = c("group * tri_2", "tsh_h", "cluster(id)", "strata(subclass)")
)
pb_2 <- cox_fit(
  tv_df_matched,
  covs = c("group * tri_2", "preg_thy", "cluster(id)", "strata(subclass)")
)
late_hr(pb_0)
late_hr(pb_1)
late_hr(pb_2)

AIC(pb_0, pb_1, pb_2)
BIC(pb_0, pb_1, pb_2)

# ---------------------------------------------------------------------------- #
## Time-Dependent Exposure Checks ----------------------------------------------
# ---------------------------------------------------------------------------- #

cox_tt_2 <- coxph(
  Surv(tstart, tstop, event) ~ group +
    tt(group) +
    preg_thy +
    cluster(id) +
    strata(subclass),
  weights = stb_weights,
  robust = TRUE,
  id = tv_id,
  data = tv_df_matched %>% mutate(group = ifelse(group == "Control", 0, 1)),
  tt = function(x, t, ...) x * ns(t, df = 2)
)
summary(cox_tt_2)
cox_tt_3 <- coxph(
  Surv(tstart, tstop, event) ~ group +
    tt(group) +
    preg_thy +
    cluster(id) +
    strata(subclass),
  weights = stb_weights,
  robust = TRUE,
  id = tv_id,
  data = tv_df_matched %>% mutate(group = ifelse(group == "Control", 0, 1)),
  tt = function(x, t, ...) x * ns(t, df = 3)
)
summary(cox_tt_3)
cox_tt_4 <- coxph(
  Surv(tstart, tstop, event) ~ group +
    tt(group) +
    preg_thy +
    cluster(id) +
    strata(subclass),
  weights = stb_weights,
  robust = TRUE,
  id = tv_id,
  data = tv_df_matched %>% mutate(group = ifelse(group == "Control", 0, 1)),
  tt = function(x, t, ...) x * ns(t, df = 4)
)
summary(cox_tt_4)
AIC(cox_tt_2, cox_tt_3, cox_tt_4)
BIC(cox_tt_2, cox_tt_3, cox_tt_4)

plot_spline_hr(tv_df_matched, cox_tt_2, 2)
plot_spline_hr(tv_df_matched, cox_tt_3, 3)
plot_spline_hr(tv_df_matched, cox_tt_4, 4)
