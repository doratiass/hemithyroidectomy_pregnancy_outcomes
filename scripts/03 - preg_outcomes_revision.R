# ============================================================================ #
# Script: 03 - preg_outcomes_revision.R
# Purpose: Run revision and sensitivity analyses for the hemithyroidectomy
#          pregnancy outcomes study, including thyroid cancer, TPO, and repeated
#          pregnancy analyses.
# Inputs: data/raw_data.rds; objects from 02 - pregnancy_outcomes.R
#         (matched_df, tv_df_matched, pb_model); helpers from scripts/00 - funcs.R.
# Outputs: Revision plots/model summaries displayed in the R session.
# Notes: This script appears to be intended to run after
#        02 - pregnancy_outcomes.R in the same R session because it reuses
#        matched_df, tv_df_matched, and pb_model.
# ============================================================================ #

library(tidyverse)
library(scales)
library(forestploter)
library(grid)
library(geepack)
library(ggalluvial)
source("scripts/00 - funcs.R")

# ============================================================================ #
# Data Loading -----------------------------------------------------------------
# ============================================================================ #

raw_data <- readRDS("data/raw_data.rds")

# ============================================================================ #
# Generate Figures -------------------------------------------------------------
# ============================================================================ #

# ---------------------------------------------------------------------------- #
## TSH and LT4 Timing Histogram -------------------------------------------------
# ---------------------------------------------------------------------------- #

preg_tsh_time <- matched_df %>%
  select(id, preg_counter, matches("^preg_.*_time$")) %>%
  pivot_longer(
    cols = matches("preg_.*_time"),
    names_to = c("test", ".value"),
    names_pattern = "preg_(.*)_(time)"
  ) %>% 
  mutate(test = case_when(
    str_detect(test, "tsh") ~ "tsh",
    str_detect(test, "thyroid_med") ~ "thyroid_med",
    TRUE ~ test)) %>%
  filter(!is.na(time)) %>%
  group_by(id, preg_counter, test) %>%
  slice_min(time) %>%
  ungroup()

preg_tsh_time %>%
  mutate(
    test = factor(recode(
      test,
      "thyroid_med" = "Thyroid medication",
      "tsh" = "TSH measurement"
    ),
    levels = c("TSH measurement", "Thyroid medication")
    )) %>%
  ggplot(aes(x = time, fill = test)) +
  geom_histogram(
    aes(y = after_stat(count/sum(count))),
    binwidth = 1,
    boundary = 0,
    closed = "left") + 
  scale_x_continuous(
    breaks = seq(0,42, by = 6)
  ) + 
  scale_y_continuous(
    labels = percent_format(accuracy = .1)
  ) + 
  scale_fill_manual(
    values = c(
      "Thyroid medication" = "#E07A2F",
      "TSH measurement" = "#2F6DAE"
    ),
    name = NULL
  ) +
  labs(
    x = "Gestational age (weeks)",
    y = "Proportion of observation"
  ) +
  facet_wrap(test~., nrow = 2, scales = "free_y") +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

# ============================================================================ #
# Sensitivity Analyses ---------------------------------------------------------
# ============================================================================ #

# ---------------------------------------------------------------------------- #
## Thyroid Cancer --------------------------------------------------------------
# ---------------------------------------------------------------------------- #

df_thy_ca <- create_cohort(raw_data, thy_ca = TRUE)
tv_df_thy_ca <- create_cohort(raw_data, thy_ca = TRUE, long = TRUE)

ps_matched_thy_ca <- matchit(group ~ dmg_country_of_birth + dmg_district + dmg_periphery + dmg_ses + 
                        med_celiac + med_lupus + med_ra + med_cvd + 
                        preg_age + preg_year + preg_counter + preg_prev_abortion,
                      data = df_thy_ca,
                      ratio = 5,
                      method = "nearest",
                      distance = "glm",
                      exact = ~ preg_counter + dmg_periphery,
                      caliper = c(1, preg_year = 1, preg_age = 3),
                      std.caliper = c(TRUE, FALSE, FALSE))

(match_sum_thy_ca <- summary(ps_matched_thy_ca))
plot(match_sum_thy_ca)

matched_df_thy_ca <- match.data(ps_matched_thy_ca, drop.unmatched = TRUE)

tv_df_matched_thy_ca <- tv_df_thy_ca %>%
  filter(tv_id %in% matched_df_thy_ca$tv_id) %>%
  left_join(matched_df_thy_ca %>% select(tv_id, subclass), by = "tv_id")

gh_model_thy_ca <- gee_fit(matched_df_thy_ca)
pb_model_thy_ca <- cox_fit(tv_df_matched_thy_ca)

forest_plot(forest_data(gh_model_thy_ca, pb_model_thy_ca))

# ---------------------------------------------------------------------------- #
## TPO -------------------------------------------------------------------------
# ---------------------------------------------------------------------------- #

### Create cohorts ----
df_tpo <- create_cohort(raw_data, tpo = TRUE)
tv_df_tpo <- create_cohort(raw_data, tpo = TRUE, long = TRUE)

### Inspect TPO rates ----
raw_data %>% 
  select("group", "ex_any_t4", "ex_low_t4", "ex_any_t3", "ex_low_t3", 
         "ex_any_tpo", "ex_high_tpo", "ex_any_tsh", "ex_high_tsh") %>%
  mutate(group = factor(ifelse(group == "Hemithyroidectomy", "Pregnancies after hemi-thyroidectomy", "General population pregnancies"))) %>%
  droplevels() %>%
  tbl_summary(by = group,
              digits = everything() ~ 1,
              missing = "no")

raw_data %>%
  group_by(group) %>%
  summarise(n = sum(ex_any_tpo, na.rm = TRUE),
            h = sum(ex_high_tpo, na.rm = TRUE),
            t = n()) %>%
  mutate(n_t = n/t,
         p_h = h/n)

raw_data %>%
  group_by(group, ex_high_tpo) %>%
  summarise(n = sum(outcome, na.rm = TRUE)) %>%
  group_by(group) %>%
  mutate(p = n/sum(n))

### Match & Analyse ----
ps_matched_tpo <- matchit(group ~ dmg_country_of_birth + dmg_district + dmg_periphery + dmg_ses + 
                               med_celiac + med_lupus + med_ra + med_cvd + 
                               preg_age + preg_year + preg_counter + preg_prev_abortion,
                             data = df_tpo,
                             ratio = 5,
                             method = "nearest",
                             distance = "glm",
                             exact = ~ preg_counter + dmg_periphery,
                          caliper = c(0.5, preg_year = 1, preg_age = 2),
                             std.caliper = c(TRUE, FALSE, FALSE))

(match_sum_tpo <- summary(ps_matched_tpo))
plot(match_sum_tpo)

matched_df_tpo <- match.data(ps_matched_tpo, drop.unmatched = TRUE)

tv_df_matched_tpo <- tv_df_tpo %>%
  filter(tv_id %in% matched_df_tpo$tv_id) %>%
  left_join(matched_df_tpo %>% select(tv_id, subclass), by = "tv_id")

gh_model_tpo <- gee_fit(matched_df_tpo)
pb_model_tpo <- cox_fit(tv_df_matched_tpo)

forest_plot(forest_data(gh_model_tpo, pb_model_tpo))

# ---------------------------------------------------------------------------- #
## Repeat Pregnancies ----------------------------------------------------------
# ---------------------------------------------------------------------------- #

df_rep <- apply_repeat_rules(raw_data)

### Descriptive analysis ---- 
df_rep %>%
  select(id, preg_n, preg_tsh_any, 
         preg_tsh_T1_status, preg_tsh_T2_status, preg_tsh_T3_status, 
         preg_tsh_all,preg_tsh_count, outcome_hypo, outcome_birth) %>%
  filter(preg_n <= 2) %>%
  tbl_summary(
    include = -id,
    by = "preg_n"
  ) %>%
  add_p(
    test = list(
      all_continuous() ~ "paired.wilcox.test",
      all_dichotomous() ~ "mcnemar.test"
    ),
    group = id
  )

df_rep %>%
  select(id, preg_n, outcome_hypo) %>%
  filter(preg_n <= 2) %>%
  pivot_wider(
    names_from = preg_n,
    values_from = outcome_hypo,
    names_prefix = "preg_"
  ) %>%
  count(preg_1, preg_2) %>%
  ggplot(aes(axis1 = preg_1, axis2 = preg_2, y = n)) +
  geom_alluvium(aes(fill = preg_1), width = 4/12) + 
  geom_stratum(width = 4/12, alpha = 0.1) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  coord_cartesian(ylim = c(0,30)) +
  scale_x_discrete(
    limits = c("First pregnancy","Second pregnancy"),
    # expand = c(0.5, 0.5)
  ) + 
  theme_minimal()

df_rep %>%
  transmute(
    preg_n,
    id, dmg_country_of_birth, dmg_district, dmg_periphery, dmg_ses,
    med_celiac, med_lupus, med_ra, med_cvd, 
    preg_age, preg_year, preg_counter, preg_prev_abortion,
    preg_thyroid_med,
    preg_tsh_any,preg_tsh_high_any,
    preg_tsh_count, outcome) %>% 
  pivot_wider(
    id_cols = c(id),
    names_from = preg_n,
    values_from = c(preg_thyroid_med,
                    preg_tsh_any,preg_tsh_high_any,
                    preg_tsh_count, outcome),
    names_glue = "{.value}_{preg_n}"
  ) %>%
  summary()

### Models ----
gh_model_rep <- gee_fit(df_rep %>%
                          filter(preg_n <= 2), gr = "factor(preg_n)")
pb_model_rep <- cox_fit(tv_df_matched, covs = c("group * tri_2", "preg_thy", "cluster(id)"))

forest_plot(forest_data(gh_model_rep, pb_model))



models <- fit_models(df_rep %>%
                       mutate(outcome_hypo = ifelse(outcome_hypo == "Normal", 0,1)))
forest_df <- forest_data(models) %>%
  mutate(Outcome = case_when(
    Outcome == "outcome_hypo" ~ "Gestational Hypothyroidism",
    Outcome == "outcome_premature" ~ "Premature birth or abortion"
  ))

forest(forest_df[,c(1,5:7)],
       est = forest_df$or,
       lower = forest_df$ci_low,
       upper = forest_df$ci_high,
       ref_line = 1,
       xlim = c(0.2,2),
       ticks_at = seq(0.5,2,0.5),
       ci_column = 2,
       theme = forest_theme(base_size = 12,
                            refline_gp = gpar(col = "red",lty = "dashed"),
                            arrow_type = "closed"))


