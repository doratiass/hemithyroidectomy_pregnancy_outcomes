# ============================================================================ #
# Script: 01 - pregnancy surv.R
# Purpose: Create the thyroid function surveillance cohort after partial
#          thyroidectomy and generate descriptive surveillance tables/figures.
# Inputs: data/old/cohort_joint.csv; helper functions from 00 - funcs.R.
# Outputs: HTML summary tables and PDF surveillance figures written to export/.
# Notes: Uses legacy surveillance helper behavior consolidated into
#        create_surveillance_cohort(); exploratory FT4 code later in the script
#        references cohort_2017, which is not created unless the commented
#        cohort creation block is restored.
# ============================================================================ #

#Sys.setlocale("LC_ALL", "Hebrew")
library(tidyverse)
source("scripts/00 - funcs.R")

# ============================================================================ #
# Data Loading -----------------------------------------------------------------
# ============================================================================ #

df <- read_csv("data/old/cohort_joint.csv", show_col_types = FALSE)

# ============================================================================ #
# Create Surveillance Cohort ---------------------------------------------------
# ============================================================================ #

create_surveillance_cohort(
  df = df,
  hypo_first = 4,
  hypo_sec_third = 4
)

create_surveillance_cohort(
  df = df,
  hypo_first = 4,
  hypo_sec_third = 4,
  preg_year_low = 2017,
  object_name = "cohort_2017"
)

create_surveillance_cohort(
  df = new_df,
  remove_first = TRUE,
  object_name = "cohort_no_first"
)

create_surveillance_cohort(
  df = new_df,
  remove_past = FALSE,
  object_name = "cohort_past"
)

save(cohort, cohort_no_first, cohort_past, file = "data/cohorts.RData")

# ============================================================================ #
# Generate Tables --------------------------------------------------------------
# ============================================================================ #
tbl_1 <- sum_table(
  cohort$df,
  vars = c(
    "group",
    "preg_age",
    "dmg_country_of_birth",
    "dmg_periphery",
    "dmg_district",
    "dmg_ses",
    "preg_counter",
    "preg_prev_abortion",
    "pre_preg_tpo",
    "pre_preg_tpo_high",
    "pre_preg_thyroglob",
    "pre_preg_thyroglob_high",
    "med_dm",
    "med_celiac",
    "med_ra",
    "med_lupus"
  ),
  label_list = list(
    preg_age ~ "Age at pregnancy",
    dmg_periphery ~ "Reside in the periphery",
    dmg_country_of_birth ~ "Born outside Israel",
    dmg_district ~ "District",
    dmg_ses ~ "Socioeconomic status",
    preg_counter ~ "Gravity (n)",
    preg_prev_abortion ~ "Previous abortions (n)",
    pre_preg_tpo ~ "Preformed Anti-TPO before pregnancy",
    pre_preg_tpo_high ~ "Had elevated anti-TPO before pregnancy",
    pre_preg_thyroglob ~ "Preformed Thyroglobulin ab before pregnancy",
    pre_preg_thyroglob_high ~ "Had elevated Thyroglobulin ab before pregnancy",
    med_dm ~ "Diabetes Mellitus",
    med_celiac ~ "Celiac",
    med_ra ~ "RA",
    med_lupus ~ "Lupus"
  ),
  type_list = list(c(preg_counter, preg_prev_abortion) ~ 'continuous'),
  value_list = list(
    dmg_country_of_birth ~ "Outside-Israel",
    dmg_periphery ~ "Peripheral"
  )
) %>%
  add_n("{N_miss} ({p_miss})") %>%
  modify_header(n = "**Missing**")

gt::gtsave(as_gt(tbl_1), filename = "export/table_1.html")

tbl_2 <- sum_table(
  cohort$df,
  vars = c(
    "group",
    "preg_tsh",
    "preg_tsh_count",
    "preg_tsh_max",
    "preg_tsh_all",
    "preg_tsh_tri_first",
    "preg_tsh_tri_first_res",
    "preg_tsh_tri_first_high",
    "preg_tsh_tri_sec",
    "preg_tsh_tri_sec_res",
    "preg_tsh_tri_sec_high",
    "preg_tsh_tri_third",
    "preg_tsh_tri_third_res",
    "preg_tsh_tri_third_high",
    "preg_tsh_high",
    "preg_tsh_high_tri",
    "preg_tpo",
    "preg_tpo_high",
    "preg_thyroglob",
    "preg_thyroglob_high",
    "preg_ft4",
    "preg_ft4_low",
    "preg_ft4_res",
    "preg_thyroid_med",
    "preg_endo_ref_count",
    "preg_endo_count",
    "outcome_hypo"
  ),
  label_list = list(
    preg_tsh ~ "Preformed TSH at pregnancy",
    preg_tsh_max ~ "Max TSH in pregnancy",
    preg_tsh_all ~ "Preformed TSH in every trimester",
    preg_tsh_tri_first ~ "Preformed TSH in the first trimester",
    preg_tsh_tri_first_res ~ "TSH result in the first trimester",
    preg_tsh_tri_first_high ~ "Elevated TSH in the first trimester",
    preg_tsh_tri_sec ~ "Preformed TSH in the second trimester",
    preg_tsh_tri_sec_res ~ "TSH result in the second trimester",
    preg_tsh_tri_sec_high ~ "Elevated TSH in the second trimester",
    preg_tsh_tri_third ~ "Preformed TSH in the third trimester",
    preg_tsh_tri_third_res ~ "TSH result in the third trimester",
    preg_tsh_tri_third_high ~ "Elevated TSH in the third trimester",
    preg_tsh_high ~ "Had elevated TSH anytime at pregnancy",
    preg_tsh_high_tri ~ "Had elevated TSH at pregnancy by trimesters",
    preg_tpo ~ "Preformed Anti-TPO at pregnancy",
    preg_tpo_high ~ "Had elevated anti-TPO at pregnancy",
    preg_thyroglob ~ "Preformed Thyroglobulin ab at pregnancy",
    preg_thyroglob_high ~ "Had elevated Thyroglobulin ab at pregnancy",
    preg_ft4 ~ "Preformed FT4 at pregnancy",
    preg_ft4_low ~ "Had low FT4 at pregnancy",
    preg_ft4_res ~ "FT4 result at pregnancy",
    preg_thyroid_med ~ "Purchased thyroid-replacement medications during pregnancy",
    preg_tsh_count ~ "TSH tests (n)",
    preg_endo_ref_count ~ "Endocrinologist referalls (n)",
    preg_endo_count ~ "Endocrinologist visits (n)",
    outcome_hypo ~ "Pregnancy hypothyroidism"
  ),
  type_list = list(all_continuous() ~ "continuous2"),
  statistic_list = list(
    all_continuous2() ~ c(
      "{mean} ({sd})",
      "{median} ({p25}, {p75})"
    )
  ),
  p_v = TRUE
) %>%
  add_n("{N_miss} ({p_miss})") %>%
  modify_header(n = "**Missing**")

gt::gtsave(as_gt(tbl_2), filename = "export/table_2.html")


# ============================================================================ #
# Generate Figures -------------------------------------------------------------
# ============================================================================ #

# ---------------------------------------------------------------------------- #
## TSH by Year -----------------------------------------------------------------
# ---------------------------------------------------------------------------- #
tsh_graph(cohort$df_unfilter, "group", sm_meth = "loess")

ggsave("export/graph_1_bw.pdf", dpi = 900, height = 6, width = 8)

tsh_graph(
  cohort$df_unfilter,
  "group",
  all = TRUE,
  ci = FALSE,
  pos = FALSE,
  sm_meth = "loess"
)

ggsave("export/sup_graph_1_bw.pdf", dpi = 900, height = 6, width = 8)

(tsh_graph(
  cohort$df_unfilter,
  "group",
  pos = FALSE,
  ci = FALSE,
  sm_meth = "loess"
) /
  tsh_graph(
    cohort$df_unfilter,
    "group",
    pos = FALSE,
    ci = FALSE,
    all = TRUE,
    sm_meth = "loess"
  )) +
  plot_layout(ncol = 2, guides = "collect", axes = "collect") &
  theme(legend.position = "bottom")


ggsave("export/sup_graph_2_bw.pdf", dpi = 900, height = 6, width = 13)

tsh_graph(
  cohort$df_unfilter,
  "group",
  pos = FALSE,
  ci = FALSE,
  sm_meth = "loess"
)

ggsave("export/sup_graph_3_bw.pdf", dpi = 900, height = 6, width = 8)

tsh_graph(
  cohort$df_unfilter,
  "group",
  pos = FALSE,
  ci = FALSE,
  all = TRUE,
  sm_meth = "loess"
)

ggsave("export/sup_graph_4_bw.pdf", dpi = 900, height = 6, width = 8)

# ============================================================================ #
# Supplementary Summaries ------------------------------------------------------
# ============================================================================ #

bind_rows(
  cohort$df_unfilter %>%
    select(hemi_thy_hosp_procedure) %>%
    mutate(cohort = "Pre-filter"),
  cohort$df %>%
    select(hemi_thy_hosp_procedure) %>%
    mutate(cohort = "Post-filter")
) %>%
  select(cohort, hemi_thy_hosp_procedure) %>%
  pivot_longer(
    cols = hemi_thy_hosp_procedure,
    values_drop_na = TRUE,
    values_transform = as.character
  ) %>%
  group_by(cohort, value) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(cohort, desc(n))


cohort$df_unfilter %>%
  mutate(
    group = factor(ifelse(
      group == 1,
      "Pregnancies after hemi-thyroidectomy",
      "General population pregnancies"
    )),
    preg_tsh_high = ifelse(preg_tsh_all, preg_tsh_high, NA)
  ) %>%
  filter(!is.na(group)) %>%
  group_by(group, preg_year) %>%
  summarise(
    n_tsh = sum(preg_tsh_all),
    n = n(),
    p = mean(preg_tsh_all),
    ci_l = prop.test(n_tsh, n)$conf.int[1],
    ci_u = prop.test(n_tsh, n)$conf.int[2],
    tsh_high_p = mean(preg_tsh_high, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = 50)


cohort$df_unfilter %>%
  mutate(
    group = factor(ifelse(
      group == 1,
      "Pregnancies after hemi-thyroidectomy",
      "General population pregnancies"
    )),
    preg_tsh_high = ifelse(preg_tsh, preg_tsh_high, NA)
  ) %>%
  filter(!is.na(group)) %>%
  group_by(group, preg_year) %>%
  summarise(
    n_tsh = sum(preg_tsh),
    n = n(),
    p = mean(preg_tsh),
    ci_l = prop.test(n_tsh, n)$conf.int[1],
    ci_u = prop.test(n_tsh, n)$conf.int[2],
    tsh_high_p = mean(preg_tsh_high, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = 50)

# ---------------------------------------------------------------------------- #
## FT4 Exploratory Summaries ----------------------------------------------------
# ---------------------------------------------------------------------------- #
prop.table(table(cohort_2017$df$preg_tsh_high, cohort_2017$df$preg_ft4_low), 1)

cohort$df %>%
  filter(preg_ft4) %>%
  group_by(preg_ft4_low, preg_tsh_high) %>%
  summarise(n())

cohort_2017$df %>%
  filter(preg_tsh_high) %>%
  group_by(preg_year, preg_ft4) %>%
  summarise(n = n()) %>%
  group_by(preg_year) %>%
  mutate(total = sum(n), p = n / total) %>%
  ggplot(aes(preg_year, p, colour = preg_ft4)) +
  geom_point()

cohort_2017$df %>%
  filter(preg_tsh_high, preg_ft4) %>%
  group_by(preg_year, preg_ft4_low) %>%
  summarise(n = n()) %>%
  group_by(preg_year) %>%
  mutate(total = sum(n), p = n / total) %>%
  ggplot(aes(preg_year, p, colour = preg_ft4_low)) +
  geom_point()


cohort$df %>%
  filter(preg_tsh_high, preg_year < 2023) %>%
  group_by(preg_year) %>%
  summarise(
    total = n(),
    ft4 = sum(preg_ft4),
    low_ft4 = sum(preg_ft4_low, na.rm = TRUE)
  ) %>%
  mutate(p_ft4 = ft4 / total, p_low_ft4 = low_ft4 / ft4) %>%
  pivot_longer(cols = c(p_ft4, p_low_ft4)) %>%
  mutate(
    name = case_when(
      name == "p_ft4" ~ "FT4 measurement rate",
      name == "p_low_ft4" ~ "Low FT4 among tested"
    )
  ) %>%
  ggplot(aes(preg_year, value, colour = name)) +
  geom_point() +
  geom_smooth(method = "gam") +
  scale_color_grey(end = 0.5) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    name = "Percent tested (%)"
  ) +
  labs(
    x = "Pregnancy year",
    color = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )


ggsave("export/sup_graph_ft4_bw.pdf", dpi = 900, height = 6, width = 8)
