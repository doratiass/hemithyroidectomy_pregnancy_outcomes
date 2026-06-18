# ============================================================================ #
# Script: 00 - funcs.R
# Purpose: Define helper functions used by the pregnancy outcomes and thyroid
#          function surveillance analysis scripts.
# Inputs: Raw pregnancy cohort data frames supplied by downstream scripts.
# Outputs: Cleaned cohorts, matched summary tables, model objects, forest plots,
#          and surveillance tables/figures returned to calling scripts.
# Notes: The newer pregnancy-outcomes `create_cohort()` is preserved. Legacy
#        surveillance behavior from `00 - funcs_old.R` is exposed separately as
#        `create_surveillance_cohort()` to avoid changing outcomes analyses.
# ============================================================================ #

library(tidyverse)
library(survival)
library(splines)
library(gtsummary)
library(forestploter)
library(grid)
library(geepack)
library(lme4)
library(lmerTest)
library(patchwork)

# ============================================================================ #
# Cohort Preparation -----------------------------------------------------------
# ============================================================================ #

clean_cohort <- function(raw_df,
                         hypo_first = 4,
                         hypo_sec_third = 4,
                         preg_year_high = 2023,
                         preg_year_low = 2002)
{
  anti_thyroid_med <- c("PROPYLTHIOCIL 50MG 30TAB (20764)","MERCAPTIZOL 20MG 20TAB (1304)",
                        "SOLGAR KELP VEGICAPS 520 (43624)", "MERCAPTIZOLE 20MG 30TAB (19705)",
                        "METHIMAZOLE TAB 5MG (100) (35705)", "METHIMAZOLE 5MG 100TAB (91994)",
                        "METHIMAZOLE 5MG 100TAB (91994)", "PROPYLTHIOURACIL 50MG 56 TAB (94098)",  
                        "METHIZOL SD 20MG 100TAB (93971)", "METIBASOL 5MG 60TAB (93875)")
  
  ## Remove duplicates pregnancies ----
  all_preg <- raw_df %>%
    janitor::clean_names() %>%  
    filter(year(preg_entry_date) >= preg_year_low,
           year(preg_entry_date) <= preg_year_high) %>%
    mutate(
      preg_entry_q = floor_date(preg_entry_date, unit = "quarter"), 
      preg_exit_q = floor_date(preg_exit_date, unit = "quarter"), 
      preg_time = as.numeric(case_when(
        (preg_infant_birth_week > 0) & (preg_infant_birth_week < 45) ~ duration(weeks = preg_infant_birth_week),
        !is.na(preg_infant_birth_date) ~ difftime(preg_infant_birth_date, preg_last_menstruation_date, units = "weeks"),
        !is.na(preg_delivery_date) ~ difftime(preg_delivery_date, preg_last_menstruation_date, units = "weeks"),
        !is.na(preg_hospital_delivery_date) ~ difftime(preg_hospital_delivery_date, preg_last_menstruation_date, units = "weeks"),
        !is.na(preg_abortion_date) ~ difftime(preg_abortion_date, preg_entry_date, units = "weeks"),
        TRUE ~ difftime(preg_pregnancy_end_date, preg_last_menstruation_date, units = "weeks")
      ), "weeks"))
  
  double_preg <- all_preg %>%
    group_by(id, preg_entry_date, preg_exit_date) %>%
    arrange(id, preg_entry_date, preg_infant_birth_week, .by_group = TRUE) %>%
    filter(n() > 1) %>%
    mutate(
      preg_total_infant_number_in_birth = max(preg_total_infant_number_in_birth),
      preg_infant_birth_week = ifelse(preg_infant_birth_week>45,0,preg_infant_birth_week)) %>%
    slice_head(n=1) %>%
    ungroup()
  
  double_preg_q <- all_preg %>%
    anti_join(double_preg, by = c("id", "preg_entry_date", "preg_exit_date")) %>%
    group_by(id, preg_entry_q, preg_exit_q) %>%
    filter(n() > 1) %>%
    mutate(preg_date_rank = case_when(
      preg_infant_birth_week == round(preg_time) ~ 1,
      preg_time < 45 & preg_time > 34 ~ 2,
      preg_time > 50 | preg_time < 0 ~ 4,
      TRUE ~ 3
    )) %>%
    arrange(id, preg_entry_q, preg_date_rank, .by_group = TRUE) %>%
    slice_head(n=1) %>%
    ungroup() %>%
    select(-preg_date_rank)
  
  double_preg_end <- all_preg %>%
    anti_join(double_preg, by = c("id", "preg_entry_date", "preg_exit_date")) %>%
    anti_join(double_preg_q, by = c("id", "preg_entry_q", "preg_exit_q")) %>%  
    group_by(id, preg_exit_date) %>%
    filter(n() > 1) %>% 
    mutate(
      preg_date_rank = case_when(
        preg_infant_birth_week == round(preg_time) ~ 1,
        (preg_total_infant_number_in_birth > 0) & (preg_time > 34) ~ 2,
        preg_abortion_indicator == 1 & (preg_time < 24) &  (preg_time > 0) ~ 3,
        preg_abortion_indicator == 1 & (preg_time < 40) ~ 4,
        TRUE ~ 5
      )) %>%
    arrange(id, preg_exit_date, preg_date_rank, preg_time, .by_group = TRUE) %>% 
    slice_head(n=1)  %>%
    ungroup() %>%
    select(-preg_date_rank)
  
  ## Correct preg_time ----
  new_df <- bind_rows(
    all_preg %>%
      anti_join(double_preg, by = c("id", "preg_entry_date", "preg_exit_date")) %>%
      anti_join(double_preg_q, by = c("id", "preg_entry_q", "preg_exit_q")) %>%
      anti_join(double_preg_end, by = c("id", "preg_exit_date")), 
    double_preg_end, double_preg_q, double_preg
  )  %>% 
    mutate(preg_time = ifelse(
      preg_time <= 0 | preg_time > 45,
      case_when(
        !is.na(preg_infant_birth_week) & (preg_infant_birth_week>0) ~ preg_infant_birth_week,#preg_infant_birth_date - weeks(preg_infant_birth_week),
        !is.na(preg_infant_birth_date) ~ 40,
        (preg_time < 10) & (preg_abortion_indicator == 1) ~ 8
      ),preg_time)) %>%
    select(-preg_entry_q, -preg_exit_q)
  
  ## Create exclusion variables ----
  cohort_unfilter_int <- new_df %>%
    mutate(across(contains("time") & !matches("preg_time"), ~./7)) %>%
    mutate(celiac_diagnosis = !is.na(match_celiac_diag_diagnosis_code_key),
           celiac_tga_code = match_celiac_tga_interpretation_code  %in% c("-","100 U/mllarger than"),
           celiac_tga_num = match_celiac_tga_numeric_results > match_celiac_tga_range_high,
           celiac_gl_code = match_celiac_glia_interpretation_code   %in% c("-","240 U/mLlarger than"),
           celiac_gl_num = match_celiac_glia_numeric_results > match_celiac_glia_range_high,
           preg_tsh_res_sec = ifelse(preg_time >= 12, preg_tsh_res_sec, NA),
           preg_tsh_res_third = ifelse(preg_time >= 28, preg_tsh_res_third, NA),
           preg_tsh = !is.na(preg_tsh_res_first) | !is.na(preg_tsh_res_sec) | !is.na(preg_tsh_res_third),
           preg_tsh_high_tri = case_when(
             !is.na(preg_tsh_res_first) & (preg_tsh_res_first > hypo_first) ~ 1,
             !is.na(preg_tsh_res_sec) & (preg_tsh_res_sec > hypo_sec_third) ~ 2,
             !is.na(preg_tsh_res_third) & (preg_tsh_res_third > hypo_sec_third) ~ 3
           ),
           preg_tsh_high = case_when(
             preg_tsh ~ !is.na(preg_tsh_high_tri),
             !preg_tsh ~ NA),
           preg_thyroid_med_time = preg_thyroid_med_dispense_date_days/7,
           preg_tpo = case_when(
             preg_tpo_time <= preg_time*7 ~ preg_tpo,
             TRUE ~ NA),
           preg_thyroglob = case_when(
             preg_thyroglob_time <= preg_time*7 ~ preg_thyroglob,
             TRUE ~ NA),
           preg_ft4 = case_when(
             preg_ft4_time <= preg_time*7 ~ preg_ft4,
             TRUE ~ NA),
           preg_thyroid_med = case_when(
             is.na(preg_thyroid_med_dispense_date_days) ~ FALSE,
             preg_thyroid_med_name %in% anti_thyroid_med ~ FALSE,
             (preg_thyroid_med_dispense_date_days <= preg_time*7) & (preg_thyroid_med_dispense_date_days >= 0)~ TRUE,
             TRUE ~ FALSE),
           preg_hypo = preg_tsh_high | preg_thyroid_med) %>%
    filter(!(preg_exit_reason %in% c("Disenrollment", "Manually cancled from pregnancy registry"))) %>%
    arrange(id, preg_age) %>%
    group_by(id) %>%
    mutate(preg_counter = rank(preg_age),
           ex_prev_preg_hypo = lag(cumsum(preg_hypo), default = 0),
           preg_prev_abortion = lag(cumsum(preg_total_infant_number_in_birth == 0), default = 0)) %>%
    ungroup() 
  
  ## Create final df ----
  clean_data <- cohort_unfilter_int%>%
    transmute(id,
              dmg_country_of_birth = factor(ifelse(dmg_country_of_birth == "Israel", "Israel", "Outside-Israel")),
              dmg_periphery = factor(ifelse(dmg_periphery == "UNMAPPED_CODE", NA, dmg_periphery)), 
              dmg_district = factor(case_when(
                dmg_district == "UNMAPPED_CODE" ~ NA, 
                dmg_district == "Unknown" ~ NA, 
                dmg_district == "הדרום" ~ "South", 
                dmg_district == "הצפון" ~ "North", 
                str_detect(dmg_district,"Maccabi Headquarters") ~ "Center",
                TRUE ~ dmg_district)),
              dmg_ses = factor(case_when(
                dmg_socioeconomic_status_points <=4 ~ "Low",
                dmg_socioeconomic_status_points <=7 ~ "Mediun",
                dmg_socioeconomic_status_points <=10 ~ "High"),
                levels = c("Low","Mediun","High")),
              med_celiac = celiac_diagnosis | celiac_tga_code | celiac_gl_code,
              med_lupus = !is.na(match_lupus_diagnosis_code_key),
              med_ra = !is.na(match_ra_diagnosis_code_key),
              #med_dm = !is.na(match_dm1_disease_code),
              # med_cvd = !is.na(match_cvd_disease_code),
              med_cvd = !is.na(match_dm1_disease_code) | !is.na(match_cvd_disease_code),
              med_ra = !is.na(match_ra_diagnosis_code_key),
              ex_any_t4 = !is.na(ex_t4_min_numeric_results),
              ex_low_t4 = ex_t4_min_numeric_results < ex_t4_min_range_low, 
              ex_any_t3 = !is.na(ex_t3_min_numeric_results),
              ex_low_t3 = ex_t3_min_numeric_results < ex_t3_min_range_low,
              ex_any_tsh = !is.na(ex_tsh_max_numeric_results),
              ex_high_tsh = ex_tsh_max_numeric_results > ex_tsh_max_range_high,
              ex_any_tpo = !is.na(ex_tpo_max_numeric_results),
              ex_high_tpo =  ex_tpo_max_numeric_results > 30,
              ex_thyroid_med = !is.na(ex_thyroid_med),
              ex_prev_preg_hypo = ex_prev_preg_hypo > 0,
              ex_ca = !is.na(match_cancer_disease_code),
              ex_ca_thy = match_cancer_disease_code == "Thyroid Gland",
              group = factor(case_when(
                is.na(hemi_thyroid) ~ "Control",
                hemi_thyroid <= preg_entry_date ~ "Hemithyroidectomy",
                TRUE ~ "Control")),
              preg_age,preg_counter,preg_prev_abortion,
              preg_year = year(preg_entry_date),
              preg_abortion = preg_abortion_indicator == 1, #TODO Change
              preg_infant_birth_week = factor(
                ifelse(preg_abortion_indicator != 1 | is.na(preg_abortion_indicator),
                       case_when(
                         preg_time > 37 ~ ">37",
                         preg_time <= 37 & preg_time >= 34 ~ "34-36",
                         preg_time < 34 & preg_time >= 32 ~ "32-33",
                         preg_time < 32 & preg_time >= 28 ~ "28-31",
                         preg_time < 28 ~ "<28"
                       ),NA), levels = c("<28", "28-31", "32-33", "34-36", ">37")),
              preg_last_menstruation_date,
              pre_preg_tpo = !is.na(ex_tpo_max_numeric_results),
              pre_preg_tpo_high = ifelse(pre_preg_tpo, ex_tpo_max_numeric_results > ex_tpo_max_range_high, NA),
              pre_preg_tpo_time = ex_tpo_max_collection_date_days_from_reference,
              pre_preg_thyroglob = !is.na(ex_thyroglob_max_numeric_results),
              pre_preg_thyroglob_high = ifelse(pre_preg_thyroglob, ex_thyroglob_max_numeric_results > ex_thyroglob_max_range_high, NA),
              pre_preg_thyroglob_time = ex_thyroglob_max_collection_date_days_from_reference,
              preg_tpo_high = preg_tpo > preg_tpo_range_high, 
              preg_tpo_status = !is.na(preg_tpo),
              preg_tpo_res = preg_tpo,
              preg_thyroglob_high = preg_thyroglob > preg_thyroglob_range_high, 
              preg_thyroglob_status = !is.na(preg_thyroglob),
              preg_thyroglob_res = preg_thyroglob,
              preg_ft4_low = preg_ft4 < preg_ft4_range_low, 
              preg_ft4_status = !is.na(preg_ft4),
              preg_ft4_res = preg_ft4,
              preg_thyroid_med_any = preg_thyroid_med,
              preg_thyroid_med_T1_status = ifelse(!is.na(preg_thyroid_med_time),
                                                  preg_thyroid_med_time <= 12, FALSE), 
              preg_thyroid_med_T1_time = ifelse(preg_thyroid_med_T1_status,
                                                preg_thyroid_med_time, NA), 
              preg_thyroid_med_T2_status = ifelse(!is.na(preg_thyroid_med_time),
                                                  preg_thyroid_med_time > 12 & preg_thyroid_med_time < 28, FALSE), 
              preg_thyroid_med_T2_time = ifelse(preg_thyroid_med_T2_status,
                                                preg_thyroid_med_time, NA), 
              preg_thyroid_med_T3_status = ifelse(!is.na(preg_thyroid_med_time),
                                                  preg_thyroid_med_time >= 28, FALSE), 
              preg_thyroid_med_T3_time = ifelse(preg_thyroid_med_T3_status,
                                                preg_thyroid_med_time, NA), 
              preg_tsh_T1_status = !is.na(preg_tsh_res_first_time), 
              preg_tsh_T1_time = preg_tsh_res_first_time,
              preg_tsh_T1_res = preg_tsh_res_first,
              preg_tsh_T1_high = preg_tsh_res_first > hypo_first,
              preg_tsh_T2_status = !is.na(preg_tsh_res_sec_time),
              preg_tsh_T2_time = preg_tsh_res_sec_time,
              preg_tsh_T2_res =preg_tsh_res_sec,
              preg_tsh_T2_high = preg_tsh_T2_res > hypo_sec_third,
              preg_tsh_T3_status =!is.na(preg_tsh_res_third_time),
              preg_tsh_T3_time = preg_tsh_res_third_time,
              preg_tsh_T3_res = preg_tsh_res_third,
              preg_tsh_T3_high = preg_tsh_T3_res > hypo_sec_third,
              preg_tsh_all = replace(preg_tsh_T1_status, is.na(preg_tsh_T1_status), FALSE) & 
                replace(preg_tsh_T2_status, is.na(preg_tsh_T2_status), FALSE) & 
                replace(preg_tsh_T3_status, is.na(preg_tsh_T3_status), FALSE),
              preg_tsh_high_any = preg_tsh_high, 
              preg_tsh_high_tri, 
              preg_tsh_count = preg_tsh_count_count,
              time = preg_time,
              outcome_hypo = factor(case_when(
                preg_thyroid_med ~ "Thryroid HRT",
                preg_tsh_high ~ "Elevated TSH",
                TRUE ~ "Normal"
              ), levels = c("Normal", "Elevated TSH", "Thryroid HRT")),
              outcome_birth = factor(case_when(
                preg_abortion_indicator == 1 ~ "Abortion",
                preg_time <=37 ~ "Premature birth",
                TRUE ~ "Birth on time")),
              outcome = case_when(
                preg_abortion_indicator == 1 ~ 1,
                preg_time <=37 ~ 1,
                TRUE ~ 0)) %>%
    rowwise() %>%
    mutate(preg_tsh_any = any(preg_tsh_T1_status, preg_tsh_T2_status, preg_tsh_T3_status, na.rm = TRUE)) %>%
    ungroup() %>%
    group_by(id) %>%
    mutate(ex_thyroid_med_first = first(ex_thyroid_med)) %>%
    ungroup() %>%
    filter(preg_year <= preg_year_high,
           preg_year >= preg_year_low)
  
  return(clean_data)
}

create_cohort <- function(cohort_unfilter,
                          hypo_first = 4,
                          hypo_sec_third = 4,
                          preg_year_high = 2023,
                          preg_year_low = 2002,
                          remove_past = TRUE,
                          thy_ca = FALSE,
                          tpo = FALSE,
                          long = FALSE) {
  
  unfiltered_sum <- paste("There were a total of", nrow(cohort_unfilter), "pregnancies to",length(unique(cohort_unfilter$id)),
                          "women between", preg_year_low, "to",preg_year_high, "\n",
                          nrow(cohort_unfilter[cohort_unfilter$group == "Hemithyroidectomy",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "Hemithyroidectomy",]$id)), 
                          "to women after hemi-thyroidectomy and",
                          nrow(cohort_unfilter[cohort_unfilter$group == "Control",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "Control",]$id)), 
                          "to women with no history of hemi-thyroidectomy")
  message(paste(unfiltered_sum, "\nOf them:"))
  
  ## Exclusion criteria ----
  cohort_unfilter %>%
    filter(ex_thyroid_med) %>%
    nrow() -> ex_thyroid_med_num
  ex_thyroid_sum <- paste0(ex_thyroid_med_num, " (", round(100*ex_thyroid_med_num/nrow(cohort_unfilter),1), 
                           "%) purchased thyroid replecment hormones")
  message(ex_thyroid_sum)
  
  cohort_unfilter %>%
    filter(ex_high_tsh) %>%
    nrow() -> ex_high_tsh_num
  ex_tsh_sum <- paste0(ex_high_tsh_num, " (", round(100*ex_high_tsh_num/nrow(cohort_unfilter),1), 
                       "%) had high TSH")
  message(ex_tsh_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t4) %>%
    nrow() -> ex_low_t4_num
  ex_t4_sum <- paste0(ex_low_t4_num, " (", round(100*ex_low_t4_num/nrow(cohort_unfilter),1), 
                      "%) had low T4")
  message(ex_t4_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t3) %>%
    nrow() -> ex_low_t3_num
  ex_t3_sum <- paste0(ex_low_t3_num, " (", round(100*ex_low_t3_num/nrow(cohort_unfilter),1), 
                      "%) had low T3")
  message(ex_t3_sum)
  
  cohort_unfilter %>%
    filter(is.na(dmg_ses) | is.na(dmg_periphery) | is.na(dmg_district)) %>%
    nrow() -> ex_missing_data_num
  ex_miss_sum <- paste0(ex_missing_data_num, " (", round(100*ex_missing_data_num/nrow(cohort_unfilter),1), 
                        "%) had missing demograph data")
  message(ex_miss_sum)
  
  cohort_unfilter %>%
    filter(is.na(time)) %>%
    nrow() -> ex_missing_preg_data_num
  ex_miss_preg_sum <- paste0(ex_missing_preg_data_num, " (", round(100*ex_missing_preg_data_num/nrow(cohort_unfilter),1), 
                             "%) had missing pregnancy data")
  message(ex_miss_preg_sum)
  
  if (remove_past) {
    cohort_unfilter %>%
      filter(ex_prev_preg_hypo) %>%
      nrow() -> ex_prev_preg_hypo_num
    ex_hypo_sum <- paste0(ex_prev_preg_hypo_num, " (", round(100*ex_prev_preg_hypo_num/nrow(cohort_unfilter),1), 
                          "%) had previous pregnancy hypothyroidism")
    message(ex_hypo_sum)
    
    cohort_int <- cohort_unfilter %>%
      filter(
        !ex_prev_preg_hypo | is.na(ex_prev_preg_hypo)
      )
  } else {
    ex_hypo_sum <- "Previous pregnancy hypothyroidism were not removed"
    message(ex_hypo_sum)
    cohort_int <- cohort_unfilter
  }
  
  if (tpo) {
    cohort_unfilter %>%
      filter(ex_high_tpo) %>%
      nrow() -> ex_high_tpo_num
    ex_high_tpo_sum <- paste0(ex_high_tpo_num, " (", round(100*ex_high_tpo_num/nrow(cohort_unfilter),1), 
                              "%) had high TPO prior to pregnancy")
    message(ex_high_tpo_sum)
    
    cohort_int <- cohort_int %>%
      filter(
        !ex_high_tpo | is.na(ex_high_tpo)
      )
  } else {
    ex_high_tpo_sum <- "Previous high TPO were not removed"
    message(ex_high_tpo_sum)
  }
  
  cohort_unfilter %>%
    filter(ex_ca) %>%  
    nrow() -> ex_ca_num
  
  if (thy_ca) {
    cohort_unfilter %>%
      filter(ex_ca_thy) %>%  
      nrow() -> ex_ca_thy_num
    
    ex_ca_sum <- paste0(ex_ca_num, " (", round(100*ex_ca_num/nrow(cohort_unfilter),1), 
                        "%) had history of malignancy with ", ex_ca_thy_num,
                        " (", round(100*ex_ca_thy_num/nrow(cohort_unfilter),1), 
                        "%) had history of thyroid malignancy")
    message(ex_ca_sum)
    
    cohort_int <- cohort_int %>%
      filter(
        !ex_ca | ex_ca_thy,
      )
    
  } else {
    ex_ca_sum <- paste0(ex_ca_num, " (", round(100*ex_ca_num/nrow(cohort_unfilter),1), 
                        "%) had history of malignancy ")
    message(ex_ca_sum)
    cohort_int <- cohort_int %>%
      filter(
        !ex_ca,
      )
  }
  
  ## Int cohort ####
  cohort_int <- cohort_int %>%
    filter(
      !ex_thyroid_med | is.na(ex_thyroid_med),
      !ex_high_tsh | is.na(ex_high_tsh),
      !ex_low_t4 | is.na(ex_low_t4),
      !ex_low_t3 | is.na(ex_low_t3),
      !is.na(dmg_ses),
      !is.na(dmg_periphery),
      !is.na(dmg_district),
      !is.na(time)
    ) %>%
    droplevels() %>%
    mutate(id = as.numeric(id))
  
  
  mid_ex_sum <- paste0("A total of ",nrow(cohort_unfilter)-nrow(cohort_int), " (", round(100*(nrow(cohort_unfilter)-nrow(cohort_int))/nrow(cohort_unfilter),1),"%) dropped")
  message(mid_ex_sum)
  
  mid_cohort_sum <- paste(nrow(cohort_int), "pregnancies to", length(unique(cohort_int$id)), "women were included in analysis\n",
                          nrow(cohort_int[cohort_int$group == "Hemithyroidectomy",]), "pregnancies to",
                          length(unique(cohort_int[cohort_int$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                          nrow(cohort_int[cohort_int$group == "Control",]), "pregnancies to",
                          length(unique(cohort_int[cohort_int$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
  message(mid_cohort_sum)
  
  ### TV df ----
  if (long) {
    #### Create lonf data ----
    long_tsh <- cohort_int %>% 
      select(id, preg_counter, all_of(starts_with("preg_tsh_T"))) %>%
      pivot_longer(
        cols = starts_with("preg_tsh_T"),
        names_pattern = "preg_tsh_T[1-3]_(.*)",
        names_to = ".value"
      ) %>%
      group_by(id, preg_counter) %>%
      arrange(desc(high), time, .by_group = TRUE) %>% 
      slice_head() %>%
      ungroup() %>% 
      transmute(id, preg_counter,
                tv_id = paste(id, preg_counter, sep = "-"),
                tsh_status = status,
                tsh_time = time,
                tsh_high = high)
    
    long_tmed <- cohort_int %>% 
      select(id, preg_counter, all_of(starts_with("preg_thyroid_med"))) %>%
      pivot_longer(
        cols = starts_with("preg_thyroid_med_T"),
        names_pattern = "preg_thyroid_med_T[1-3]_(.*)",
        names_to = ".value"
      ) %>%
      group_by(id, preg_counter) %>%
      arrange(time, .by_group = TRUE) %>%
      slice_head() %>%
      ungroup() %>%
      transmute(id, preg_counter,
                tv_id = paste(id, preg_counter, sep = "-"),
                tmed_status = status,
                tmed_time = time)
    
    cohort_int_tsh <- cohort_int %>%
      select(-starts_with("preg_thyroid_med"),-starts_with("preg_tsh")) %>%
      mutate(tv_id = paste(id, preg_counter, sep = "-")) %>%
      left_join(long_tsh, by = c("id", "preg_counter", "tv_id")) %>%
      left_join(long_tmed, by = c("id", "preg_counter", "tv_id")) %>%
      mutate(tsh_status = replace_na(tsh_status, FALSE),
             tmed_status = replace_na(tmed_status, FALSE))
    
    cohort_int_tsh %>%
      filter(!tsh_status) %>%
      nrow() -> ex_tsh_num
    
    ex_tsh_filter <- paste0(ex_tsh_num, " (", round(100*ex_tsh_num/nrow(cohort_int_tsh),1), 
                            "%) did not preform TSH test during the first trimester")
    
    message(ex_tsh_filter)
    
    cohort_int_tsh %>%
      filter(is.na(ex_high_tsh)) %>%
      nrow() -> ex_pre_tsh_num
    
    ex_pre_tsh_filter <- paste0(ex_pre_tsh_num, " (", round(100*ex_pre_tsh_num/nrow(cohort_int_tsh),1), 
                                "%) did not preform TSH test before pregnancy")
    
    message(ex_pre_tsh_filter)
    
    ### Create time varying cohort ----
    tv_df <- tmerge(cohort_int_tsh, cohort_int_tsh, id = tv_id, event = event(time, outcome))
    tv_df <- tmerge(tv_df, tv_df %>% mutate(tri_2 = 13), id = tv_id, tri_2 = tdc(tri_2))
    tv_df <- tmerge(tv_df, tv_df %>% filter(tsh_high), id = tv_id, tsh_h = tdc(tsh_time))
    tv_df <- tmerge(tv_df, tv_df %>% filter(tmed_status), id = tv_id, tmed = tdc(tmed_time))
    
    tv_df <- tv_df %>%
      mutate(preg_thy = factor(case_when(
        tsh_h == 0 & tmed == 0 ~ "Normal",
        tsh_h == 1 & tmed == 0 ~ "Sub Hypo",
        tmed == 1 ~ "HRT",
      ),levels = c("Normal","Sub Hypo","HRT")),
      tsh_in_interval = tsh_time >= tstart & tsh_time < tstop,
      tsh_in_interval = replace_na(tsh_in_interval, FALSE),
      ga_mid = (tstart + tstop) / 2,
      intlen = tstop - tstart)
    
    ### Calculate IPOW ----
    
    #numinator - probability being tested given exposure
    num_mod <- glm(tsh_in_interval ~ group + ns(ga_mid, df = 3) + intlen,
                   data = tv_df,                 
                   family = binomial(link = "logit"))
    # denominator
    den_mod <- glm(tsh_in_interval ~ group + ns(ga_mid, df = 3) + intlen + 
                     dmg_country_of_birth + dmg_district +
                     dmg_periphery + dmg_ses + 
                     med_celiac + med_lupus + med_ra + med_cvd +
                     preg_age + preg_year + preg_counter + preg_prev_abortion,
                   data = tv_df,
                   family = binomial(link = "logit"))
    
    cens_w <- tv_df %>%
      mutate(
        num_prob = predict(num_mod, newdata = ., type = "response"),
        den_prob = predict(den_mod, newdata = .,type = "response"),
        # stabilized weight
        sw_test = ifelse(tsh_in_interval
                         ,num_prob/den_prob, 
                         (1-num_prob)/(1-den_prob))
      ) %>%
      group_by(tv_id) %>%
      arrange(tstart, tstop, .by_group = TRUE) %>%
      mutate(sw_test_cum = cumprod(sw_test)) %>%
      ungroup() %>%
      mutate(stb_weights = pmin(pmax(sw_test_cum, quantile(sw_test_cum, 0.01)),
                                quantile(sw_test_cum, 0.99)))
    
    message("IPOW calculated")
    
    cohort_tv <- tv_df %>%
      left_join(cens_w %>% select(tv_id, tstart, tstop, stb_weights), 
                by = c("tv_id", "tstart", "tstop")) %>%
      filter(tsh_status, !is.na(time)) %>%
      droplevels()
    
    ### finalize cohort ----
    cohort <- cohort_tv %>%
      group_by(tv_id) %>%
      slice_min(tstart) %>%
      ungroup()
    
    ex_sum <- paste0("A total of ",nrow(cohort_int)-nrow(cohort), " (", round(100*(nrow(cohort_int)-nrow(cohort))/nrow(cohort_int),1),"%) dropped")
    message(ex_sum)
    cohort_sum <- paste(nrow(cohort), "pregnancies to", length(unique(cohort$id)), "women were included in analysis\n",
                        nrow(cohort[cohort$group == "Hemithyroidectomy",]), "pregnancies to",
                        length(unique(cohort[cohort$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                        nrow(cohort[cohort$group == "Control",]), "pregnancies to",
                        length(unique(cohort[cohort$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
    message(cohort_sum)
    
    return(cohort_tv)
    
  } else {
    ### Cohort df ----
    #### IPOW ----
    if (tpo) {
      cohort_int <- cohort_int %>%
        mutate(obs = preg_tsh_any & ex_any_tpo)
    } else {
      cohort_int <- cohort_int %>%
        mutate(obs = preg_tsh_any)
    }
    
    #numinator - probability being tested given exposure
    num_mod <- glm(obs ~ group,
                   data = cohort_int,                 
                   family = binomial(link = "logit"))
    # denominator
    den_mod <- glm(obs ~ group + dmg_country_of_birth + dmg_district +
                     dmg_periphery + dmg_ses + 
                     med_celiac + med_lupus + med_ra + med_cvd +
                     preg_age + preg_year + preg_counter + preg_prev_abortion,
                   data =cohort_int,
                   family = binomial(link = "logit"))
    
    cens_w <- cohort_int %>%
      mutate(
        num_prob = predict(num_mod, newdata = ., type = "response"),
        den_prob = predict(den_mod, newdata = .,type = "response"),
        # stabilized weight
        stab_weight = num_prob/den_prob
      ) %>%
      transmute(
        id, preg_counter,
        cens_weight = pmin(pmax(stab_weight, quantile(stab_weight, 0.01)),
                           quantile(stab_weight, 0.99)))
    
    message("Censors weight created")
    
    
    cohort_int %>%
      filter(!obs) %>%
      nrow() -> ex_outcome_num
    
    ex_outcome_filter <- paste0(ex_outcome_num, " (", round(100*ex_outcome_num/nrow(cohort_int),1), 
                                "%) did not preform TSH test during pregnancy")
    
    message(ex_outcome_filter)
    
    cohort <- cohort_int %>%
      left_join(cens_w, by = c("id", "preg_counter")) %>%
      filter(obs) %>%
      mutate(tv_id = paste(id, preg_counter, sep = "-")) %>%
      droplevels()
    
    #### finalize cohort ----
    ex_sum <- paste0("A total of ",nrow(cohort_int)-nrow(cohort), " (", round(100*(nrow(cohort_int)-nrow(cohort))/nrow(cohort_int),1),"%) dropped")
    message(ex_sum)
    cohort_sum <- paste(nrow(cohort), "pregnancies to", length(unique(cohort$id)), "women were included in analysis\n",
                        nrow(cohort[cohort$group == "Hemithyroidectomy",]), "pregnancies to",
                        length(unique(cohort[cohort$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                        nrow(cohort[cohort$group == "Control",]), "pregnancies to",
                        length(unique(cohort[cohort$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
    message(cohort_sum)
    
    return(cohort)
  }
}

# ============================================================================ #
# Matching Tables --------------------------------------------------------------
# ============================================================================ #
match_table <- function(df1, df2, vars1, vars2 = vars1,
                        group_labels = c("Pregnancies after hemi-thyroidectomy", 
                                         "General population pregnancies"),
                        matched = TRUE,
                        label_list = NULL,
                        value_list = NULL,
                        dig = 1,
                        type_list = NULL,
                        statistic_list = NULL,
                        group = "group", 
                        tabs = c("**Pre-Match**", "**Post-Match**"),
                        tbl_name = NULL) {
  df1 %>% 
    select(all_of(vars1)) %>%
    mutate(group = factor(ifelse(group == "Hemithyroidectomy", group_labels[1], group_labels[2]))) %>%
    droplevels() %>%
    #  rename_all(function(x) sapply (x, label_get, USE.NAMES = FALSE)) %>%
    tbl_summary(by = group,
                label = label_list,
                type = type_list,
                digits = everything() ~ dig,
                value = value_list,
                statistic = statistic_list,
                missing = "no") %>%
    add_p() -> t_1
  
  df2 %>% 
    select(all_of(vars2)) %>%
    mutate(group = factor(ifelse(group == "Hemithyroidectomy", group_labels[1], group_labels[2]))) %>%
    droplevels() %>%
    # rename_all(function(x) sapply (x, label_get, USE.NAMES = FALSE)) %>%
    tbl_summary(by = group,
                label = label_list,
                type = type_list,
                digits = everything() ~ dig,
                value = value_list,
                statistic = statistic_list,
                missing = "no") -> t_2
  
  if (matched) {
    tibble(vars = t_2$table_body$variable,
           test = sapply(vars, function(x) {case_when(
             is.numeric(df2[[x]]) ~ "Repeated measures ANOVA",
             length(unique(df2[[x]])) > 1 ~ "Conditional logistic regression")}),
           p_val = NA) -> t_2_p
    
    for(i in 1:length(t_2_p$vars)) {
      if (is.numeric(df2[[t_2_p$vars[i]]])) {
        t_2_p$p_val[i] <- round(rstatix::anova_test(data = df2, dv = t_2_p$vars[i], 
                                                    between = group, wid = subclass)$p,3)
        
      } else if (length(unique(df2[[t_2_p$vars[i]]])) > 1) {
        
        tryCatch({
          t_2_p$p_val[i] <- round(summary(survival::clogit(as.numeric(df2$group) ~ df2[[t_2_p$vars[i]]] + strata(df2$subclass),
                                                           data = df2))$waldtest[[3]],3)
        },
        error = function(e) {NA})
        
        
      } 
    }
    tbl_merge(tbls = list(
      t_1,
      t_2 %>% 
        modify_table_body(
          ~.x %>% dplyr::mutate(p_val = t_2_p$p_val)
        ) %>%
        modify_header(p_val = "**p-value**")),
      tab_spanner = tabs) -> tbl
  } else {
    tbl_merge(tbls = list(t_1,t_2),
              tab_spanner = tabs) -> tbl
  }
  
  return(tbl)
}


match_tbl_1 <- function(df1,df2) {
  match_table(
    df1, 
    df2,
    vars1 = c("group", "dmg_country_of_birth", "dmg_periphery", "dmg_district",
              "dmg_ses", "med_celiac", "med_lupus","med_ra", "med_cvd",
              "preg_age", "preg_counter", "preg_prev_abortion"),
    label_list = list(
      dmg_country_of_birth ~ "Born outside Israel", 
      dmg_periphery ~ "Reside in the periphery",
      dmg_district ~ "District",
      dmg_ses ~ "Socioeconomic status",
      med_celiac ~ "Celiac",
      med_lupus ~ "Lupus",
      med_ra ~  "RA",
      med_cvd ~ "Cardiovascular disease",
      preg_age ~ "Age at pregnancy",
      preg_counter ~ "Gravity (n)", 
      preg_prev_abortion ~ "Previous abortions (n)"
    ),
    type_list = list(c(preg_prev_abortion,preg_counter) ~ 'continuous2'),
    statistic_list = list(all_continuous2() ~ c(
      "{mean} ({sd})",
      "{median} ({p25}, {p75})"
    )),
    value_list = list(
      dmg_country_of_birth ~ "Outside-Israel",
      dmg_periphery ~ "Peripheral"
    )
  )
}

match_tbl_2 <- function(df1,df2) {
  match_table(
    df1, 
    df2,
    vars1 = c("group", 
              "preg_tsh_count", "preg_tsh_high_any", "preg_thyroid_med_any",
              "outcome_hypo", "preg_tsh_T1_status", "preg_tsh_T1_high",
              "preg_tsh_T2_status", "preg_tsh_T2_high", "preg_tsh_T3_status",
              "preg_tsh_T3_high", "preg_infant_birth_week", "preg_abortion",
              "outcome", "outcome_birth"),
    label_list = list(
      preg_tsh_count ~ "TSH tests in pregnancy (n)", 
      preg_tsh_high_any ~ "Elevated TSH in pregnancy",
      preg_thyroid_med_any ~ "Purchased HRT during pregnancy",
      outcome_hypo ~ "Gestational hypo",
      preg_tsh_T1_status ~ "Preformed TSH in the first trimester", 
      preg_tsh_T1_high ~ "High TSH in the first trimester",
      preg_tsh_T2_status ~ "Preformed TSH in the second trimester", 
      preg_tsh_T2_high ~ "High TSH in the second trimester",
      preg_tsh_T3_status ~ "Preformed TSH in the third trimester",
      preg_tsh_T3_high ~ "High TSH in the third trimester",
      preg_abortion ~ "Abortion",
      preg_infant_birth_week ~ "Infant birth week",
      outcome ~ "Premature birth or abortion", 
      outcome_birth ~ "Pregnancy outcome"
    )
  )
}

# ============================================================================ #
# Outcome Models ---------------------------------------------------------------
# ============================================================================ #
gee_fit <- function(df, 
                    outcome = "outcome_hypo", 
                    cor = "exchangeable",
                    id_var = "id",
                    gr = "group", 
                    covs = c("dmg_country_of_birth", "dmg_district", 
                             "dmg_periphery", "dmg_ses", "med_celiac", "med_cvd",# "med_dm", 
                             "preg_age", "preg_prev_abortion"),
                    weight_var = "cens_weight",
                    std_err = "san.se") {
  
  covs <- c(gr, covs)
  df <- df %>%
    mutate(outcome_hypo = as.numeric(case_when(
      outcome_hypo == "Normal" ~ 0,
      TRUE ~ 1)))
  
  formula <- as.formula(paste(outcome,
                              "~",
                              paste(covs, collapse = " + ")))
  
  geeglm(
    formula,
    data = df,
    id = df[[id_var]],
    family = binomial,
    corstr = cor,
    weights = df[[weight_var]],
    std.err = "san.se"
  )
}

cox_fit <- function(df, 
                    outcome = "event", 
                    cor = "exchangeable",
                    id_var = "tv_id",
                    covs = c("group * tri_2", "preg_thy", "cluster(id)","strata(subclass)"),
                    weight_var = "stb_weights",
                    std_err = "san.se") {
  
  
  formula <- as.formula(paste("Surv(tstart, tstop,",outcome,
                              ") ~",
                              paste(covs, collapse = " + ")))
  
  
  coxph(formula,
        weights = df[[weight_var]],
        robust = TRUE,
        id = df[[id_var]],
        data = df)
}

forest_data <- function(gh_model, pb_model) {
  bind_rows(broom::tidy(gh_model, exponentiate = TRUE, conf.int = TRUE),
            broom::tidy(pb_model, exponentiate = TRUE, conf.int = TRUE),
            late_hr(pb_model)) %>%
    filter(term == "groupHemithyroidectomy") %>%
    transmute(
      Outcome = c("Gestational Hypothyroidism","Early pregnancy loss","Premature birth or abortion"),
      Exposure = sum(gh_model$data$group == "Hemithyroidectomy"),
      Control = sum(gh_model$data$group == "Control"),
      or = estimate,
      ci_low = conf.low,
      ci_high = conf.high,
      ` ` = paste(rep(" ", 20), collapse = " "),
      `aOR (95% CI)` = paste0(round(or, 1),
                              " (",round(conf.low, 1)," - ", round(conf.high, 1),")"),
      `P-value` = case_when(
        p.value >= 0.01 ~ as.character(round(p.value, 2)),
        TRUE ~ "<0.01")
    )
}

forest_plot <- function(data) {
  forest(data[,c(1:3,7:9)],
         est = data$or,
         lower = data$ci_low,
         upper = data$ci_high,
         ref_line = 1,
         xlim = c(0.5,5),
         ticks_at = seq(0.5,3.5,0.5),
         ci_column = 4,
         theme = forest_theme(base_size = 12,
                              refline_gp = gpar(col = "red",lty = "dashed"),
                              arrow_type = "closed"))
}

late_hr <- function(model, var = "groupHemithyroidectomy") {
  b <- coef(model)
  v <- vcov(model)
  var_tri = ifelse(paste0(var, ":tri_2") %in% names(b), paste0(var, ":tri_2"), paste0("tri_2:",var))
  b1 <- b[var]
  b2 <- b[var_tri]
  b_late <- b1 + b2
  se_late <- sqrt(v[var, var] + 
                    v[var_tri,var_tri] +
                    2*v[var,var_tri])
  
  z_late <- b_late/se_late
  p_late <- 2*pnorm(abs(z_late), lower.tail = FALSE)
  
  hr_late <- round(exp(b_late),4)
  lcl_late <- round(exp(b_late-1.96*se_late),4)
  #lcl_late <- ifelse(lcl_late >= 1, 1.001,  round(lcl_late,4))
  ucl_late <- round(exp(b_late+1.96*se_late),4)
  
  tibble(
    term = var,
    estimate = hr_late, 
    p.value = round(p_late, 4),
    conf.low = lcl_late,
    conf.high = ucl_late
  )
}

plot_spline_hr <- function(data, model, df = 2) {
  event_time <- sort(unique(data$tstop[data$event == 1]))
  t_grid <- seq(min(event_time), max(event_time), length.out = 100)
  
  basis_obj <- ns(event_time, df = df)
  spline_basis <- ns(t_grid,
                     knots = attr(basis_obj, "knots"),
                     Boundary.knots = attr(basis_obj, "Boundary.knots"))
  
  coef_m <- coef(model)[1:(df+1)]
  vcov_m <- vcov(model)[1:(df+1),1:(df+1)]
  x_m <- cbind(1, spline_basis)
  log_hr <- x_m %*% coef_m
  se_log_hr <- sqrt(diag(x_m %*% vcov_m %*% t(x_m)))
  
  plot_data <- tibble(
    time = t_grid,
    log_hr = log_hr[,1],
    se_log_hr = se_log_hr
  ) %>%
    mutate(hr = exp(log_hr),
           lci = exp(log_hr - 1.96*se_log_hr),
           uci = exp(log_hr + 1.96*se_log_hr))
  
  plot_data %>%
    ggplot(aes(time, hr)) +
    geom_line(linewidth = 1.2, color = "skyblue4") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_ribbon(aes(ymin =lci, ymax = uci), alpha = 0.2, fill = "skyblue1") + 
    scale_x_continuous(breaks = seq(6,42, by = 6)) +
    scale_y_continuous(transform  = "log10") +
    labs(
      x = "Gesstational age",
      y = "HR (log transformed)"
    ) + 
    theme_minimal()
}

# ============================================================================ #
# Revision / Sensitivity Helpers ----------------------------------------------
# ============================================================================ #
apply_repeat_rules <- function(cohort_unfilter, 
                               outcome = "tsh",
                               remove_past = FALSE,
                               thy_ca = FALSE,
                               tpo = FALSE,
                               hypo_first = 4,
                               hypo_sec_third = 4,
                               preg_year_high = 2023,
                               preg_year_low = 2002) {
  unfiltered_sum <- paste("There were a total of", nrow(cohort_unfilter), "pregnancies to",length(unique(cohort_unfilter$id)),
                          "women between", preg_year_low, "to",preg_year_high, "\n",
                          nrow(cohort_unfilter[cohort_unfilter$group == "Hemithyroidectomy",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                          nrow(cohort_unfilter[cohort_unfilter$group == "Control",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
  message(paste(unfiltered_sum, "\nOf them:"))
  
  ## Exclusion criteria ####
  cohort_unfilter %>%
    filter(ex_thyroid_med_first) %>%
    nrow() -> ex_thyroid_med_num
  ex_thyroid_sum <- paste0(ex_thyroid_med_num, " (", round(100*ex_thyroid_med_num/nrow(cohort_unfilter),1), 
                           "%) purchased thyroid replecment hormones before the first pregnancy")
  message(ex_thyroid_sum)
  
  cohort_unfilter %>%
    filter(ex_high_tsh) %>%
    nrow() -> ex_high_tsh_num
  
  ex_tsh_sum <- paste0(ex_high_tsh_num, " (", round(100*ex_high_tsh_num/nrow(cohort_unfilter),1), 
                       "%) had high TSH")
  message(ex_tsh_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t4) %>%
    nrow() -> ex_low_t4_num
  ex_t4_sum <- paste0(ex_low_t4_num, " (", round(100*ex_low_t4_num/nrow(cohort_unfilter),1), 
                      "%) had low T4")
  message(ex_t4_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t3) %>%
    nrow() -> ex_low_t3_num
  ex_t3_sum <- paste0(ex_low_t3_num, " (", round(100*ex_low_t3_num/nrow(cohort_unfilter),1), 
                      "%) had low T3")
  message(ex_t3_sum)
  
  
  cohort_unfilter %>%
    filter(is.na(dmg_ses) | is.na(dmg_periphery) | is.na(dmg_district)) %>%
    nrow() -> ex_missing_data_num
  ex_miss_sum <- paste0(ex_missing_data_num, " (", round(100*ex_missing_data_num/nrow(cohort_unfilter),1), 
                        "%) had missing demograph data")
  message(ex_miss_sum)
  
  cohort_unfilter %>%
    filter(is.na(time)) %>%
    nrow() -> ex_missing_preg_data_num
  ex_miss_preg_sum <- paste0(ex_missing_preg_data_num, " (", round(100*ex_missing_preg_data_num/nrow(cohort_unfilter),1), 
                             "%) had missing pregnancy data")
  message(ex_miss_preg_sum)
  
  ## Final cohort ####
  if (remove_past) {
    cohort_unfilter %>%
      filter(ex_prev_preg_hypo) %>%
      nrow() -> ex_prev_preg_hypo_num
    ex_hypo_sum <- paste0(ex_prev_preg_hypo_num, " (", round(100*ex_prev_preg_hypo_num/nrow(cohort_unfilter),1), 
                          "%) had previous pregnancy hypothyroidism")
    message(ex_hypo_sum)
    
    cohort_int <- cohort_unfilter %>%
      filter(
        !ex_prev_preg_hypo | is.na(ex_prev_preg_hypo)
      )
  } else {
    ex_hypo_sum <- "Previous pregnancy hypothyroidism were not removed"
    message(ex_hypo_sum)
    cohort_int <- cohort_unfilter
  }
  
  if (tpo) {
    cohort_unfilter %>%
      filter(ex_high_tpo) %>%
      nrow() -> ex_high_tpo_num
    ex_high_tpo_sum <- paste0(ex_high_tpo_num, " (", round(100*ex_high_tpo_num/nrow(cohort_unfilter),1), 
                              "%) had high TPO prior to pregnancy")
    message(ex_high_tpo_sum)
    
    cohort_int <- cohort_int %>%
      filter(
        !ex_high_tpo | is.na(ex_high_tpo)
      )
  } else {
    ex_high_tpo_sum <- "Previous high TPO were not removed"
    message(ex_high_tpo_sum)
  }
  
  cohort_unfilter %>%
    filter(ex_ca) %>%  
    nrow() -> ex_ca_num
  
  if (thy_ca) {
    cohort_unfilter %>%
      filter(ex_ca_thy) %>%  
      nrow() -> ex_ca_thy_num
    
    ex_ca_sum <- paste0(ex_ca_num, " (", round(100*ex_ca_num/nrow(cohort_unfilter),1), 
                        "%) had history of malignancy with ", ex_ca_thy_num,
                        " (", round(100*ex_ca_thy_num/nrow(cohort_unfilter),1), 
                        "%) had history of thyroid malignancy")
    message(ex_ca_sum)
    
    cohort_int <- cohort_int %>%
      filter(
        !ex_ca | ex_ca_thy,
      )
    
  } else {
    ex_ca_sum <- paste0(ex_ca_num, " (", round(100*ex_ca_num/nrow(cohort_unfilter),1), 
                        "%) had history of malignancy ")
    message(ex_ca_sum)
    cohort_int <- cohort_int %>%
      filter(
        !ex_ca,
      )
  }
  
  cohort_int <- cohort_int %>%
    filter(
      !ex_thyroid_med_first | is.na(ex_thyroid_med_first),
      !ex_high_tsh | is.na(ex_high_tsh),
      !ex_low_t4 | is.na(ex_low_t4),
      !ex_low_t3 | is.na(ex_low_t3),
      !is.na(dmg_ses),
      !is.na(dmg_periphery),
      !is.na(dmg_district),
      !is.na(time)
    ) %>%
    droplevels() %>%
    mutate(id = as.numeric(id))
  
  
  mid_ex_sum <- paste0("A total of ",nrow(cohort_unfilter)-nrow(cohort_int), " (", round(100*(nrow(cohort_unfilter)-nrow(cohort_int))/nrow(cohort_unfilter),1),"%) dropped")
  message(mid_ex_sum)
  
  mid_cohort_sum <- paste(nrow(cohort_int), "pregnancies to", length(unique(cohort_int$id)), "women were included in analysis\n",
                          nrow(cohort_int[cohort_int$group == "Hemithyroidectomy",]), "pregnancies to",
                          length(unique(cohort_int[cohort_int$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                          nrow(cohort_int[cohort_int$group == "Control",]), "pregnancies to",
                          length(unique(cohort_int[cohort_int$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
  message(mid_cohort_sum)
  
  
  
  cohort_int %>%
    filter(!preg_tsh_any) %>%
    nrow() -> ex_outcome_num
  
  ex_outcome_filter <- paste0(ex_outcome_num, " (", round(100*ex_outcome_num/nrow(cohort_int),1), 
                              "%) did not preform TSH test during pregnancy")
  
  message(ex_outcome_filter)
  
  cohort <- cohort_int %>%
    filter(preg_tsh_any) %>%
    droplevels()
  
  # finalize cohort ####
  ex_sum <- paste0("A total of ",nrow(cohort_int)-nrow(cohort), " (", round(100*(nrow(cohort_int)-nrow(cohort))/nrow(cohort_int),1),"%) dropped")
  message(ex_sum)
  cohort_sum <- paste(nrow(cohort), "pregnancies to", length(unique(cohort$id)), "women were included in analysis\n",
                      nrow(cohort[cohort$group == "Hemithyroidectomy",]), "pregnancies to",
                      length(unique(cohort[cohort$group == "Hemithyroidectomy",]$id)), "to women after hemi-thyroidectomy and",
                      nrow(cohort[cohort$group == "Control",]), "pregnancies to",
                      length(unique(cohort[cohort$group == "Control",]$id)), "to women with no history of hemi-thyroidectomy")
  message(cohort_sum)
  
  cohort <- cohort %>%
    filter(group == "Hemithyroidectomy") %>%
    group_by(id) %>%
    mutate(total_preg_n = n()) %>%
    ungroup()
  
  cohort %>%
    group_by(total_preg_n) %>%
    summarise(t_n = length(unique(id)), 
              .groups = "drop") %>%
    mutate(p = 100*t_n/sum(t_n)) %>%
    print(n=10)
  
  cohort <- cohort %>%
    filter(total_preg_n > 1) %>%
    group_by(id) %>%
    arrange(preg_last_menstruation_date, .by_group = TRUE) %>%
    mutate(
      preg_n = row_number()) %>% 
    ungroup() %>%
    filter(preg_n <= 3) %>%
    
    return(cohort)
}

# ============================================================================ #
# Thyroid Function Surveillance Helpers ----------------------------------------
# ============================================================================ #
# These helpers preserve legacy behavior used by `01 - pregnancy surv.R`.
# The old `create_cohort()` name conflicts with the newer pregnancy-outcomes
# helper above, so the surveillance version is exposed as
# `create_surveillance_cohort()` and used only by the surveillance script.

print.cohort <- function(x) {
  cat(x$print)
}

summary.cohort <- function(x) {
  cat(paste0(x$unfiltered_sum,"\n",x$summary, "\n", x$cohort_sum))
}

## Surveillance cohort creation ----
create_surveillance_cohort <- function(df,
                          hypo_first = 2.5,
                          hypo_sec_third = 4,
                          preg_year_high = 2023,
                          preg_year_low = 2002,
                          remove_past = TRUE,
                          object_name = "cohort") {
  
  
  anti_thyroid_med <- c("PROPYLTHIOCIL 50MG 30TAB (20764)","MERCAPTIZOL 20MG 20TAB (1304)",
                        "SOLGAR KELP VEGICAPS 520 (43624)", "MERCAPTIZOLE 20MG 30TAB (19705)",
                        "METHIMAZOLE TAB 5MG (100) (35705)", "METHIMAZOLE 5MG 100TAB (91994)",
                        "METHIMAZOLE 5MG 100TAB (91994)", "PROPYLTHIOURACIL 50MG 56 TAB (94098)",  
                        "METHIZOL SD 20MG 100TAB (93971)", "METIBASOL 5MG 60TAB (93875)")
  ## Clean data ####
  cohort_unfilter_int <- df %>%
    janitor::clean_names() %>%
    mutate(celiac_diagnosis = !is.na(match_celiac_diag_diagnosis_code_key),
           celiac_tga_code = match_celiac_tga_interpretation_code  %in% c("-","100 U/mllarger than"),
           celiac_tga_num = match_celiac_tga_numeric_results > match_celiac_tga_range_high,
           celiac_gl_code = match_celiac_glia_interpretation_code   %in% c("-","240 U/mLlarger than"),
           celiac_gl_num = match_celiac_glia_numeric_results > match_celiac_glia_range_high,
           preg_tsh = !is.na(preg_tsh_res_first) | !is.na(preg_tsh_res_sec) | !is.na(preg_tsh_res_third),
           preg_tsh_max = pmax(preg_tsh_res_first,preg_tsh_res_sec,preg_tsh_res_third, na.rm = TRUE), #NEW
           preg_tsh_mean = ifelse((!is.na(preg_tsh_res_first)|!is.na(preg_tsh_res_sec)|!is.na(preg_tsh_res_third)),
                                  mean(preg_tsh_res_first,preg_tsh_res_sec,preg_tsh_res_third, na.rm = TRUE),
                                  NA),
           preg_tsh_med = ifelse((!is.na(preg_tsh_res_first)|!is.na(preg_tsh_res_sec)|!is.na(preg_tsh_res_third)),
                  median(preg_tsh_res_first,preg_tsh_res_sec,preg_tsh_res_third, na.rm = TRUE),
                  NA),
           preg_tsh_high_tri = case_when(
             !is.na(preg_tsh_res_first) & (preg_tsh_res_first > hypo_first) ~ 1,
             !is.na(preg_tsh_res_sec) & (preg_tsh_res_sec > hypo_sec_third) ~ 2,
             !is.na(preg_tsh_res_third) & (preg_tsh_res_third > hypo_sec_third) ~ 3
           ),
           preg_tsh_high = case_when(
             preg_tsh ~ !is.na(preg_tsh_high_tri),
             !preg_tsh ~ NA),
           preg_time = round(case_when(
             preg_total_infant_number_in_birth == 0 ~ as.numeric(difftime(preg_pregnancy_end_date, preg_last_menstruation_date,
                                                                          units = "week")),
             preg_infant_birth_week > 45 | preg_infant_birth_week < 24 ~ as.numeric(difftime(preg_infant_birth_date, preg_last_menstruation_date,
                                                                                             units = "week")),
             TRUE ~ preg_infant_birth_week
           )),
           preg_time = case_when(
             preg_time > 45 ~ NA,
             preg_time < 0 ~ NA,
             preg_total_infant_number_in_birth > 0 & preg_time < 24 ~ NA,
             TRUE ~ preg_time
           ),
           preg_tpo = case_when(
             preg_tpo_time <= preg_time*7 ~ preg_tpo,
             TRUE ~ NA),
           preg_thyroglob = case_when(
             preg_thyroglob_time <= preg_time*7 ~ preg_thyroglob,
             TRUE ~ NA),
           preg_ft4 = case_when(
             preg_ft4_time <= preg_time*7 ~ preg_ft4,
             TRUE ~ NA),
           preg_thyroid_med = case_when(
             is.na(preg_thyroid_med_dispense_date_days) ~ FALSE,
             preg_thyroid_med_name %in% anti_thyroid_med ~ FALSE,
             preg_thyroid_med_dispense_date_days <= preg_time*7 ~ TRUE,
             TRUE ~ FALSE),
           preg_hypo = preg_tsh_high | preg_thyroid_med) %>%
    filter(!(preg_exit_reason_desc%in% c("Disenrollment", "Manually cancled from pregnancy registry"))) %>%
    arrange(id, preg_age) %>%
    group_by(id) %>%
    mutate(preg_counter = rank(preg_age),
           ex_prev_preg_hypo = lag(cumsum(preg_hypo), default = 0),
           preg_prev_abortion = lag(cumsum(preg_total_infant_number_in_birth == 0), default = 0)) %>%
    ungroup() 
  
  cohort_unfilter_int %>%
    select(hemi_thy_hosp_procedure_code, hemi_thy_mhs_procedure_code,
           hemi_thy_mhs_copy_diagnosis_code,
           hemi_thy_hosp_procedure, hemi_thy_mhs_procedure,
           hemi_thy_mhs_copy_diagnosis, ex_thyroid_med) %>%
    pivot_longer(cols = c(hemi_thy_hosp_procedure_code, hemi_thy_mhs_procedure_code,
                          hemi_thy_mhs_copy_diagnosis_code,
                          hemi_thy_hosp_procedure, hemi_thy_mhs_procedure,
                          hemi_thy_mhs_copy_diagnosis, ex_thyroid_med),
                 values_drop_na = TRUE,
                 values_transform = as.character) %>%
    group_by(name, value) %>%
    summarise(n = n(),
              .groups = "drop") %>%
    arrange(name, desc(n)) -> code_list
  
  
  cohort_unfilter <- cohort_unfilter_int%>%
    transmute(id,
              dmg_country_of_birth = factor(ifelse(dmg_country_of_birth == "Israel", "Israel", "Outside-Israel")),
              dmg_periphery = factor(ifelse(dmg_periphery == "UNMAPPED_CODE", NA, dmg_periphery)), 
              dmg_district = factor(case_when(
                dmg_district == "UNMAPPED_CODE" ~ NA, 
                dmg_district == "Unknown" ~ NA, 
                str_detect(dmg_district,"Maccabi Headquarters") ~ "Center",
                TRUE ~ dmg_district)),
              dmg_ses = factor(case_when(
                dmg_socioeconomic_status_points <=4 ~ "Low",
                dmg_socioeconomic_status_points <=7 ~ "Mediun",
                dmg_socioeconomic_status_points <=10 ~ "High"),
                levels = c("Low","Mediun","High")),
              med_celiac = celiac_diagnosis | celiac_tga_code | celiac_gl_code,
              med_lupus = !is.na(match_lupus_diagnosis_code_key),
              med_ra = !is.na(match_ra_diagnosis_code_key),
              med_dm = !is.na(match_dm1_disease_code),
              med_ra = !is.na(match_ra_diagnosis_code_key),
              ex_low_t4 = ex_t4_min_numeric_results < ex_t4_min_range_low, 
              ex_low_t3 = ex_t3_min_numeric_results < ex_t3_min_range_low,
              ex_high_tsh = ex_tsh_max_numeric_results > ex_tsh_max_range_high,
              ex_thyroid_med = !is.na(ex_thyroid_med),
              ex_prev_preg_hypo = ex_prev_preg_hypo > 0,
              group = factor(ifelse(is.na(hemi_thyroid), 0, 1)),
              hemi_thy_hosp_procedure_code,
              hemi_thy_hosp_procedure,
              #hemi_group = !is.na(hemi_thy_hosp_procedure_code) | !is.na(hemi_thy_mhs_procedure_code) | !is.na(hemi_thy_mhs_copy_diagnosis_code),
              preg_age,preg_counter,preg_prev_abortion,
              preg_year = year(preg_last_menstruation_date),
              preg_year_cat = factor(ifelse(preg_year < 2018, 
                                            "**Pre-2018**", 
                                            "**Post-2018**"),
                                     levels = c("**Pre-2018**","**Post-2018**")),
              preg_abortion = preg_total_infant_number_in_birth == 0, #TODO Change
              preg_high_risk = !is.na(preg_high_risk_pregnancy_entry_date),
              preg_infant_birth_week = ifelse(preg_total_infant_number_in_birth == 0, NA,
                                              preg_infant_birth_week),
              preg_infant_birth_week_cat = factor(case_when(
                preg_infant_birth_week >= 37 ~ ">=37",
                preg_infant_birth_week < 37 & preg_infant_birth_week >= 34 ~ "34-36",
                preg_infant_birth_week < 34 & preg_infant_birth_week >= 32 ~ "32-33",
                preg_infant_birth_week < 32 & preg_infant_birth_week >= 28 ~ "28-31",
                preg_infant_birth_week < 28 ~ "<28"
              ), levels = c("<28", "28-31", "32-33", "34-36", ">=37")),
              preg_infant_birth_date,preg_last_menstruation_date, dmg_birth_date,preg_pregnancy_end_date,
              preg_time,
              preg_infant_number = preg_total_infant_number_in_birth,
              preg_outcome = factor(case_when(
                preg_exit_reason_group == "Unknown" ~ NA_character_,
                preg_exit_reason_group == "Birth" & preg_time >= 37 ~ "Birth on time",
                preg_exit_reason_group == "Birth" ~ "Premature birth",
                preg_exit_reason_desc == "Initiated abortion" ~ "Initiated abortion",
                preg_exit_reason_desc == "Late miscarriage" ~ "Late miscarriage & Stillbirth",
                preg_exit_reason_group == "Stillbirth" ~ "Late miscarriage & Stillbirth",
                TRUE ~ preg_exit_reason_group),
                levels = c("Birth on time","Premature birth","Initiated abortion","Late miscarriage & Stillbirth","Abortion")
              ),
              preg_exit_reason = factor(preg_exit_reason_desc), preg_pregnancy_end_date,
              preg_tsh, 
              preg_tsh_max,
              pre_preg_tpo = !is.na(ex_tpo_max_numeric_results),
              pre_preg_tpo_high = ifelse(pre_preg_tpo, ex_tpo_max_numeric_results > ex_tpo_max_range_high, NA),
              pre_preg_tpo_time = ex_tpo_max_collection_date_days_from_reference,
              pre_preg_thyroglob = !is.na(ex_thyroglob_max_numeric_results),
              pre_preg_thyroglob_high = ifelse(pre_preg_thyroglob, ex_thyroglob_max_numeric_results > ex_thyroglob_max_range_high, NA),
              pre_preg_thyroglob_time = ex_thyroglob_max_collection_date_days_from_reference,
              preg_tpo_high = preg_tpo > preg_tpo_range_high, 
              preg_tpo = !is.na(preg_tpo),
              preg_thyroglob_high = preg_thyroglob > preg_thyroglob_range_high, 
              preg_thyroglob = !is.na(preg_thyroglob),
              preg_ft4_res = preg_ft4,
              preg_ft4_low = preg_ft4 < preg_ft4_range_low, 
              preg_ft4 = !is.na(preg_ft4),
              preg_thyroid_med, 
              preg_tsh_tri_first = !is.na(preg_tsh_res_first_time), 
              preg_tsh_tri_first_res = preg_tsh_res_first,
              preg_tsh_tri_first_high = preg_tsh_res_first > hypo_first,
              preg_tsh_tri_sec = ifelse(preg_time > 12,!is.na(preg_tsh_res_sec_time),NA),
              preg_tsh_tri_sec_res = ifelse(preg_time > 12,preg_tsh_res_sec,NA),
              preg_tsh_tri_sec_high = preg_tsh_tri_sec_res > hypo_sec_third,
              preg_tsh_tri_third = ifelse(preg_time > 28,!is.na(preg_tsh_res_third_time),NA),
              preg_tsh_tri_third_res = ifelse(preg_time > 28,preg_tsh_res_third,NA),
              preg_tsh_tri_third_high = preg_tsh_tri_third_res > hypo_sec_third,
              preg_tsh_all = replace(preg_tsh_tri_first, is.na(preg_tsh_tri_first), FALSE) & replace(preg_tsh_tri_sec, is.na(preg_tsh_tri_sec), FALSE) & replace(preg_tsh_tri_third, is.na(preg_tsh_tri_third), FALSE),
              preg_tsh_high, preg_tsh_high_tri, 
              preg_tsh_count = preg_tsh_count_count,
              preg_endo_ref_count,
              preg_endo_count = preg_endo_com_count + preg_endo_hosp_count,
              outcome_hypo = factor(case_when(
                preg_thyroid_med ~ "Clinical",
                preg_tsh_high ~ "Sub-clinical",
                TRUE ~ "Normal"
              ), levels = c("Normal", "Sub-clinical", "Clinical"))) %>%
    filter(preg_year <= preg_year_high,
           preg_year >= preg_year_low)
  
  unfiltered_sum <- paste("There were a total of", nrow(cohort_unfilter), "pregnancies to",length(unique(cohort_unfilter$id)),
                          "women between", preg_year_low, "to",preg_year_high, "\n",
                          nrow(cohort_unfilter[cohort_unfilter$group == "1",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "1",]$id)), "to women after hemi-thyroidectomy and",
                          nrow(cohort_unfilter[cohort_unfilter$group == "0",]), "pregnancies to",
                          length(unique(cohort_unfilter[cohort_unfilter$group == "0",]$id)), "to women with no history of hemi-thyroidectomy")
  message(paste(unfiltered_sum, "\nOf them:"))
  
  ## Exclusion criteria ####
  cohort_unfilter %>%
    filter(ex_thyroid_med) %>%
    nrow() -> ex_thyroid_med_num
  ex_thyroid_sum <- paste0(ex_thyroid_med_num, " (", round(100*ex_thyroid_med_num/nrow(cohort_unfilter),1), 
                           "%) purchased thyroid replecment hormones")
  message(ex_thyroid_sum)
  
  cohort_unfilter %>%
    filter(ex_high_tsh) %>%
    nrow() -> ex_high_tsh_num
  ex_tsh_sum <- paste0(ex_high_tsh_num, " (", round(100*ex_high_tsh_num/nrow(cohort_unfilter),1), 
                       "%) had high TSH")
  message(ex_tsh_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t4) %>%
    nrow() -> ex_low_t4_num
  ex_t4_sum <- paste0(ex_low_t4_num, " (", round(100*ex_low_t4_num/nrow(cohort_unfilter),1), 
                      "%) had low T4")
  message(ex_t4_sum)
  
  cohort_unfilter %>%
    filter(ex_low_t3) %>%
    nrow() -> ex_low_t3_num
  ex_t3_sum <- paste0(ex_low_t3_num, " (", round(100*ex_low_t3_num/nrow(cohort_unfilter),1), 
                      "%) had low T3")
  message(ex_t3_sum)
  
  if (remove_past) {
    cohort_unfilter %>%
      filter(ex_prev_preg_hypo) %>%
      nrow() -> ex_prev_preg_hypo_num
    ex_hypo_sum <- paste0(ex_prev_preg_hypo_num, " (", round(100*ex_prev_preg_hypo_num/nrow(cohort_unfilter),1), 
                          "%) had previous pregnancy hypothyroidism")
    message(ex_hypo_sum)
  } else {
    ex_hypo_sum <- "Previous pregnancy hypothyroidism were not removed"
    message(ex_hypo_sum)
  }
  
  cohort_unfilter %>%
    filter(is.na(dmg_ses) | is.na(dmg_periphery) | is.na(dmg_district)) %>%
    nrow() -> ex_missing_data_num
  ex_miss_sum <- paste0(ex_missing_data_num, " (", round(100*ex_missing_data_num/nrow(cohort_unfilter),1), 
                        "%) had missing demograph data")
  message(ex_miss_sum)
  
  cohort_unfilter %>%
    filter(is.na(preg_time)) %>%
    nrow() -> ex_missing_preg_data_num
  ex_miss_preg_sum <- paste0(ex_missing_preg_data_num, " (", round(100*ex_missing_preg_data_num/nrow(cohort_unfilter),1), 
                             "%) had missing pregnancy data")
  message(ex_miss_preg_sum)
  
  ## Final cohort ####
  if (remove_past) {
    cohort <- cohort_unfilter %>%
      filter(
        !ex_thyroid_med | is.na(ex_thyroid_med),
        !ex_high_tsh | is.na(ex_high_tsh),
        !ex_low_t4 | is.na(ex_low_t4),
        !ex_low_t3 | is.na(ex_low_t3),
        !ex_prev_preg_hypo | is.na(ex_prev_preg_hypo),
        !is.na(dmg_ses),
        !is.na(dmg_periphery),
        !is.na(dmg_district),
        !is.na(preg_time)
      ) %>%
      droplevels() %>%
      mutate(id = as.numeric(id))
  } else {
    cohort <- cohort_unfilter %>%
      filter(
        !ex_thyroid_med | is.na(ex_thyroid_med),
        !ex_high_tsh | is.na(ex_high_tsh),
        !ex_low_t4 | is.na(ex_low_t4),
        !ex_low_t3 | is.na(ex_low_t3),
        !is.na(dmg_ses),
        !is.na(dmg_periphery),
        !is.na(dmg_district),
        !is.na(preg_time)
      ) %>%
      droplevels() %>%
      mutate(id = as.numeric(id))
  }
  
  ex_sum <- paste0("A total of ",nrow(cohort_unfilter)-nrow(cohort), " (", round(100*(nrow(cohort_unfilter)-nrow(cohort))/nrow(cohort_unfilter),1),"%) dropped")
  message(ex_sum)
  cohort_sum <- paste(nrow(cohort), "pregnancies to", length(unique(cohort$id)), "women were included in analysis\n",
                      nrow(cohort[cohort$group == "1",]), "pregnancies to",
                      length(unique(cohort[cohort$group == "1",]$id)), "to women after hemi-thyroidectomy and",
                      nrow(cohort[cohort$group == "0",]), "pregnancies to",
                      length(unique(cohort[cohort$group == "0",]$id)), "to women with no history of hemi-thyroidectomy")
  message(cohort_sum)
  
  # IPCW ####
  censor_model <- WeightIt::weightit(preg_tsh ~ factor(group) + dmg_country_of_birth + dmg_district + dmg_periphery + dmg_ses + 
                                       med_celiac + med_lupus + med_ra + med_dm + 
                                       preg_age + preg_year + preg_counter + preg_prev_abortion,
                                     data = cohort, method = "glm",
                                     stabilize = TRUE)
  
  censor_w <- tibble(
    id = cohort$id,
    preg_counter = cohort$preg_counter,
    cens_weight = censor_model$weights
  )
  
  cohort <- cohort %>%
    left_join(censor_w, by = c("id", "preg_counter"))
  
  message("Censors weight created")
  
  # finalize cohort ####
  cohort_summary <- paste(ex_thyroid_sum, "\n",
                          ex_tsh_sum, "\n", ex_t4_sum, "\n", ex_t3_sum, 
                          "\n", ex_hypo_sum, "\n",ex_miss_sum, "\n",
                          ex_miss_preg_sum, "\n", ex_sum)
  
  print_mes <- paste("A cohort for TSH bounds of:\n First trimester", 
                     hypo_first, "\nSecond and third trimester:", hypo_sec_third,
                     "\n A total of", nrow(cohort), "pregnancies in this cohort")
  
  cohort <- list(df = cohort, df_unfilter = cohort_unfilter,
                 ex_list = c(ex_thyroid_sum, ex_tsh_sum, ex_t4_sum, 
                             ex_t3_sum,ex_hypo_sum, ex_miss_sum, ex_miss_preg_sum,
                             ex_sum),
                 sum_list = c(unfiltered_sum, cohort_sum),
                 code_list = code_list,
                 summary = cohort_summary, print = print_mes)
  
  class(cohort) <- "cohort"
  
  assign(object_name, cohort, envir = .GlobalEnv)
}

## Surveillance figures ----
tsh_graph <- function(df, var, yl = c(-0.1,1), all = FALSE,
                      sm_meth = "gam", alph = 0.7, p_size = 2,col_pal = "Set1",
                      group_labels = c("Pregnancies after hemi-thyroidectomy", 
                                       "General population pregnancies")) {
  if (all) {
    # Legacy surveillance behavior: all-trimester summaries use the global
    # `cohort$df` object created by create_surveillance_cohort().
    sum_df <- cohort$df %>%
      mutate(group = factor(ifelse(group == 1, group_labels[1], group_labels[2])),
             preg_tsh_high = ifelse(preg_tsh_all, preg_tsh_high, NA)) %>%
      filter(!is.na(!!sym(var))) %>%
      group_by(!!sym(var), preg_year) %>%
      summarise(total = n(),
                n_test = sum(preg_tsh_all),
                p_test = mean(preg_tsh_all),
                ci_l = prop.test(n_test, total)$conf.int[1],
                ci_u = prop.test(n_test, total)$conf.int[2],
                n_high = sum(preg_tsh_high, na.rm = TRUE),
                p_high = mean(preg_tsh_high, na.rm = TRUE),
                ci_l_high = ifelse(n_high>0,prop.test(n_high, n_test)$conf.int[1],NA_integer_),
                ci_u_high = ifelse(n_high>0,prop.test(n_high, n_test)$conf.int[2],NA_integer_),
                .groups = "drop") 
  } else {
    sum_df <- df %>%
      mutate(group = factor(ifelse(group == 1, group_labels[1], group_labels[2])),
             preg_tsh_high = ifelse(preg_tsh, preg_tsh_high, NA)) %>%
      filter(!is.na(!!sym(var))) %>%
      group_by(!!sym(var), preg_year) %>%
      summarise(total = n(),
                n_test = sum(preg_tsh),
                p_test = mean(preg_tsh),
                ci_l = prop.test(n_test, total)$conf.int[1],
                ci_u = prop.test(n_test, total)$conf.int[2],
                n_high = sum(preg_tsh_high, na.rm = TRUE),
                p_high = mean(preg_tsh_high, na.rm = TRUE),
                ci_l_high = ifelse(n_high>0,prop.test(n_high, n_test)$conf.int[1],NA_integer_),
                ci_u_high = ifelse(n_high>0,prop.test(n_high, n_test)$conf.int[2],NA_integer_),
                .groups = "drop") 
  }
  
  ggplot(sum_df, aes(x = preg_year, color = !!sym(var))) +
    # TSH test during pregnancy
    geom_point(aes(y = p_test), size = p_size, alpha = alph,
               position = position_dodge(width = 0.4), shape = 16) +
    geom_smooth(aes(y = p_test),se = FALSE, method = sm_meth,
                position = position_dodge(width = 0.4)) + 
    geom_errorbar(aes(ymin = ci_l, ymax = ci_u, color = !!sym(var)), width = 0.2,
                  position = position_dodge(width = 0.4)) +
    # High TSH results 
    geom_point(aes(y = p_high), size = p_size, alpha = alph,
               position = position_dodge(width = 0.6), shape = 17) +
    geom_smooth(aes(y = p_high),se = FALSE, method = sm_meth, linetype = "dashed",
                position = position_dodge(width = 0.6)) + 
    geom_errorbar(aes(ymin = ci_l_high, ymax = ci_u_high, color = !!sym(var)), width = 0.2,
                  linetype = "dashed", position = position_dodge(width = 0.6)) +
    #scale_color_brewer(palette = col_pal) +
    scale_color_grey(end = 0.5) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      name = "TSH tests during pregnancy (%)",
      sec.axis = sec_axis(~ .,#* max(sum_df$p_high) / max(sum_df$p_test),
                          name = "High TSH tests (%)",
                          labels = scales::percent_format(accuracy = 1))
    ) +
    labs(
      x = "Pregnancy year",
      color = ""
    ) +
    coord_cartesian(ylim = yl) +
    theme_minimal() +
    theme(legend.position = "bottom",
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 10))
}

## Surveillance summary tables ----
calc_new_p <- function(tbl, df, gr, str_w) {
  tibble(vars = tbl$table_body$variable,
         # test = sapply(vars, function(x) {case_when(
         #   is.numeric(df[[x]]) ~ "Repeated measures ANOVA",
         #   length(unique(df[[x]])) > 1 ~ "Conditional logistic regression")}),
         p_val = NA) %>%
    distinct() -> tbl_p
  
  for(i in 1:length(tbl_p$vars)) {
    form <- paste0(tbl_p$vars[i]," ~ ",gr," + preg_age + preg_year + dmg_periphery + dmg_district + dmg_country_of_birth + dmg_ses + (1|",str_w,")")
    if (is.numeric(df[[tbl_p$vars[i]]])) {
      tbl_p$p_val[i] <- round(anova(lmer(as.formula(form), 
                                         data = df))[[1,"Pr(>F)"]],3)
    } else if (length(unique(df[[tbl_p$vars[i]]])) > 1) {
      tbl_p$p_val[i] <- round(summary(glmer(as.formula(form),
                                            data = df, family = "binomial", 
                                            nAGQ = 0))$coefficients[2,"Pr(>|z|)"],3)
      
      # tbl_p$p_val[i] <- round(summary(survival::clogit(as.numeric(df[[tbl_p$vars[i]]]) ~ df[[gr]] + strata(df[[str_w]]),
      #                                                  data = df))$coefficients[5],3)
      
    } 
  }
  
  new_p <- tibble(vars = tbl$table_body$variable) %>%
    left_join(tbl_p, by = "vars")
  
  tbl %>% 
    modify_table_body(
      ~.x %>% dplyr::mutate(p_val = new_p$p_val)
    ) %>%
    modify_header(p_val = "**p-value**") -> new_tbl
  
  return(new_tbl)
}

sum_table <- function(df, vars,
                      group = "group",   
                      p_v = FALSE,
                      strat = "id",
                      label_list = NULL,
                      value_list = NULL,
                      type_list = NULL,
                      statistic_list = NULL,
                      group_labels = c("**Pregnancies after hemi-thyroidectomy**", 
                                       "**General population pregnancies**"),
                      dig = 1,
                      tbl_name = NULL) {
  
  df %>% 
    select(all_of(vars)) %>%
    mutate(group = factor(ifelse(group == 1, group_labels[1], group_labels[2]))) %>%
    droplevels() %>%
    tbl_summary(by = group,
                label = label_list,
                type = type_list,
                digits = everything() ~ dig,
                value = value_list,
                statistic = statistic_list,
                missing = "no") %>%
    add_overall() -> tbl
  
  if (p_v) {
    tbl <- calc_new_p(tbl, df, gr = group, str_w = strat)
  }
  
  return(tbl)
}

side_table <- function(df1, df2, vars,
                       group = "preg_year_cat",
                       p_correct_1 = TRUE,
                       p_correct_2 = TRUE,
                       strat = "id",
                       dig = 1,
                       label_list = NULL,
                       value_list = NULL,
                       type_list = NULL,
                       statistic_list = NULL,
                       tabs = c("**Pregnancies after hemi-thyroidectomy**",
                                "**General population pregnancies**"),
                       tbl_name = NULL) {
  
  df1 %>%
    select(all_of(vars)) %>%
    droplevels() %>%
    tbl_summary(by = group,
                label = label_list,
                type = type_list,
                digits = everything() ~ dig,
                value = value_list,
                statistic = statistic_list,
                missing = "no") -> t_1
  
  if (p_correct_1) {
    t_1 <- calc_new_p(t_1, df1, gr = group, str_w = strat)
  }
  
  df2 %>%
    select(all_of(vars)) %>%
    tbl_summary(by = group,
                label = label_list,
                type = type_list,
                digits = everything() ~ dig,
                value = value_list,
                statistic = statistic_list,
                missing = "no") -> t_2
  
  if (p_correct_2) {
    t_2 <- calc_new_p(t_2, df2, gr = group, str_w = strat)
  }
  
  tbl_merge(tbls = list(t_1,t_2),
            tab_spanner = tabs) -> tbl
  
  return(tbl)
}
