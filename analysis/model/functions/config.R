# Study and nation settings for the 3-year analysis of the SAP (V1.0, section 6.8).
# Change analysis settings here.
#
# Author/contact: Samantha Ip (hyi20@cam.ac.uk)

STUDY <- list(
  cutoff          = as.Date("1958-09-01"),  # eligible at 65 (z = 1) if born on or after this date
  nip_start       = as.Date("2023-09-01"),  # index date for ineligible adults
  age_date        = as.Date("2023-08-31"),  # date of the running variable's age, the cov_int_age check and the baseline table's age
  study_end       = as.Date("2026-08-31"),  # administrative study end
  induction_days  = 30L,                    # follow-up starts on day 31 (SAP Table 3), and dementia up to day 30 excludes the adult
  bandwidths      = c("2" = 2, "1.5" = 1.5, "1" = 1),  # analysis bandwidths: years on either side of the cutoff
  primary_bandwidth = "2",
  outcomes        = c(dementia = "out_date_dementia", hz = "out_date_hz"),
  primary_outcome = "dementia",
  strata          = c("All", "Female", "Male"),
  incidence_years = c(1, 2, 3),             # model-based incidence this many years from the start of follow-up (SAP 6.4.1)
  n_boot          = 1000L,                  # bootstrap samples for the effect of receipt
  max_boot_failed = 0.05,                   # CIs and SEs left missing above this share of failed samples
  seed            = 20261005L,
  min_dose_gap    = 28L,                    # days: a second RZV dose recorded sooner after the first is not counted
  min_flag_share  = 0.001,                  # comorbidity flags rarer than this define no subgroup (subgroup_flags())
  vaccination_split = "index"               # prior vaccination: before the index date (SAP 5.2.1.2), or "earliest" (README, convention 3)
)

# The estimates of delta, the uptake discontinuity, each a regression of receipt by the end of follow-up on
# the running variable, separate each side of the cutoff, with a triangular kernel (uptake_fit() in fuzzy_rd.R).
#   main       SAP 6.5.1: at least one dose, local linear within rdrobust's MSE-optimal bandwidth, capped at
#              the analysis bandwidth
#   quadratic  SAP 6.5.1 and 6.6 (i): at least one dose, local quadratic over the whole analysis bandwidth
#   two_doses  SAP 6.6 (iii): two doses (derive.R), local linear as for main
DELTAS <- list(
  main      = list(receipt = "vacc_by_end",      p = 1L, bandwidth = "mserd"),
  quadratic = list(receipt = "vacc_by_end",      p = 2L, bandwidth = "analysis"),
  two_doses = list(receipt = "two_doses_by_end", p = 1L, bandwidth = "mserd")
)

# Primary disclosure control, by each SDE's output rules (SAP 7): counts at or below redact_at_or_below, and
# statistics describing that many people or fewer, are withheld. Other counts are rounded to the nearest 5.
# OpenSAFELY withholds counts of 7 or fewer, and SAIL's output policy (SAIL-POL-024 v1.7, June 2025) any
# count below 10. min_events_side, one more than the threshold, is the minimum number of events on each side
# of the cutoff for a national Weibull fit (1 for a bootstrap refit), and of adults with and without receipt
# in each birth month reaching into delta's bandwidth for releasing the fitted uptakes. Other secondary
# disclosure is left to each SDE's output review.
sdc_rule <- function(redact_at_or_below, round_to = 5L) {
  list(redact_at_or_below = redact_at_or_below, round_to = round_to, min_events_side = redact_at_or_below + 1L)
}
SDC_OPENSAFELY <- sdc_rule(7L)
SDC_SAIL <- sdc_rule(9L)

# data_end is the last date with complete linked data in each SDE. Follow-up ends by the earlier of data_end
# and study_end. Confirm data_end before the real analysis. run_nation.R --data-end sets it for one run.
NATIONS <- list(
  England = list(tre = "OpenSAFELY-TPP", bin = "month", data_end = as.Date("2026-08-31"), sdc = SDC_OPENSAFELY),
  Wales   = list(tre = "SAIL Databank",  bin = "week",  data_end = as.Date("2026-08-31"), sdc = SDC_SAIL)
)

# Baseline variables for the 3-year analysis (SAP Table 6).
# type: "cat" categorical, "bin" yes/no, "num" continuous (mean, SD, median and quartiles).
TABLE1_VARS <- list(
  # Age in fractional years, on age_date and at the index date (age_years() in derive.R)
  list(var = "age_aug2023",              type = "num",   label = "Age on 31 August 2023 (years)"),
  list(var = "age_index",                type = "num",   label = "Age at the index date (years)"),
  list(var = "cov_cat_sex",              type = "cat",   label = "Sex"),
  list(var = "cov_cat_ethnicity",        type = "cat",   label = "Ethnicity"),
  list(var = "cov_cat_imd",              type = "cat",   label = "Deprivation quintile (1 most deprived)"),
  list(var = "cov_cat_urban",            type = "cat",   label = "Urban or rural"),
  list(var = "cov_cat_region",           type = "cat",   label = "Region", nations = "England"),
  # Prior healthcare use per year, over up to 2 years before the index date
  list(var = "pre_rate_hospitalisation", type = "num",   label = "Hospital admissions per year before the index date"),
  list(var = "pre_rate_gpvisit",         type = "num",   label = "Primary care visits per year before the index date")
)

# Optional comorbidity flags (SAP Table 6), each a record of the condition before the index date. The log
# lists any the extract lacks.
COMORBIDITIES <- c(
  pre_bin_db           = "Diabetes",
  pre_bin_chol         = "High cholesterol",
  pre_bin_hypertension = "Hypertension",
  pre_bin_cvd          = "Cardiovascular disease (ischaemic heart disease, myocardial infarction, heart failure)",
  pre_bin_stroke       = "Stroke",
  pre_bin_depress      = "Depression",
  pre_bin_parkinson    = "Parkinson's disease",
  pre_bin_huntington   = "Huntington's disease",
  pre_bin_ms           = "Multiple sclerosis",
  pre_bin_mci          = "Mild cognitive impairment"
)

# Subgroups by the number of these comorbidities (SAP 6.6 (ii)).
COMORBIDITY_SUBGROUPS <- c("0 comorbidities", "1 comorbidity", "2 or more comorbidities")
