# Cohort criteria (SAP 5.2.1), applied in order, and selection tables (SAP 6.3). One cohort serves both
# outcomes: dementia up to day 30 excludes an adult from both, and HZ before day 31 excludes no one.
#
# Author/contact: Samantha Ip (hyi20@cam.ac.uk)

cohort_criteria <- function(d, nation, study, fu_primary) {
  has_dob <- !is.na(d$dob)
  # Dementia medication on days 0 to 30 counts as dementia in the induction period (SAP 5.2.1.2).
  med <- if ("out_date_dementia_med" %in% names(d)) d$out_date_dementia_med else rep(as.Date(NA), nrow(d))
  med_early <- (med >= d$index_date & med <= d$index_date + study$induction_days) %in% TRUE
  # Prior vaccination: pre_bin_vax_shingles, or an RZV dose dated before the index date (SAP 5.2.1.2), or with
  # --vaccination-split earliest before the earliest possible 65th birthday (1 September 2023 if ineligible). In an
  # extract that follows README convention 3, the flag covers all of the latter.
  by_index <- study$vaccination_split == "index"
  before <- if (by_index) d$index_date else earliest_65(d, study)
  early_rzv <- (pmin(d$var_date_1vax_rzv, d$var_date_2vax_rzv, na.rm = TRUE) < before) %in% TRUE
  # Missing inclusion flags fail. Missing exclusion flags do not exclude.
  criteria <- list(
    # 5.2.1, the criteria for every adult
    "Birth month or week recorded"                  = has_dob,
    "Sex recorded as female or male"                = d$cov_cat_sex %in% c("Female", "Male"),
    "Alive on the index date"                       = has_dob & (is.na(d$var_date_death) | d$var_date_death > d$index_date),
    "Living in the nation on the index date"        = d$var_bin_residency %in% TRUE,
    "Area recorded (urban or rural, and region)"    = !is.na(d$cov_cat_urban) & d$cov_cat_urban!='Unknown' & (nation != "England" | (!is.na(d$cov_cat_region) & d$cov_cat_region!='Unknown')),
    "Registered with a GP on the index date"        = d$var_bin_registration %in% TRUE,
    # 5.2.1.1, inclusion
    "Aged 63 to 66 on 31 August 2023"               = in_bandwidth(d, study, study$bandwidths[[study$primary_bandwidth]]),
    # 5.2.1.2, exclusions. Dementia up to day 30 is one step: pre_bin_dementia, a medication date on days 0 to
    # 30, or an outcome date on or before day 30.
    "No dementia up to day 30 after the index date" =
      !(d$pre_bin_dementia %in% TRUE | (d$out_date_dementia <= d$index_date + study$induction_days) %in% TRUE | med_early),
    "Prior vaccination"                             = !(d$pre_bin_vax_shingles %in% TRUE | early_rzv),
    "Not immunocompromised"                         = !(d$pre_bin_ic %in% TRUE),
    # follow-up starts on day 31 (Table 3), so an adult who dies or leaves by day 30 has none
    "In follow-up on day 31 after the index date"   = fu_primary$at_risk
  )
  names(criteria)[names(criteria) == "Prior vaccination"] <-
    if (by_index) "No RZV or ZVL before the index date" else "No RZV or ZVL before the earliest possible 65th birthday"
  criteria
}

# Return the position of each adult's first failed criterion, or 0 if all criteria are met.
first_failed <- function(criteria) {
  fails <- !do.call(cbind, criteria)
  if (!nrow(fails)) return(integer(0))
  ff <- max.col(fails * 1L, ties.method = "first")
  ff[rowSums(fails) == 0] <- 0L
  ff
}

# Return sequential selection counts: remaining after each criterion and excluded at that criterion. Start
# with the extract count, or with the count remaining after criterion `from`.
flow_counts <- function(ff, labels, from = 0L) {
  k <- from:length(labels)
  data.frame(step = k,
             criterion = c("Extracted", labels)[k + 1],
             remaining = vapply(k, function(i) sum(ff == 0L | ff > i), numeric(1)),
             excluded = vapply(k, function(i) if (i == from) NA_real_ else sum(ff == i), numeric(1)))
}

# Tabulate selection counts overall and by eligibility group.
selection_table <- function(d, ff, labels, nation, rule) {
  group <- ifelse(is.na(d$z), "Birth date missing", ifelse(d$z == 1L, "Eligible", "Ineligible"))
  parts <- lapply(c("All", "Eligible", "Ineligible", "Birth date missing"), function(g) {
    keep <- if (g == "All") rep(TRUE, length(ff)) else group == g
    cbind(group = g, flow_counts(ff[keep], labels))
  })
  out <- do.call(rbind, parts)
  out$remaining <- sdc_count(out$remaining, rule)
  out$excluded <- sdc_count(out$excluded, rule)
  cbind(nation = nation, out)
}

# Tabulate birth-month selection counts within the primary bandwidth.
selection_by_bin <- function(d, ff, labels, nation, study, rule) {
  band <- which(labels == "Aged 63 to 66 on 31 August 2023")
  inside <- in_bandwidth(d, study, study$bandwidths[[study$primary_bandwidth]])
  bins <- sort(unique(d$month_start[inside]))
  parts <- lapply(seq_along(bins), function(i) {
    b <- bins[i]
    keep <- inside & d$month_start == b
    cbind(bin_start = b, eligible = d$z[keep][1], flow_counts(ff[keep], labels, from = band))
  })
  out <- if (length(parts)) do.call(rbind, parts) else
    data.frame(bin_start = as.Date(character(0)), eligible = integer(0), step = integer(0),
               criterion = character(0), remaining = numeric(0), excluded = numeric(0))
  out$remaining <- sdc_count(out$remaining, rule)
  out$excluded <- sdc_count(out$excluded, rule)
  cbind(nation = rep(nation, nrow(out)), out)
}
