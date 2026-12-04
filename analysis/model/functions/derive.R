# Derived variables: assumed birth dates, the RD running variable, eligibility, index dates, age,
# outcome-specific follow-up and RZV receipt (SAP 5.2.1, 6.4.1, 6.5.1, 6.6, Tables 3 and 6).
#
# Author/contact: Samantha Ip (hyi20@cam.ac.uk)

# The birth date at which the running variable is zero: 31 August 1958, that of an adult aged exactly 65 on
# 31 August 2023.
zero_birth_date <- function(study) add_years(study$age_date, -65L)

# Derive birth-date bins (bin_start, bin_width), assumed birth dates (dob), eligibility (z), index dates, the
# running variable r_days (SAP 6.4.1's x_i^c = (65 - age on 31 August 2023) x 365.25, in whole days), the birth
# month for tables and figures (month_start) and age in completed years on 31 August 2023 (age_derived).
# England uses months. Wales uses Monday-starting weeks.
derive_birth <- function(d, bin, study) {
  dob <- d$var_date_birth
  start <- if (bin == "month") first_of_month(dob) else monday_on_or_before(dob)
  width <- if (bin == "month") days_in_month(start) else rep(7L, length(dob))
  middle <- start + if (bin == "month") 14L else 3L      # the 15th (SAP 5.2.1.1's example) or the Thursday
  # Each adult sits at the middle of the recorded month or week. A date at the start of its bin (TPP's
  # first of the month, SAIL's Monday) is moved there, and any other date stops the run.
  seen <- !is.na(dob)
  if (any(seen & dob != start & dob != middle)) {
    stop("var_date_birth holds dates that are neither the first day nor the middle (", if (bin == "month") "the 15th" else "the Thursday",
         ") of their ", bin, ": see the README, 'What the extract must contain'")
  }
  d$bin_start <- start
  d$bin_width <- width
  d$dob <- middle
  # Assign Welsh birth weeks to the month containing their Thursday for tables and figures by birth month, as
  # weekly counts of events would be too small to release. As the cutoff is a Monday and the first of a month, no month
  # mixes eligible and ineligible adults. Models and the density test retain the recorded weekly resolution.
  d$month_start <- first_of_month(d$dob)
  d$r_days <- as.integer(d$dob - zero_birth_date(study))  # positive for eligible adults
  d$z <- as.integer(start >= study$cutoff)                # eligibility from the recorded bin
  if (any(seen & d$z != (d$dob >= study$cutoff))) stop("A recorded birth month or week straddles the cutoff")
  d$age_derived <- age_on(d$dob, study$age_date)
  index <- add_years(d$dob, 65L)                          # eligible: the assumed 65th birthday
  index[d$z %in% 0L] <- study$nip_start                   # ineligible: 1 September 2023
  d$index_date <- index
  attr(d, "dob_moved_to_middle") <- sum(seen & dob == start)    # dates that were bin starts
  d
}

# The earliest possible 65th birthday, from the first day of the recorded month or week, or 1 September 2023 for
# ineligible adults.
earliest_65 <- function(d, study) pmax(add_years(d$bin_start, 65L), study$nip_start)

# Include assumed birth dates in [cutoff - years, cutoff + years), with `years` rounded to whole calendar months.
in_bandwidth <- function(d, study, years) {
  m <- round(12 * years)
  !is.na(d$dob) & d$dob >= add_months(study$cutoff, -m) & d$dob < add_months(study$cutoff, m)
}

# Return age in completed years plus the elapsed fraction of the current birthday year.
# Unlike (date - dob) / 365.25, this gives exactly 65 on the 65th birthday.
age_years <- function(dob, on) {
  y <- age_on(dob, on)
  last <- add_years(dob, y)
  y + as.numeric(on - last) / as.numeric(add_years(dob, y + 1L) - last)
}

# Follow-up for one outcome (SAP Table 3), counted from the end of day 30 after the index date, so an outcome
# on day 31 has time 1 day. Censored at death, deregistration, end of residency or the administrative end (the
# earlier of study_end and data_end). An outcome on the censoring date is an event. Dementia does not censor
# HZ. An adult whose follow-up ends, or whose outcome falls, by day 30 is not at risk.
follow_up <- function(d, outcome, study, data_end) {
  entry <- d$index_date + study$induction_days
  admin <- min(study$study_end, data_end)
  # A missing date means no death, deregistration or end of residency. The administrative end is always set.
  censor <- pmin(d$var_date_death, d$var_date_deregistered, d$var_date_residencyend, admin, na.rm = TRUE)
  ev <- d[[outcome]]
  event <- !is.na(ev) & ev <= censor
  end <- censor
  end[event] <- ev[event]
  time_days <- as.integer(end - entry)
  # Receipt for the fuzzy RD (vacc_by_end): at least one RZV dose by SAP 6.5.1's "relevant follow-up endpoint",
  # which is the adult's own end of follow-up for this outcome (Table 3). The baseline table counts doses by the
  # administrative end instead. Doses before the assumed index date count, as the true 65th birthday can be
  # earlier, unless they exclude the adult (cohort_criteria()). A second dose with no first recorded counts from
  # its own date (SAP 6.1).
  dose <- pmin(d$var_date_1vax_rzv, d$var_date_2vax_rzv, na.rm = TRUE)
  # Two doses (SAP 6.6 (iii) and the baseline table): two records at least min_dose_gap (28) days apart, or a
  # second dose with no first recorded. UKHSA counts a second dose given at least 4 weeks after the first as
  # valid. Doses recorded out of order are taken in date order.
  dose2 <- pmax(d$var_date_1vax_rzv, d$var_date_2vax_rzv)        # the later date, when both are recorded
  dose2[(dose2 - dose < study$min_dose_gap) %in% TRUE] <- NA
  only2 <- is.na(d$var_date_1vax_rzv) & !is.na(d$var_date_2vax_rzv)
  dose2[only2] <- d$var_date_2vax_rzv[only2]
  data.frame(time_days = time_days,
             event = as.integer(event),
             at_risk = !is.na(time_days) & time_days > 0,
             vacc_by_end = as.integer(!is.na(dose) & dose <= end),
             two_doses_by_end = as.integer(!is.na(dose2) & dose2 <= end),
             vacc_by_date = as.integer(!is.na(dose) & dose <= admin),
             two_doses_by_date = as.integer(!is.na(dose2) & dose2 <= admin))
}
