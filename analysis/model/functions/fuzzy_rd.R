# Approximate RZV receipt effects by fuzzy RD (SAP 6.5.1 and 6.6). delta is the jump at the cutoff in receipt,
# by the end of outcome-specific follow-up, of at least one dose or, for SAP 6.6 (iii), two doses. DELTAS in
# config.R lists the estimates of delta.
#
#   HR_CACE = HR_eligibility^(1 / delta)      TR_CACE = TR_eligibility^(1 / delta)
#   inc_ineligible_hr_cace = 1 - (1 - F0)^HR_CACE
# where F0 (inc_ineligible) is the ineligible side's incidence at the cutoff. These transformations
# approximate complier effects but do not exactly identify them, and a causal reading needs RD continuity,
# exclusion, monotonicity, a non-zero first stage and the hazard model's assumptions.
#
# delta's 95% CI is rdrobust's robust bias-corrected CI (Calonico, Cattaneo and Titiunik, Econometrica 2014).
# The other CIs are individual-level bootstrap percentile CIs, and the bootstrap SDs (of the logs, for ratios)
# are the SEs for pooling.
#
# Author/contact: Samantha Ip (hyi20@cam.ac.uk)

# Estimate delta by least squares of receipt (column y) on 1, r, z and r*z, plus r^2 and r^2*z for p = 2,
# weighted by the row counts and a triangular kernel within bandwidth h (years). delta is the coefficient of
# z, and equals rdrobust's conventional estimate. The ineligible side's fitted uptake at the cutoff, also
# returned, need not lie in [0, 1].
uptake_fit <- function(md, w, h, p = 1L, y = "vacc_by_end") {
  if (!is.numeric(h) || length(h) != 1 || !is.finite(h) || h <= 0) {
    stop("the bandwidth for delta is not a positive number")
  }
  w <- w * pmax(0, 1 - abs(md$r) / h)
  keep <- w > 0
  X <- cbind(1, md$r, md$z, md$rz)
  if (p == 2L) X <- cbind(X, md$r^2, md$r^2 * md$z)
  X <- X[keep, , drop = FALSE]
  if (qr(X)$rank < ncol(X)) stop("too few distinct birth dates on one side of the cutoff to estimate delta")
  b <- stats::lm.wfit(X, md[[y]][keep], w[keep])$coefficients
  c(uptake_ineligible = b[[1]], delta = b[[3]])
}
uptake_jump <- function(md, w, h, p = 1L, y = "vacc_by_end") uptake_fit(md, w, h, p, y)[["delta"]]

# rdrobust needs one row per adult. Its mass-points warning, expected with binned birth dates, is silenced.
per_adult <- function(md) rep(seq_len(nrow(md)), md$n)
quiet_masspoints <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("mass points", conditionMessage(w), ignore.case = TRUE)) invokeRestart("muffleWarning")
})

# Bandwidths in years for one of DELTAS: h for the estimate and b for the bias correction of its CI. "mserd"
# takes rdrobust's MSE-optimal h and b (local linear, triangular kernel) from the adults inside the analysis
# bandwidth, capped at that bandwidth. "analysis" uses the analysis bandwidth for both. Both are chosen on the
# full sample and fixed in bootstrap refits (SAP 6.5.1).
delta_bandwidths <- function(md, analysis_bw, def) {
  if (def$bandwidth == "analysis") return(c(h = analysis_bw, b = analysis_bw))
  i <- per_adult(md)
  bw <- quiet_masspoints(rdrobust::rdbwselect(md[[def$receipt]][i], md$r[i], c = 0, p = def$p, kernel = "triangular",
                                              bwselect = "mserd"))$bws
  hb <- c(h = bw[1, 1], b = bw[1, 3])
  if (!all(is.finite(hb) & hb > 0)) stop("the bandwidth for delta is not a positive number")
  pmin(hb, analysis_bw)
}

# rdrobust's conventional and robust SEs and robust bias-corrected 95% CI for one estimate of delta. The
# bootstrap SD of delta estimates the conventional SE. Stop if rdrobust's conventional estimate differs from
# the code's own.
delta_rbc <- function(md, spec) {
  i <- per_adult(md)
  f <- quiet_masspoints(rdrobust::rdrobust(md[[spec$receipt]][i], md$r[i], c = 0, p = spec$p, q = spec$p + 1L,
                                           h = spec$h, b = spec$b, kernel = "triangular"))
  if (abs(f$coef[1, 1] - uptake_jump(md, md$n, spec$h, spec$p, spec$receipt)) > 1e-8) {
    stop("rdrobust's estimate of delta differs from the code's own")
  }
  c(se_conventional = f$se[1, 1], se_robust = f$se[3, 1], lci = f$ci[3, 1], uci = f$ci[3, 2])
}

# Empty rows of results_receipt.csv for the estimates of delta in defs: one per analysis and quantity, in
# receipt_estimates()'s order.
receipt_template <- function(defs, years = numeric(0)) {
  inc <- c("inc_ineligible_", "inc_ineligible_hr_cace_", "inc_difference_hr_cace_")
  one <- c("hr_eligibility", "delta", "uptake_ineligible", "uptake_eligible", "hr_cace", "tr_cace",
           as.vector(t(outer(inc, years, paste0))))
  q <- rep(one, length(defs))
  data.frame(analysis = rep(defs, each = length(one)), quantity = q,
             estimate = NA_real_, lci = NA_real_, uci = NA_real_,
             ci_method = ifelse(q == "delta", "robust bias-corrected", "bootstrap percentile"),
             boot_se = NA_real_, se_conventional = NA_real_, se_robust = NA_real_,
             se_scale = ifelse(q %in% c("hr_eligibility", "hr_cace", "tr_cace"), "log", "natural"),
             n_boot = NA_integer_, n_boot_failed = NA_integer_)
}

# Adults with and without receipt in each birth month reaching into the bandwidth of an estimate of delta,
# counting whole months.
month_counts <- function(md, spec) {
  m <- format(zero_birth_date(STUDY) + md$r_days, "%Y-%m")
  k <- m %in% m[abs(md$r) < spec$h]
  y <- md[[spec$receipt]][k]
  cbind(with = tapply(md$n[k] * y, m[k], sum), without = tapply(md$n[k] * (1 - y), m[k], sum))
}

# Approximate receipt effects from a converged Weibull fit and each estimate of delta in specs, named
# "analysis:quantity". An estimate of delta that is zero or not finite leaves its complier effects missing,
# and one that cannot be made leaves delta, its uptakes and its complier effects missing, without stopping the
# others.
receipt_estimates <- function(md, w, f, specs, years = numeric(0)) {
  if (!converged(f)) stop("the Weibull fit did not converge")
  b <- stats::coef(f)
  log_hr <- -b[["z"]] / f$scale
  unlist(lapply(names(specs), function(k) {
    s <- specs[[k]]
    u <- tryCatch(uptake_fit(md, w, s$h, s$p, s$receipt),
                  error = function(e) c(uptake_ineligible = NA_real_, delta = NA_real_))
    delta <- u[["delta"]]
    ok <- is.finite(delta) && delta != 0
    log_hr_cace <- if (ok) log_hr / delta else NA_real_
    v <- c(log_hr_eligibility = log_hr, delta = delta, uptake_ineligible = u[["uptake_ineligible"]],
           uptake_eligible = u[["uptake_ineligible"]] + delta, log_hr_cace = log_hr_cace,
           log_tr_cace = if (ok) b[["z"]] / delta else NA_real_)
    if (length(years)) {
      # ineligible-group cumulative hazard at the cutoff
      H0 <- exp((log(years) - b[["(Intercept)"]]) / f$scale)
      inc0 <- 1 - exp(-H0)
      inc1 <- 1 - exp(-H0 * exp(log_hr_cace))
      v <- c(v, stats::setNames(inc0, paste0("inc_ineligible_", years)),
             stats::setNames(inc1, paste0("inc_ineligible_hr_cace_", years)),
             stats::setNames(inc1 - inc0, paste0("inc_difference_hr_cace_", years)))
    }
    stats::setNames(v, paste0(k, ":", names(v)))
  }))
}

# Bootstrap the receipt effects: resample individuals (a multinomial draw of the collapsed rows' counts, not
# stratified) and refit the Weibull model and every delta on each sample, starting from the full-sample fit,
# with delta's bandwidths fixed. A sample fails for an analysis if any of its estimates is not finite, and for
# every analysis if the Weibull refit fails. An analysis's bootstrap CIs and SEs are withheld if more than
# max_failed of its samples fail or fewer than two succeed.
#
# delta's CI and SEs come from rdrobust (delta_rbc()), with the bootstrap SD in boot_se. If a birth month
# reaching into delta's bandwidth has fewer than min_count adults with receipt, or without, both fitted
# uptakes are withheld, as they could narrow down that count. delta is kept. Attributes record the reasons for
# failures and the withheld uptakes.
receipt_effect <- function(md, n_boot, seed, specs, min_events_side = 1L, years = numeric(0),
                           max_failed = STUDY$max_boot_failed, min_count = min_events_side) {
  stopifnot(n_boot >= 1, length(specs) >= 1)
  f <- fit_weibull_rd(md, min_events_side = min_events_side)
  why_not <- vapply(specs, function(s) tryCatch({ uptake_fit(md, md$n, s$h, s$p, s$receipt); "" },
                                                error = conditionMessage), "")
  if (all(nzchar(why_not))) stop(why_not[[1]])
  specs <- specs[!nzchar(why_not)]
  point <- receipt_estimates(md, md$n, f, specs, years)
  rbc <- lapply(specs, function(s) tryCatch(delta_rbc(md, s), error = conditionMessage))
  init <- c(stats::coef(f), log(f$scale))
  n_total <- sum(md$n)
  p <- md$n / n_total
  set.seed(seed)
  boot <- matrix(NA_real_, n_boot, length(point), dimnames = list(NULL, names(point)))
  why <- rep("estimates not all finite", n_boot)
  for (b in seq_len(n_boot)) {
    w <- as.vector(stats::rmultinom(1, n_total, p))
    boot[b, ] <- tryCatch(receipt_estimates(md, w, fit_weibull_rd(md, w, init = init), specs, years),
                          warning = function(e) { why[b] <<- paste("warning:", conditionMessage(e)); NA_real_ },
                          error = function(e) { why[b] <<- paste("error:", conditionMessage(e)); NA_real_ })
  }
  on_log <- grepl(":log_", names(point))                     # ratios are bootstrapped on the log scale
  back <- function(v, lg) ifelse(lg, exp(v), v)
  res <- receipt_template(names(specs), years)
  i <- match(sub(":log_", ":", names(point)), paste0(res$analysis, ":", res$quantity))
  res$estimate[i] <- back(unname(point), on_log)
  res$n_boot <- n_boot
  failed_any <- rep(FALSE, n_boot)
  withheld <- character(0)
  for (k in names(specs)) {
    cols <- startsWith(names(point), paste0(k, ":"))
    ok <- rowSums(!is.finite(boot[, cols, drop = FALSE])) == 0
    failed_any <- failed_any | !ok
    res$n_boot_failed[res$analysis == k] <- sum(!ok)
    if (mean(!ok) <= max_failed && sum(ok) >= 2L) {
      bk <- boot[ok, cols, drop = FALSE]
      q <- apply(bk, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
      res$lci[i[cols]] <- back(q[1, ], on_log[cols])         # percentile CIs also for HR_eligibility, unlike the
      res$uci[i[cols]] <- back(q[2, ], on_log[cols])         # Wald CIs of results_eligibility.csv
      res$boot_se[i[cols]] <- apply(bk, 2, stats::sd)
    }
    j <- res$analysis == k & res$quantity == "delta"
    res$lci[j] <- res$uci[j] <- NA_real_
    if (is.numeric(rbc[[k]])) res[j, names(rbc[[k]])] <- as.list(rbc[[k]])
    if (any(month_counts(md, specs[[k]]) < min_count)) {
      side <- res$analysis == k & res$quantity %in% c("uptake_ineligible", "uptake_eligible")
      res[side, c("estimate", "lci", "uci", "boot_se")] <- NA_real_
      withheld <- c(withheld, k)
    }
  }
  attr(res, "failures") <- table(why[failed_any])
  attr(res, "delta_failures") <- why_not[nzchar(why_not)]
  attr(res, "rbc_failures") <- unlist(Filter(is.character, rbc))
  attr(res, "uptake_withheld") <- withheld
  res
}

# Round the receipt results for release. At full precision, the fitted uptakes and delta, with the rounded
# monthly counts in uptake_by_bin.csv, would give back exact counts, and so would the quantities that use delta.
# So estimates, CIs and delta's bandwidths keep 3 decimal places, and SEs 3 significant figures. Incidences and
# their differences keep 4 decimal places, or 2 significant figures below 0.001, as an incidence difference is
# pooled from these figures.
round_receipt <- function(x) {
  inc <- startsWith(x$quantity, "inc_")
  for (k in c("estimate", "lci", "uci")) {
    v <- x[[k]]
    small <- inc & !is.na(v) & abs(v) < 0.001
    x[[k]] <- ifelse(small, signif(v, 2), round(v, ifelse(inc, 4L, 3L)))
  }
  for (k in c("boot_se", "se_conventional", "se_robust")) x[[k]] <- signif(x[[k]], 3)
  for (k in c("delta_bandwidth", "delta_bias_bandwidth")) x[[k]] <- round(x[[k]], 3)
  x
}
