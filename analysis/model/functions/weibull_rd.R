# Weibull proportional hazards (PH) RD model (SAP 6.4.1):
#   h(t | r, z) = p*t^(p-1)*exp(b0 + br*r + bz*z + brz*r*z),
# where t is years from the start of follow-up on day 31 after the index date (the SAP's T), r is the running
# variable in years (the SAP's x_i^c divided by 365.25), and z indicates eligibility. Thus bz is the log HR at
# the cutoff.
#
# Fits are returned in survival::survreg's accelerated failure time (AFT) parameterisation, in which a_z, the
# coefficient of z, is the log time ratio (TR) at the cutoff, log HR = -a_z / scale and p = 1 / scale.
# Collapsing identical records into frequency-weighted rows preserves the likelihood, and makes an
# individual-level bootstrap sample a multinomial draw of the row frequencies.
#
# Author/contact: Samantha Ip (hyi20@cam.ac.uk)

collapse_rows <- function(x) {
  if (anyNA(x)) stop("collapse_rows() needs rows without missing values")   # NA would break the grouping
  n <- nrow(x)
  if (n) {
    x <- x[do.call(order, unname(as.list(x))), , drop = FALSE]
    new <- c(TRUE, rowSums(x[-1, , drop = FALSE] != x[-n, , drop = FALSE]) > 0)
    w <- tabulate(cumsum(new))
    x <- x[new, , drop = FALSE]
    x$n <- w
  } else {
    x$n <- integer(0)
  }
  rownames(x) <- NULL
  x$r <- x$r_days / 365.25                        # in years (the jump does not depend on the unit)
  x$z <- as.integer(x$r_days > 0)                 # eligibility, as from the recorded bin (derive_birth() checks)
  x$rz <- x$r * x$z
  x$time <- x$time_days / 365.25
  x
}

# Construct frequency-weighted model rows for the adults in `keep` who are at risk on day 31 for this
# outcome. Collapse by birth date, follow-up time, event status and the RZV receipt columns of fu named in
# `receipt` (by the end of follow-up), with n the number of adults in each row.
rd_data <- function(co, fu, keep = rep(TRUE, nrow(co)), receipt = "vacc_by_end") {
  k <- keep & fu$at_risk
  collapse_rows(cbind(data.frame(r_days = co$r_days[k], time_days = fu$time_days[k], event = fu$event[k]),
                      fu[k, receipt, drop = FALSE]))
}

# Fit the model with weights w (the counts n, or a bootstrap draw of them) by flexsurv (fit_flexsurv()), adding
# the convergence diagnostics. flexsurv rather than survival::survreg, because from survival 3.8-3 survreg stops
# whenever its own preliminary intercept-only fit fails, as it can for these heavily censored models. Requires
# at least min_events_side events on each side of the cutoff (with none, the likelihood has no finite maximum),
# and two distinct birth dates on each side. The error message gives no count, as it goes to the released log. A
# fit that fails the convergence check is returned, and its estimates are left blank where it is used. `init` and
# the result are in the AFT parameters (the coefficients a and the log scale). `fitter` can be replaced for testing.
fit_weibull_rd <- function(md, w = md$n, init = NULL, min_events_side = 1L, maxit = 1000L, fitter = fit_flexsurv) {
  md$w <- w
  md <- md[md$w > 0, , drop = FALSE]
  side <- vapply(0:1, function(s) sum((md$event * md$w)[md$z == s]), numeric(1))
  if (min(side) < max(1, min_events_side)) stop("too few events on one side of the cutoff to fit the model")
  X <- cbind("(Intercept)" = 1, r = md$r, z = md$z, rz = md$rz)
  if (qr(X)$rank < 4) stop("too few distinct birth dates on one side of the cutoff to fit the model")
  if (is.null(init)) init <- exponential_start(md)
  f <- tryCatch(fitter(md, init, maxit), error = function(e) stop("flexsurv: ", conditionMessage(e), call. = FALSE))
  d <- convergence_diagnostics(f, md)
  f[names(d)] <- d
  f
}

# flexsurv::flexsurvreg's right-censored Weibull regression (dist = "weibull"), with frequency weights and
# model-based standard errors, from `init`, which keeps survreg out of the fit: without starting values,
# flexsurv computes its own with survreg. flexsurv maximises the Weibull likelihood with optim (BFGS), here to a
# relative tolerance of 1e-14, as at optim's default it can stop short of the convergence check's standard. The
# result is in survival::survreg's AFT parameters: flexsurv's log scale is the AFT intercept, its covariate
# effects are the AFT coefficients, and the log of survreg's scale is minus flexsurv's log shape. iter counts
# optim's gradient evaluations. flexsurv's warnings are kept in `warnings`, as the convergence check decides
# whether the fit is used.
fit_flexsurv <- function(md, init, maxit = 1000L) {
  warns <- character(0)
  fs <- withCallingHandlers(
    flexsurv::flexsurvreg(survival::Surv(time, event) ~ r + z + rz, data = md, weights = w, dist = "weibull",
                          inits = c(exp(-init[[5]]), exp(init[[1]]), init[2:4]),
                          control = list(reltol = 1e-14, maxit = maxit)),
    warning = function(cond) {
      warns <<- c(warns, conditionMessage(cond))
      invokeRestart("muffleWarning")
    })
  if (!is.matrix(fs$cov) || !all(is.finite(fs$cov))) {
    stop("no covariance matrix, as the Hessian at the end of the fit is not finite")
  }
  est <- fs$res.t[, "est"]                       # log shape, log scale, then the coefficients of r, z and r*z
  P <- matrix(0, 5, 5)
  P[cbind(1:5, c(2, 3, 4, 5, 1))] <- c(1, 1, 1, 1, -1)
  nm <- c("(Intercept)", "r", "z", "rz", "Log(scale)")
  structure(list(coefficients = stats::setNames(est[2:5], nm[1:4]), scale = exp(-est[[1]]), loglik = fs$loglik,
                 iter = unname(fs$opt$counts[2]), var = matrix(P %*% fs$cov %*% t(P), 5, 5, dimnames = list(nm, nm)),
                 warnings = unique(warns)),
            class = "weibull_rd")
}

# Starting values from an exponential PH model, fitted by Poisson regression.
exponential_start <- function(md) {
  X <- cbind(1, md$r, md$z, md$rz)
  pg <- stats::glm.fit(X, md$event, weights = md$w, offset = log(md$time), family = stats::poisson())
  c(-pg$coefficients, 0)                  # with shape 1, the AFT coefficients are minus the PH ones
}

# Diagnostics of a fit, from the score g and the observed information I at its estimate, worked out from the
# formulas below rather than taken from flexsurv:
#   newton_decrement  g'I^-1 g, the squared Newton decrement. Near 0 at a stationary point
#   se_discrepancy    the largest relative difference between the fit's SEs and those from I
# Both are Inf where I is numerically singular, as when the likelihood has no finite maximum.
#
# The Weibull PH log-likelihood
#   l(b, p) = sum of w * (d * (log p + (p - 1) * log t + x'b) - t^p * exp(x'b))
# is concave in the log-hazard coefficients b and the shape p itself (not its logarithm), as each adult
# contributes d log p, terms linear in (b, p) and -exp(p log t + x'b), each concave. So where I, its second
# derivatives with the sign changed, is positive definite, a stationary point is the only maximum, and it is
# the same one in any smooth reparameterisation of (b, p), such as the AFT parameters.
convergence_diagnostics <- function(f, md) {
  none <- list(newton_decrement = Inf, se_discrepancy = Inf)
  a <- unname(stats::coef(f))
  p <- 1 / f$scale
  v <- cbind(1, md$r, md$z, md$rz, log(md$time))            # derivatives of the log cumulative hazard in (b, p)
  H <- exp(p * drop(v %*% c(-a, 1)))
  events <- sum(md$w * md$event)
  g <- colSums(md$w * (md$event - H) * v) + c(0, 0, 0, 0, events / p)
  I <- crossprod(v, md$w * H * v)
  I[5, 5] <- I[5, 5] + events / p^2
  J <- rbind(cbind(diag(-p, 4), p * a), c(0, 0, 0, 0, -p))  # derivatives of (b, p) in the AFT parameters
  g <- drop(crossprod(J, g))
  I <- crossprod(J, I %*% J)
  if (!all(is.finite(c(g, I))) || any(diag(I) <= 0)) return(none)
  s <- 1 / sqrt(diag(I))                                    # scaled to a unit diagonal
  R <- I * outer(s, s)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-8 * max(ev)) return(none)
  V <- solve(R) * outer(s, s)
  list(newton_decrement = drop(t(g) %*% V %*% g),
       se_discrepancy = suppressWarnings(max(abs(sqrt(diag(f$var) / diag(V)) - 1))))
}

# Converged if the squared Newton decrement is below 1e-6, so that a further Newton step would move each
# parameter by less than 0.001 of its SE, and the fit's SEs agree with those from the information to 1%.
# An optimiser can stop short of the maximum without an error or a warning, and where its Hessian does not give
# a positive definite covariance matrix, flexsurv returns the nearest one that is. So this flag is what
# marks a fit that cannot be used.
converged <- function(f) isTRUE(f$newton_decrement < 1e-6) && isTRUE(f$se_discrepancy < 0.01)

# For a fit that did not converge, keep the columns in `keep` (by default the convergence diagnostics) and
# leave the estimates blank (NA).
unconverged_na <- function(x, keep = c("iterations", "newton_decrement", "se_discrepancy", "converged", "loglik")) {
  x[setdiff(names(x), keep)] <- NA
  x
}

# Return the eligibility log HR and log TR with model-based SEs (by the delta method for the log HR), the
# Weibull shape, the birth-date slopes either side of the cutoff and the fit diagnostics. The slopes are
# log HRs per year of later birth (per year younger), not per year of age.
weibull_effects <- function(f) {
  b <- stats::coef(f)
  V <- f$var
  s <- f$scale
  k <- c("z", "Log(scale)")
  g <- c(-1 / s, b[["z"]] / s)                    # gradient of -a_z / scale in (a_z, log scale), a_z = log TR
  data.frame(log_hr = -b[["z"]] / s,
             se_log_hr = sqrt(drop(t(g) %*% V[k, k] %*% g)),
             log_tr = b[["z"]],
             se_log_tr = sqrt(V["z", "z"]),
             shape = 1 / s,
             slope_ineligible = -b[["r"]] / s,          # log HR per year of birth date, below the cutoff
             slope_eligible = -(b[["r"]] + b[["rz"]]) / s,
             iterations = f$iter,
             newton_decrement = f$newton_decrement,
             se_discrepancy = f$se_discrepancy,
             converged = converged(f),
             loglik = utils::tail(f$loglik, 1))
}

# Model-based cumulative failure probabilities F(t) = 1 - S(t) at the cutoff (r = 0) for ineligible (z = 0)
# and eligible (z = 1) adults, and their difference, at t = `years` from the start of follow-up (SAP 6.4.1).
# Follow-up to 31 August 2026 is at most 2.92 years, so t = 3 extends the fitted model by about a
# month. CIs are on the log cumulative hazard scale, and by the delta method for the difference.
#
# Death and other exits are censored, so these are not competing-risks cumulative incidences. They apply to
# the cohort, free of dementia and in follow-up at the start of day 31.
weibull_incidence <- function(f, years) {
  b <- stats::coef(f)
  V <- f$var
  s <- f$scale
  pars <- colnames(V)
  at <- function(t, z) {
    eta <- b[["(Intercept)"]] + z * b[["z"]]
    lh <- (log(t) - eta) / s                       # log cumulative hazard
    g <- stats::setNames(numeric(length(pars)), pars)
    g[c("(Intercept)", "z", "Log(scale)")] <- c(-1 / s, -z / s, -lh)
    H <- exp(lh)
    list(F = 1 - exp(-H), lh = lh, se = sqrt(drop(t(g) %*% V %*% g)), dF = exp(-H) * H * g)
  }
  do.call(rbind, lapply(years, function(t) {
    i0 <- at(t, 0)
    i1 <- at(t, 1)
    dd <- i1$dF - i0$dF
    se_diff <- sqrt(drop(t(dd) %*% V %*% dd))
    ci <- function(i, sgn) 1 - exp(-exp(i$lh + sgn * 1.96 * i$se))
    data.frame(years = t,
               inc_ineligible = i0$F, inc_ineligible_lci = ci(i0, -1), inc_ineligible_uci = ci(i0, 1),
               inc_eligible = i1$F, inc_eligible_lci = ci(i1, -1), inc_eligible_uci = ci(i1, 1),
               difference = i1$F - i0$F, se_difference = se_diff,
               difference_lci = i1$F - i0$F - 1.96 * se_diff, difference_uci = i1$F - i0$F + 1.96 * se_diff)
  }))
}

# Model-based average event rate per 1000 person-years, H(T) / T with H the cumulative hazard, over the
# planned follow-up of an adult born on each date of `dd`, from the end of day 30 after the index date to
# `end`: the fitted lines of fig_rates_*.png. Planned, not observed, follow-up is used for disclosure control.
planned_rate <- function(f, dd, study, end) {
  b <- stats::coef(f)
  r <- dd$r_days / 365.25
  t <- as.numeric(end - dd$index_date - study$induction_days) / 365.25
  eta <- b[["(Intercept)"]] + b[["r"]] * r + b[["z"]] * dd$z + b[["rz"]] * r * dd$z
  ifelse(t > 0, 1000 * exp((log(pmax(t, 1e-9)) - eta) / f$scale) / t, NA_real_)
}
