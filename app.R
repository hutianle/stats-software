# ============================================================================
# Group Sequential Design Explorer
# -----------------------------------------------------------------------------
# An original Shiny web application for designing group sequential clinical
# trials. All statistical calculations are performed by the open-source R
# package gsDesign (GPL >= 3) through its public API; this app contains no
# code copied from any other web application.
#
# Endpoints supported: time-to-event (gsSurv / gsSurvCalendar), binomial
# (nBinomial + gsDesign), normal (nNormal + gsDesign), and fixed-design N.
#
# Credits: gsDesign was created by Keaven Anderson and is maintained by
# Nan Xiao. See the About tab for details.
# ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(gsDesign)
  library(ggplot2)
  library(DT)
  library(jsonlite)
})

# ---------------------------------------------------------------------------
# Helper: spending functions
# ---------------------------------------------------------------------------
# Each spending function is identified by a short key. `spending_fn()`
# returns a list with the function itself (`fn`) and its parameter (`par`)
# as expected by gsDesign()/gsSurv() through the sfu/sfupar and sfl/sflpar
# arguments.
#
# Notes on gsDesign 3.x:
# - There is no sfOF or sfPocock in gsDesign 3.11.0. The classic
#   O'Brien-Fleming and Pocock boundaries are the Lan-DeMets spending
#   functions sfLDOF and sfLDPocock.
# - sfPoints takes a vector of cumulative spending proportions, one per
#   interim analysis (length k - 1); the final analysis spends the rest.

SPENDING_CHOICES <- c(
  "O'Brien-Fleming (Lan-DeMets)" = "LDOF",
  "Pocock (Lan-DeMets)"          = "LDPocock",
  "Hwang-Shih-DeCani"            = "HSD",
  "Power family"                 = "Power",
  "Logistic"                     = "Logistic",
  "Custom points"                = "Points"
)

spending_fn <- function(name, param = list()) {
  switch(name,
    "LDOF"     = list(fn = sfLDOF,     par = NULL),
    "LDPocock" = list(fn = sfLDPocock, par = NULL),
    "HSD"      = list(fn = sfHSD,      par = param$gamma),
    "Power"    = list(fn = sfPower,    par = param$rho),
    "Logistic" = list(fn = sfLogistic, par = param$nu),
    "Points"   = list(fn = sfPoints,   par = param$points),
    list(fn = NULL, par = NULL)
  )
}

spending_label <- function(name) {
  nm <- names(SPENDING_CHOICES)[SPENDING_CHOICES == name]
  if (length(nm) == 0) name else nm
}

# Map a spending-function object back to its name in the gsDesign package,
# for generating re-runnable R code. (deparse() on a function object would
# expand the whole function body, not its name.)
sf_fn_name <- function(fn) {
  if (is.null(fn)) return("NULL")
  ns <- asNamespace("gsDesign")
  for (nm in c("sfLDOF", "sfLDPocock", "sfHSD", "sfPower", "sfLogistic",
               "sfPoints", "sfLinear", "sfExponential", "sfTDist",
               "sfTruncated", "sfXG1", "sfBetaDist")) {
    if (exists(nm, envir = ns, inherits = FALSE) &&
        identical(fn, get(nm, envir = ns))) {
      return(nm)
    }
  }
  "NULL"
}

# ---------------------------------------------------------------------------
# Helper: parsing
# ---------------------------------------------------------------------------
# Parse a comma-separated string of numbers, e.g. "0.5, 0.75" -> c(0.5, 0.75).
parse_num_vector <- function(x) {
  if (is.null(x) || length(x) == 0) return(numeric(0))
  parts <- strsplit(as.character(x), ",")[[1]]
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  suppressWarnings(as.numeric(parts))
}

# Lower bounds for gsProbability(): designs with no lower bound (e.g.
# test.type 1) have d$lower$bound == NULL; gsProbability needs a finite
# vector, so use a very low value that is effectively never crossed.
lower_bounds <- function(d) {
  lb <- d$lower$bound
  if (is.null(lb)) rep(-10, d$k) else lb
}

# ---------------------------------------------------------------------------
# Helper: power of a design at its design alternative
# ---------------------------------------------------------------------------
# Cumulative probability of crossing the upper bound at or before the final
# analysis, under theta = design$delta. gsProbability() returns a list whose
# $upper$prob is a k x 1 matrix of per-analysis crossing probabilities, so
# total power is the sum of its entries.
design_power <- function(d) {
  p <- tryCatch(
    gsProbability(k = d$k, theta = d$delta, n.I = d$n.I,
                  a = lower_bounds(d), b = d$upper$bound),
    error = function(e) NULL
  )
  if (is.null(p)) return(NA_real_)
  sum(p$upper$prob)
}

# Per-analysis (not cumulative) probability of crossing the upper bound.
crossing_probs <- function(d, theta) {
  p <- tryCatch(
    gsProbability(k = d$k, theta = theta, n.I = d$n.I,
                  a = lower_bounds(d), b = d$upper$bound),
    error = function(e) NULL
  )
  if (is.null(p)) return(rep(NA_real_, d$k))
  as.numeric(p$upper$prob)
}

# ---------------------------------------------------------------------------
# Fixed-design sample sizes
# ---------------------------------------------------------------------------
# nBinomial() and nNormal() return a numeric scalar (total sample size),
# not a list.
#
# Binomial fixed-design N (total) and the standardised effect (delta) used
# by gsDesign, for the three scales supported by nBinomial() ("Difference",
# "RR", "OR"). delta0 is on the natural scale of the comparison: a rate
# difference for "Difference", log relative risk for "RR", and log odds
# ratio for "OR" (0 = no difference in all cases).
binomial_fixed <- function(p1, p2, alpha, beta, ratio, sided, scale, delta0) {
  nb <- nBinomial(p1 = p1, p2 = p2, alpha = alpha, beta = beta,
                  ratio = ratio, sided = sided, scale = scale, delta0 = delta0)
  n_total <- as.numeric(nb)
  pbar <- (p1 + ratio * p2) / (1 + ratio)
  delta <- switch(scale,
    "Difference" = (p2 - p1 - delta0) * sqrt(ratio) /
                     ((1 + ratio) * sqrt(pbar * (1 - pbar))),
    "RR" = (log(p2 / p1) - delta0) /
             sqrt((1 + ratio) * ((1 - p1) / p1 + (1 - p2) / (ratio * p2))),
    "OR" = (log((p2 / (1 - p2)) / (p1 / (1 - p1))) - delta0) /
             sqrt((1 + ratio) * (1 / (p1 * (1 - p1)) +
                                   1 / (ratio * p2 * (1 - p2))))
  )
  list(n = n_total, delta = delta)
}

# Normal fixed-design N (total) and standardised effect (delta).
normal_fixed <- function(effect, sd_c, sd_e, alpha, beta, ratio, sided, delta0) {
  nn <- nNormal(delta1 = effect, sd = sd_c, sd2 = sd_e, alpha = alpha,
                beta = beta, ratio = ratio, sided = sided)
  n_total <- as.numeric(nn)
  delta <- (effect - delta0) / sqrt((1 + ratio) * (sd_c^2 + sd_e^2 / ratio))
  list(n = n_total, delta = delta)
}

# Time-to-event: control hazard from the chosen specification (exponential).
control_hazard <- function(spec, median, fail_rate, fail_time,
                           surv_rate, surv_time) {
  switch(spec,
    "median" = log(2) / median,
    "failrate" = -log(1 - fail_rate) / fail_time,
    "survrate" = -log(surv_rate) / surv_time
  )
}

# Map UI testing selection to gsDesign's integer test.type.
# 1 = one-sided; 2 = two-sided symmetric;
# 3 = two-sided asymmetric, beta-spending, binding futility;
# 4 = two-sided asymmetric, beta-spending, non-binding futility;
# 5 = two-sided asymmetric, H0 lower-bound spending, binding futility;
# 6 = two-sided asymmetric, H0 lower-bound spending, non-binding futility.
testing_to_test_type <- function(testing) {
  switch(testing,
    "one-sided" = 1L,
    "two-sided symmetric" = 2L,
    "two-sided asymmetric, non-binding" = 4L,
    "two-sided asymmetric, binding" = 3L,
    "two-sided asymmetric, non-binding [H0 spending]" = 6L,
    "two-sided asymmetric, binding [H0 spending]" = 5L,
    1L
  )
}

# Labels for lower-bound spending (beta under H1 for test.type 3/4,
# H0 lower-bound spending for test.type 5/6, lower alpha for test.type 2).
lower_spend_labels <- function(test.type) {
  if (test.type %in% c(5L, 6L)) {
    list(each = "H0 lower-bound spent at each analysis: ",
         cum = "Cumulative H0 lower-bound spent: ")
  } else if (test.type == 2L) {
    list(each = "Lower alpha spent at each analysis: ",
         cum = "Cumulative lower alpha spent: ")
  } else {
    list(each = "Beta spent at each analysis: ",
         cum = "Cumulative beta spent: ")
  }
}

# Piecewise enrollment (ramp-up) where rampup is part of total `duration`.
# - model = "step": half the steady-state rate during ramp-up, then steady-state.
# - model = "linear": Lachin-Foulkes linear ramp (3 equal steps at 1/4, 2/4, 3/4
#   of the steady-state rate over rampup, then steady-state for duration - rampup).
# If rampup >= duration, falls back to no ramp-up so sum(R) always equals duration.
enrollment_gamma_R <- function(rate, rampup, duration, model = c("step", "linear")) {
  model <- match.arg(model)
  has_rampup <- !is.null(rampup) && length(rampup) == 1L && is.finite(rampup) &&
    rampup > 0 && !is.null(duration) && length(duration) == 1L &&
    is.finite(duration) && rampup < duration
  if (!has_rampup) {
    return(list(gamma = rate, R = duration))
  }
  steady_dur <- duration - rampup
  if (model == "linear") {
    list(
      gamma = rate * c(0.25, 0.5, 0.75, 1),
      R = c(rep(rampup / 3, 3), steady_dur)
    )
  } else {
    list(
      gamma = c(rate / 2, rate),
      R = c(rampup, steady_dur)
    )
  }
}

# ---------------------------------------------------------------------------
# Design builder
# ---------------------------------------------------------------------------
# `p` is a named list of design parameters (mirroring the UI inputs).
# Returns a list with:
#   $design  - the gsDesign object (class gsDesign, or gsSurv for TTE)
#   $info    - extra information for display (fixed-design N, events, ...)
#   $error   - error message if the design could not be built, else NULL
#
# Note: gsDesign() has no `ratio` argument (the randomization ratio only
# enters through n.fix / delta and, for TTE, through gsSurv()/nSurvival()),
# so ratio is never passed to gsDesign().
build_design <- function(p) {
  k <- p$n_interim + 1L
  if (p$equal_spacing) {
    timing <- (1:k) / k
  } else {
    fr <- parse_num_vector(p$info_frac)
    fr <- fr[!is.na(fr)]
    if (length(fr) != k - 1L || any(fr <= 0) || any(fr >= 1) || is.unsorted(fr)) {
      return(list(design = NULL, info = NULL,
                  error = paste0("Information fractions must be ", k - 1L,
                                 " increasing values between 0 and 1.")))
    }
    timing <- c(fr, 1)
  }

  sfu <- spending_fn(p$sfu_name,
                     list(gamma = p$sfu_gamma, rho = p$sfu_rho, nu = p$sfu_nu,
                          points = parse_num_vector(p$sfu_points_a)))
  if (p$sfl_name == "None") {
    sfl <- list(fn = NULL, par = NULL)
  } else {
    sfl <- spending_fn(p$sfl_name,
                       list(gamma = p$sfl_gamma, rho = p$sfl_rho,
                            nu = p$sfl_nu,
                            points = parse_num_vector(p$sfl_points_a)))
  }

  test.type <- testing_to_test_type(p$testing)
  # For a two-sided symmetric design the lower bound mirrors the upper bound.
  if (test.type == 2L) sfl <- sfu
  if (test.type %in% c(3L, 4L, 5L, 6L) && is.null(sfl$fn)) {
    return(list(design = NULL, info = NULL,
                error = "Please select a lower spending function for asymmetric two-sided testing."))
  }

  alpha <- p$alpha
  beta <- 1 - p$power
  sided <- if (test.type == 1L) 1L else 2L

  info <- list(endpoint = p$endpoint, k = k, timing = timing,
               test.type = test.type, alpha = alpha, beta = beta,
               ratio = p$ratio, time_units = p$time_units,
               sfu_name = spending_label(p$sfu_name),
               sfl_name = if (p$sfl_name == "None") "None"
                          else spending_label(p$sfl_name),
               timing_type = p$timing_type, adjust_var = p$adjust_var)

  d <- tryCatch({
    if (p$endpoint == "Time-to-event") {
      if (!is.null(p$rampup) && is.finite(p$rampup) && p$rampup > 0 &&
          !is.null(p$enroll_duration) && is.finite(p$enroll_duration) &&
          p$rampup >= p$enroll_duration) {
        stop("Enrollment ramp-up duration must be less than total enrollment duration.")
      }
      lambdaC <- control_hazard(p$control_spec, p$control_median,
                                p$control_fail_rate, p$control_fail_time,
                                p$control_surv_rate, p$control_surv_time)
      info$lambdaC <- lambdaC
      enr_model <- if (identical(p$adjust_var, "Vary enrollment rate (Lachin-Foulkes)")) {
        "linear"
      } else {
        "step"
      }
      enr <- enrollment_gamma_R(p$enroll_rate, p$rampup, p$enroll_duration,
                                model = enr_model)
      if (identical(p$timing_type, "Calendar-based")) {
        # Analyses at fixed calendar times; spending by information
        # fraction at those times (gsSurvCalendar default).
        cal_times <- parse_num_vector(p$calendar_times)
        cal_times <- cal_times[!is.na(cal_times)]
        if (length(cal_times) < 1L || any(cal_times <= 0) ||
            is.unsorted(cal_times, strictly = TRUE)) {
          stop("Calendar times must be increasing positive values.")
        }
        info$k <- length(cal_times)
        info$timing <- NULL
        info$calendar_mode <- TRUE
        d <- gsSurvCalendar(test.type = test.type, alpha = alpha, beta = beta,
                            sfu = sfu$fn, sfupar = sfu$par,
                            sfl = sfl$fn, sflpar = sfl$par,
                            lambdaC = lambdaC, hr = p$hr, hr0 = p$hr0,
                            eta = p$eta, gamma = enr$gamma, R = enr$R,
                            minfup = p$minfup, ratio = p$ratio,
                            calendarTime = cal_times)
        info$n_total <- max(d$N)
        info$n_events <- d$n.I[d$k]
        info$gamma_derived <- d$gamma
        info$calendar_times <- d$T
        d
      } else if (identical(p$adjust_var, "Number of events")) {
        # Fixed-design events and N from nSurvival(), then a group
        # sequential design on the event (information) scale, following the
        # documented gsDesign pattern: delta is left at 0 so gsDesign
        # computes the standardised effect giving the desired power.
        ss <- nSurvival(lambda1 = lambdaC, lambda2 = lambdaC * p$hr,
                        Ts = p$study_duration, Tr = p$enroll_duration,
                        eta = p$eta, ratio = p$ratio, alpha = alpha,
                        beta = beta, sided = sided)
        info$events_mode <- TRUE
        info$n_total <- ss$n
        info$n_events <- ss$nEvents
        d <- gsDesign(k = k, test.type = test.type, alpha = alpha,
                      beta = beta, timing = timing, sfu = sfu$fn,
                      sfupar = sfu$par, sfl = sfl$fn, sflpar = sfl$par,
                      n.fix = ss$nEvents, nFixSurv = ss$n,
                      delta1 = log(p$hr))
        # gsBoundSummary reads x$hr0 for HR-at-bound calculations when
        # logdelta = TRUE; a plain gsDesign object has no hr0 field.
        d$hr0 <- p$hr0
        info$delta <- d$delta
        d
      } else if (identical(p$adjust_var, "Study duration")) {
        # T = NULL: gsSurv solves for the study duration with the
        # enrollment rate held fixed (and extends R as needed).
        d <- gsSurv(k = k, test.type = test.type, alpha = alpha, beta = beta,
                    timing = timing, sfu = sfu$fn, sfupar = sfu$par,
                    sfl = sfl$fn, sflpar = sfl$par,
                    lambdaC = lambdaC, hr = p$hr, hr0 = p$hr0, eta = p$eta,
                    gamma = enr$gamma, R = enr$R,
                    T = NULL, minfup = p$minfup, ratio = p$ratio)
        info$n_total <- max(d$N)
        info$n_events <- d$n.I[d$k]
        info$gamma_derived <- d$gamma
        info$study_duration_solved <- d$T[d$k]
        info$enroll_duration_solved <- d$R
        d
      } else if (identical(p$adjust_var, "Vary enrollment rate (Lachin-Foulkes)")) {
        # Lachin-Foulkes linear ramp: solve for steady-state enrollment rate
        # with enrollment duration fixed and ramp-up included within duration.
        d <- gsSurv(k = k, test.type = test.type, alpha = alpha, beta = beta,
                    timing = timing, sfu = sfu$fn, sfupar = sfu$par,
                    sfl = sfl$fn, sflpar = sfl$par,
                    lambdaC = lambdaC, hr = p$hr, hr0 = p$hr0, eta = p$eta,
                    gamma = enr$gamma, R = enr$R,
                    T = p$study_duration, minfup = p$minfup, ratio = p$ratio,
                    method = "LachinFoulkes")
        info$n_total <- max(d$N)
        info$n_events <- d$n.I[d$k]
        info$gamma_derived <- d$gamma
        info$study_duration <- d$T[d$k]
        d
      } else {
        # "Sample size": gsSurv scales the enrollment rate (gamma) to
        # obtain the desired power with the given enrollment duration.
        d <- gsSurv(k = k, test.type = test.type, alpha = alpha, beta = beta,
                    timing = timing, sfu = sfu$fn, sfupar = sfu$par,
                    sfl = sfl$fn, sflpar = sfl$par,
                    lambdaC = lambdaC, hr = p$hr, hr0 = p$hr0, eta = p$eta,
                    gamma = enr$gamma, R = enr$R,
                    T = p$study_duration, minfup = p$minfup, ratio = p$ratio)
        info$n_total <- max(d$N)
        info$n_events <- d$n.I[d$k]
        info$gamma_derived <- d$gamma
        info$study_duration <- d$T[d$k]
        d
      }
    } else if (p$endpoint == "Binomial") {
      bf <- binomial_fixed(p$p1, p$p2, alpha, beta, p$ratio, sided,
                           p$bin_scale, p$delta0)
      info$n_total <- bf$n
      info$delta <- bf$delta
      gsDesign(k = k, test.type = test.type, alpha = alpha, beta = beta,
               timing = timing, sfu = sfu$fn, sfupar = sfu$par,
               sfl = sfl$fn, sflpar = sfl$par,
               n.fix = bf$n, delta = bf$delta, delta0 = 0, delta1 = bf$delta)
    } else if (p$endpoint == "Normal") {
      nf <- normal_fixed(p$effect, p$sd_c, p$sd_e, alpha, beta,
                         p$ratio, sided, p$delta0)
      info$n_total <- nf$n
      info$delta <- nf$delta
      gsDesign(k = k, test.type = test.type, alpha = alpha, beta = beta,
               timing = timing, sfu = sfu$fn, sfupar = sfu$par,
               sfl = sfl$fn, sflpar = sfl$par,
               n.fix = nf$n, delta = nf$delta, delta0 = 0, delta1 = nf$delta)
    } else { # "Fixed design N"
      info$n_total <- p$n_fixed
      info$delta <- p$delta_std
      gsDesign(k = k, test.type = test.type, alpha = alpha, beta = beta,
               timing = timing, sfu = sfu$fn, sfupar = sfu$par,
               sfl = sfl$fn, sflpar = sfl$par,
               n.fix = p$n_fixed, delta = p$delta_std,
               delta0 = 0, delta1 = p$delta_std)
    }
  }, error = function(e) e)

  if (inherits(d, "error")) {
    return(list(design = NULL, info = info,
                error = paste("Could not build design:", conditionMessage(d))))
  }
  list(design = d, info = info, error = NULL)
}

# ---------------------------------------------------------------------------
# Bound update
# ---------------------------------------------------------------------------
# Update bounds at the time of analysis by re-running gsDesign() with the
# observed information (n.I) and the planned maximum information
# (maxn.IPlan). This is the documented gsDesign approach to bound updating.
# `fracs` are the information fractions at each analysis of the updated
# design (observed fractions first, then planned future fractions, final = 1).
# `spend_all_final`: if TRUE, the final analysis spends all remaining alpha
# (usTime = 1 at the final analysis); otherwise the spending function is
# evaluated at the actual final information fraction.
update_design_bounds <- function(d, fracs, spend_all_final = FALSE) {
  k_new <- length(fracs)
  max_info <- d$n.I[d$k]
  I_abs <- fracs * max_info
  usTime <- if (isTRUE(spend_all_final)) c(fracs[-k_new], 1) else fracs
  gsDesign(k = k_new, test.type = d$test.type, alpha = d$alpha,
           beta = d$beta, n.fix = d$n.fix, n.I = I_abs,
           maxn.IPlan = max_info, nFixSurv = d$nFixSurv,
           sfu = d$upper$sf, sfupar = d$upper$param,
           sfl = d$lower$sf, sflpar = d$lower$param,
           delta = d$delta, delta0 = d$delta0, delta1 = d$delta1,
           usTime = usTime)
}

# ---------------------------------------------------------------------------
# Sample size re-estimation (SSR)
# ---------------------------------------------------------------------------
COMBINATION_TESTS <- c(
  "Inverse normal (z2NC)"      = "z2NC",
  "Sufficient statistic (z2Z)" = "z2Z",
  "Fisher (z2Fisher)"          = "z2Fisher"
)

combination_test_fn <- function(z2) {
  if (is.function(z2)) return(z2)
  switch(as.character(z2),
    "z2NC"     = gsDesign::z2NC,
    "z2Z"      = gsDesign::z2Z,
    "z2Fisher" = gsDesign::z2Fisher,
    stop("Unsupported combination test: ", z2)
  )
}

combination_test_name <- function(z2) {
  if (is.character(z2) && length(z2) == 1L && z2 %in% COMBINATION_TESTS) {
    return(z2)
  }
  ns <- asNamespace("gsDesign")
  for (nm in unname(COMBINATION_TESTS)) {
    if (exists(nm, envir = ns, inherits = FALSE) &&
        identical(z2, get(nm, envir = ns))) {
      return(nm)
    }
  }
  "z2NC"
}

combination_test_label <- function(nm) {
  switch(nm,
    "z2NC"     = "inverse normal combination test (z2NC)",
    "z2Z"      = "sufficient statistic (z2Z)",
    "z2Fisher" = "Fisher combination test (z2Fisher)",
    nm
  )
}

is_survival_design <- function(design, design_info = NULL) {
  inherits(design, "gsSurv") ||
    isTRUE(design_info$events_mode) ||
    (!is.null(design$nFixSurv) && is.numeric(design$nFixSurv) &&
       length(design$nFixSurv) == 1L && design$nFixSurv > 0)
}

# Derive interim Z-statistic from an observed hazard ratio using gsDesign::hrn2z.
hr_to_z1 <- function(design, hr_obs, ratio = NULL, hr0 = NULL, hr1 = NULL) {
  if (is.null(hr_obs) || !is.numeric(hr_obs) || length(hr_obs) != 1L ||
      is.na(hr_obs) || hr_obs <= 0) {
    stop("Observed hazard ratio must be a positive number.")
  }
  r <- if (!is.null(ratio)) ratio else if (!is.null(design$ratio)) design$ratio else 1
  h0 <- if (!is.null(hr0)) hr0 else if (!is.null(design$hr0)) design$hr0 else 1
  h1 <- if (!is.null(hr1)) hr1
        else if (!is.null(design$delta1) && design$delta1 != 0) exp(design$delta1)
        else 0.7
  as.numeric(gsDesign::hrn2z(hr = hr_obs, n = design$n.I[1],
                              ratio = r, hr0 = h0, hr1 = h1))
}

# Translate re-estimated total events into patients and study duration using
# the app's survival machinery (gsSurv / gsSurvCalendar / nSurvival).
ssr_survival_translation <- function(design, total_events, design_info = NULL,
                                     design_params = NULL) {
  if (!is_survival_design(design, design_info)) return(NULL)
  is_gssurv <- inherits(design, "gsSurv")
  events_planned <- design$n.I[design$k]
  events_stage1 <- design$n.I[1]
  extra_events <- total_events - events_planned
  time_units <- if (!is.null(design_info$time_units)) design_info$time_units
                else if (!is.null(design_params$time_units)) design_params$time_units
                else "Time units"

  if (is_gssurv) {
    n_planned <- max(design$N)
    T_planned <- design$T[design$k]
    R_vec <- as.numeric(design$R)
    minfup <- design$minfup
    gamma_vec <- as.numeric(design$gamma)
    ratio <- design$ratio
    lambdaC <- design$lambdaC
    hr <- exp(design$delta1)
    hr0 <- design$hr0
    eta <- design$etaC
    n_ia1 <- design$N[1]
    T_ia1 <- design$T[1]
  } else {
    # events_mode (nSurvival + gsDesign)
    n_planned <- design$nFixSurv * (events_planned / design$n.fix)
    T_planned <- if (!is.null(design_params$study_duration)) design_params$study_duration else NA_real_
    R_vec <- if (!is.null(design_params$enroll_duration)) design_params$enroll_duration else NA_real_
    minfup <- if (!is.na(T_planned) && !is.na(R_vec)) max(0, T_planned - R_vec) else NA_real_
    gamma_vec <- if (!is.na(R_vec) && R_vec > 0) n_planned / R_vec else NA_real_
    ratio <- if (!is.null(design_info$ratio)) design_info$ratio
             else if (!is.null(design_params$ratio)) design_params$ratio else 1
    lambdaC <- if (!is.null(design_info$lambdaC)) design_info$lambdaC else NA_real_
    hr <- if (!is.null(design_params$hr)) design_params$hr else exp(design$delta1)
    hr0 <- if (!is.null(design$hr0)) design$hr0 else 1
    eta <- if (!is.null(design_params$eta)) design_params$eta else 0
    n_ia1 <- NA_real_
    T_ia1 <- NA_real_
  }

  # Early stop at IA1
  if (total_events <= events_stage1 + 1e-6 && total_events < events_planned - 1e-6) {
    return(list(
      time_units = time_units,
      events_planned = events_planned,
      events_adapted = total_events,
      extra_events = extra_events,
      n_planned = n_planned,
      T_planned = T_planned,
      n_fixed_dur = n_ia1,
      extra_patients_fixed_dur = if (!is.na(n_ia1)) n_ia1 - n_planned else NA_real_,
      gamma_fixed_dur = gamma_vec,
      T_extended = T_ia1,
      extra_duration = if (!is.na(T_ia1) && !is.na(T_planned)) T_ia1 - T_planned else NA_real_,
      n_extended = n_ia1,
      extra_patients_extended = if (!is.na(n_ia1)) n_ia1 - n_planned else NA_real_
    ))
  }

  # Unchanged (outside promising zone)
  if (abs(extra_events) < 1e-6) {
    return(list(
      time_units = time_units,
      events_planned = events_planned,
      events_adapted = total_events,
      extra_events = 0,
      n_planned = n_planned,
      T_planned = T_planned,
      n_fixed_dur = n_planned,
      extra_patients_fixed_dur = 0,
      gamma_fixed_dur = gamma_vec,
      T_extended = T_planned,
      extra_duration = 0,
      n_extended = n_planned,
      extra_patients_extended = 0
    ))
  }

  # Translation 1: Hold study duration T and accrual duration R fixed; scale
  # enrollment rate gamma (proportional to target events under nSurv/eEvents).
  scale_factor <- total_events / events_planned
  n_fixed_dur <- n_planned * scale_factor
  extra_patients_fixed_dur <- n_fixed_dur - n_planned
  gamma_fixed_dur <- gamma_vec * scale_factor

  # Translation 2: Hold enrollment rate gamma and minimum follow-up fixed;
  # extend accrual duration R (and total study duration T) via nSurv(beta=NULL).
  T_extended <- NA_real_
  extra_duration <- NA_real_
  n_extended <- NA_real_
  extra_patients_extended <- NA_real_
  can_solve_dur <- !any(is.na(c(lambdaC, R_vec, minfup, gamma_vec))) &&
                   all(R_vec > 0) && all(gamma_vec > 0)
  if (can_solve_dur) {
    sol <- tryCatch({
      eval_d <- function(extra_R) {
        R_new <- R_vec
        R_new[length(R_new)] <- R_new[length(R_new)] + extra_R
        T_new <- sum(R_new) + minfup
        ns <- gsDesign::nSurv(lambdaC = lambdaC, hr = hr, hr0 = hr0,
                              eta = eta, gamma = gamma_vec, R = R_new,
                              T = T_new, minfup = minfup, ratio = ratio,
                              beta = NULL)
        list(diff = ns$d - total_events, T_new = T_new, n_new = ns$n)
      }
      hi <- max(50, sum(R_vec) * 4, T_planned * 4)
      while (eval_d(hi)$diff < 0 && hi < 1e5) hi <- hi * 2
      if (eval_d(hi)$diff >= 0) {
        root <- stats::uniroot(function(x) eval_d(x)$diff,
                               interval = c(0, hi))$root
        eval_d(root)
      } else NULL
    }, error = function(e) NULL)
    if (!is.null(sol)) {
      T_extended <- sol$T_new
      extra_duration <- T_extended - T_planned
      n_extended <- sol$n_new
      extra_patients_extended <- n_extended - n_planned
    }
  }

  list(
    time_units = time_units,
    events_planned = events_planned,
    events_adapted = total_events,
    extra_events = extra_events,
    n_planned = n_planned,
    T_planned = T_planned,
    n_fixed_dur = n_fixed_dur,
    extra_patients_fixed_dur = extra_patients_fixed_dur,
    gamma_fixed_dur = gamma_fixed_dur,
    T_extended = T_extended,
    extra_duration = extra_duration,
    n_extended = n_extended,
    extra_patients_extended = extra_patients_extended
  )
}

# Wrapper around gsDesign::ssrCP() for 2-stage designs.
# Accepts either interim standardized z1 or observed hazard ratio hr_obs.
ssr_reestimate <- function(design, z1 = NULL, cpadj = c(0.5, 1 - beta),
                           maxinc = 2, beta = design$beta, z2 = z2NC,
                           hr_obs = NULL, design_info = NULL,
                           design_params = NULL) {
  if (is.null(design) || !inherits(design, "gsDesign")) {
    stop("design must be a gsDesign object.")
  }
  if (design$k != 2L) {
    stop("This SSR implementation covers 2-stage designs only (ssrCP requires k = 2).")
  }
  if (is.null(beta) || !is.numeric(beta) || length(beta) != 1L ||
      is.na(beta) || beta <= 0 || beta >= 1) {
    stop("Target beta (1 - target conditional power) must be between 0 and 1.")
  }
  if (is.null(cpadj) || !is.numeric(cpadj) || length(cpadj) != 2L ||
      any(is.na(cpadj)) || cpadj[1] <= 0 || cpadj[2] >= 1 ||
      cpadj[1] >= cpadj[2]) {
    stop("Promising-zone range cpadj must be two increasing values strictly between 0 and 1.")
  }
  if (is.null(maxinc) || !is.numeric(maxinc) || length(maxinc) != 1L ||
      is.na(maxinc) || maxinc <= 1) {
    stop("Maximum fold-increase (maxinc) must be greater than 1.")
  }
  z2_fn <- combination_test_fn(z2)
  z2_name <- combination_test_name(z2_fn)

  if (is.null(z1)) {
    if (is.null(hr_obs)) {
      stop("Provide either interim z1 or observed hazard ratio hr_obs.")
    }
    if (!is_survival_design(design, design_info) && is.null(design$hr0) &&
        is.null(design_params$hr)) {
      stop("Observed hazard ratio applies to time-to-event designs only.")
    }
    z1 <- hr_to_z1(
      design, hr_obs,
      ratio = if (!is.null(design_info$ratio)) design_info$ratio
              else design_params$ratio,
      hr0 = if (!is.null(design$hr0)) design$hr0 else design_params$hr0,
      hr1 = if (!is.null(design$delta1) && design$delta1 != 0) exp(design$delta1)
            else design_params$hr
    )
  }
  if (!is.numeric(z1) || length(z1) == 0L || any(!is.finite(z1))) {
    stop("Interim z1 must be finite numeric value(s).")
  }

  # ssrCP() and Power.ssrCP() require finite lower bounds; for one-sided
  # designs (test.type == 1) with no futility bound, use -10 (matching lower_bounds()).
  design_work <- design
  if (is.null(design_work$lower$bound)) {
    design_work$lower <- list(bound = rep(-10, design_work$k))
  }

  ssr_res <- gsDesign::ssrCP(
    z1 = z1, maxinc = maxinc, beta = beta,
    cpadj = cpadj, x = design_work, z2 = z2_fn
  )

  stage1_info <- design$n.I[1]
  planned_total_info <- design$n.I[2]
  planned_stage2_info <- planned_total_info - stage1_info
  total_info <- ssr_res$dat$n2
  stage2_info <- total_info - stage1_info
  extra_info <- total_info - planned_total_info
  cp <- ssr_res$dat$CP
  z2_crit <- ssr_res$dat$z2
  capped <- total_info >= maxinc * planned_total_info - 1e-6

  lb1 <- if (!is.null(design$lower$bound)) design$lower$bound[1] else -Inf
  ub1 <- design$upper$bound[1]
  zone <- vapply(seq_along(z1), function(i) {
    if (z1[i] >= ub1) {
      "Efficacy stop at IA1"
    } else if (z1[i] <= lb1) {
      "Futility stop at IA1"
    } else if (cp[i] >= cpadj[1] && cp[i] <= cpadj[2]) {
      if (capped[i]) "Promising zone (capped at maxinc)"
      else "Promising zone (re-estimated)"
    } else if (cp[i] < cpadj[1]) {
      "Unfavorable zone (keep planned)"
    } else {
      "Favorable zone (keep planned)"
    }
  }, character(1))

  power_df <- tryCatch(
    gsDesign::Power.ssrCP(ssr_res, theta = c(0, design$delta)),
    error = function(e) NULL
  )

  curve_res <- NULL
  surv <- NULL
  if (length(z1) == 1L) {
    z_lo <- if (is.finite(lb1) && lb1 > -4) min(-0.5, lb1 - 0.25, z1 - 0.25)
            else min(0, z1 - 0.25)
    z_hi <- max(ub1 + 0.3, z1 + 0.25)
    z_grid <- seq(z_lo, z_hi, length.out = 151)
    curve_res <- tryCatch(
      gsDesign::ssrCP(z1 = z_grid, maxinc = maxinc, beta = beta,
                      cpadj = cpadj, x = design_work, z2 = z2_fn),
      error = function(e) NULL
    )
    surv <- ssr_survival_translation(
      design, total_info, design_info = design_info,
      design_params = design_params
    )
  }

  list(
    ssr = ssr_res,
    curve = curve_res,
    z1 = z1,
    hr_obs = hr_obs,
    cp = cp,
    z2_crit = z2_crit,
    z2_method = z2_name,
    cpadj = cpadj,
    maxinc = maxinc,
    beta = beta,
    stage1_info = stage1_info,
    planned_stage2_info = planned_stage2_info,
    planned_total_info = planned_total_info,
    stage2_info = stage2_info,
    total_info = total_info,
    extra_info = extra_info,
    capped = capped,
    zone = zone,
    power = power_df,
    survival = surv
  )
}

ssr_summary_text <- function(res, design_info = NULL) {
  is_surv <- !is.null(res$survival)
  unit_label <- if (is_surv) "events" else "sample size / information"
  comb_desc <- combination_test_label(res$z2_method)
  interim_desc <- if (!is.null(res$hr_obs)) {
    sprintf("observed HR = %.3f (standardized z1 = %.3f)", res$hr_obs, res$z1)
  } else {
    sprintf("interim z1 = %.3f", res$z1)
  }
  action_desc <- if (grepl("Promising zone", res$zone[1])) {
    sprintf(
      paste0("falls inside the promising zone, increasing total %s from %.1f ",
             "to %.1f (stage-2 %s from %.1f to %.1f%s)"),
      unit_label, res$planned_total_info, res$total_info,
      unit_label, res$planned_stage2_info, res$stage2_info,
      if (isTRUE(res$capped[1])) ", capped at maxinc" else ""
    )
  } else if (grepl("stop at IA1", res$zone[1])) {
    sprintf("crosses the Stage-1 stopping boundary (%s), ending the trial at %.1f %s",
            res$zone[1], res$total_info, unit_label)
  } else {
    sprintf("falls outside the promising zone (%s), retaining the planned total %s of %.1f",
            res$zone[1], unit_label, res$planned_total_info)
  }
  surv_desc <- if (is_surv && res$extra_info[1] > 1e-6) {
    s <- res$survival
    paste0(
      sprintf(" Translating the %.1f extra events into trial logistics requires %.1f total patients (+%.1f) if study duration stays at %.1f %s",
              s$extra_events, s$n_fixed_dur, s$extra_patients_fixed_dur,
              s$T_planned, s$time_units),
      if (!is.na(s$T_extended)) {
        sprintf(", or %.1f %s (+%.1f) and %.1f total patients (+%.1f) if enrollment rate is held fixed and accrual/follow-up are extended.",
                s$T_extended, s$time_units, s$extra_duration,
                s$n_extended, s$extra_patients_extended)
      } else "."
    )
  } else ""
  pwr_desc <- if (!is.null(res$power) && nrow(res$power) >= 2L) {
    sprintf(" Unconditional power under the design alternative is %.4f (Type I error under H0 = %.4f).",
            res$power$Power[2], res$power$Power[1])
  } else ""

  paste0(
    sprintf(
      paste0("This unblinded sample size re-estimation applies a promising-zone rule ",
             "(conditional power in [%.2f, %.2f], target conditional power %.2f, ",
             "maximum fold-increase %.2fx) combined with the %s. ",
             "Using the %s preserves the overall Type I error rate across Stage 1 and Stage 2, ",
             "whereas naively re-powering on the observed interim effect with a conventional ",
             "unweighted test would inflate Type I error. At %s (conditional power = %.3f, ",
             "stage-2 critical Z = %.3f), the interim result %s.%s%s"),
      res$cpadj[1], res$cpadj[2], 1 - res$beta, res$maxinc, comb_desc,
      comb_desc, interim_desc, res$cp[1], res$z2_crit[1], action_desc,
      surv_desc, pwr_desc
    )
  )
}

ssr_summary_table <- function(res, design_info = NULL) {
  is_surv <- !is.null(res$survival)
  unit_lbl <- if (is_surv) "Events" else "Information / N"
  metrics <- c(
    paste("Stage 1", unit_lbl),
    paste("Stage 2", unit_lbl),
    paste("Total", unit_lbl),
    paste("Extra", unit_lbl, "vs. planned"),
    "Interim z1",
    "Interim conditional power (CP)",
    "Stage 2 critical Z (z2)",
    "Decision / zone"
  )
  planned <- c(
    round(res$stage1_info, 1),
    round(res$planned_stage2_info, 1),
    round(res$planned_total_info, 1),
    0,
    NA_character_,
    NA_character_,
    NA_character_,
    "Planned 2-stage design"
  )
  adapted <- c(
    round(res$stage1_info, 1),
    round(res$stage2_info[1], 1),
    round(res$total_info[1], 1),
    round(res$extra_info[1], 1),
    round(res$z1[1], 3),
    round(res$cp[1], 4),
    round(res$z2_crit[1], 3),
    res$zone[1]
  )
  if (is_surv) {
    s <- res$survival
    metrics <- c(
      metrics,
      "Patients N (fixed study duration)",
      "Extra patients (fixed study duration)",
      paste0("Study duration (", s$time_units, ", fixed enroll rate)"),
      "Patients N (extended duration)"
    )
    planned <- c(
      planned,
      round(s$n_planned, 1),
      0,
      if (!is.na(s$T_planned)) round(s$T_planned, 1) else NA_character_,
      round(s$n_planned, 1)
    )
    adapted <- c(
      adapted,
      if (!is.na(s$n_fixed_dur)) round(s$n_fixed_dur, 1) else NA_character_,
      if (!is.na(s$extra_patients_fixed_dur)) round(s$extra_patients_fixed_dur, 1) else NA_character_,
      if (!is.na(s$T_extended)) round(s$T_extended, 1) else NA_character_,
      if (!is.na(s$n_extended)) round(s$n_extended, 1) else NA_character_
    )
  }
  data.frame(Metric = metrics, Planned = planned, Re_estimated = adapted,
             stringsAsFactors = FALSE)
}

ssr_power_table <- function(res) {
  if (is.null(res$power)) {
    return(data.frame(Message = "Unconditional power unavailable for this configuration.",
                      stringsAsFactors = FALSE))
  }
  df <- res$power
  df$Scenario <- if (nrow(df) == 2L) c("Null (H0)", "Alternative (H1)")
                 else paste0("Scenario ", seq_len(nrow(df)))
  data.frame(
    Scenario = df$Scenario,
    Theta = round(df$theta, 4),
    Delta = round(df$delta, 4),
    Unconditional_Power = round(df$Power, 4),
    Expected_Info = round(df$en, 1),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# Design outputs
# ---------------------------------------------------------------------------
# Tabular summary (gsBoundSummary) as a data frame. gsBoundSummary already
# returns a data frame in gsDesign 3.x.
design_table <- function(d, info) {
  logdelta <- inherits(d, "gsSurv") || isTRUE(info$events_mode)
  if (logdelta) {
    gsBoundSummary(d, logdelta = TRUE, ratio = info$ratio,
                   timename = info$time_units, tdigits = 1)
  } else {
    gsBoundSummary(d, ratio = info$ratio, timename = info$time_units,
                   tdigits = 1)
  }
}

# Per-analysis counts for bounds plots, matching gsBoundSummary():
# cumulative events for time-to-event designs, cumulative N otherwise.
bounds_plot_counts <- function(d, info = NULL) {
  n_i <- d$n.I
  if (inherits(d, "gsSurv")) {
    rounded <- round(n_i)
    close <- is.finite(n_i) &
      abs(n_i - rounded) <= sqrt(.Machine$double.eps) * pmax(1, abs(n_i))
    n_i[close] <- rounded[close]
    ceiling(n_i)
  } else if (!is.null(d$n.fix) && d$n.fix > 1) {
    ceiling(n_i)
  } else {
    round(n_i, 2)
  }
}

bounds_x_labels <- function(d, info = NULL) {
  counts <- bounds_plot_counts(d, info)
  frac_lbl <- round(d$timing, 2)
  if (is_survival_design(d, info)) {
    paste0(frac_lbl, "\n", counts, " events")
  } else {
    paste0(frac_lbl, "\nN = ", counts)
  }
}

build_design_plot <- function(d, info, plot_type) {
  k <- d$k
  timing <- d$timing
  is_tte <- is_survival_design(d, info)
  x_labels <- bounds_x_labels(d, info)
  x_title <- if (is_tte) {
    "Information fraction (cumulative events)"
  } else {
    "Information fraction (cumulative N)"
  }
  if (plot_type == "bounds_z") {
    df <- data.frame(
      Analysis = rep(1:k, 2),
      Information = rep(timing, 2),
      Z = c(d$upper$bound,
            if (!is.null(d$lower$bound)) d$lower$bound else rep(NA, k)),
      Bound = rep(c("Efficacy (upper)", "Futility (lower)"),
                  each = k)
    )
    df <- df[is.finite(df$Z), ]
    ggplot(df, aes(x = Information, y = Z, color = Bound)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      geom_line(linewidth = 1) + geom_point(size = 3) +
      geom_text(aes(label = round(Z, 2)), vjust = -0.9, size = 3.5,
                show.legend = FALSE) +
      scale_x_continuous(breaks = timing, labels = x_labels,
                         expand = expansion(mult = c(0.08, 0.08))) +
      labs(title = "Group sequential boundaries (Z-scale)",
           x = x_title, y = "Critical value (Z)") +
      theme_minimal(base_size = 13) + theme(legend.position = "bottom")
  } else if (plot_type == "bounds_p") {
    df <- data.frame(
      Analysis = rep(1:k, 2),
      Information = rep(timing, 2),
      p = c(1 - pnorm(d$upper$bound),
            if (!is.null(d$lower$bound)) pnorm(d$lower$bound)
            else rep(NA, k)),
      Bound = rep(c("Efficacy (upper)", "Futility (lower)"), each = k)
    )
    df <- df[is.finite(df$p), ]
    ggplot(df, aes(x = Information, y = p, color = Bound)) +
      geom_line(linewidth = 1) + geom_point(size = 3) +
      geom_text(aes(label = signif(p, 3)), vjust = -0.9, size = 3.5,
                show.legend = FALSE) +
      scale_x_continuous(breaks = timing, labels = x_labels,
                         expand = expansion(mult = c(0.08, 0.08))) +
      scale_y_log10() +
      labs(title = "Nominal p-value bounds (one-sided)",
           x = x_title, y = "Nominal p-value (log scale)") +
      theme_minimal(base_size = 13) + theme(legend.position = "bottom")
  } else if (plot_type == "power") {
    # gsProbability gives per-analysis crossing probabilities; the
    # cumulative curve is their running sum.
    cum1 <- cumsum(crossing_probs(d, d$delta))
    cum0 <- cumsum(crossing_probs(d, 0))
    df <- data.frame(
      Analysis = rep(1:k, 2),
      Information = rep(timing, 2),
      Prob = c(cum1, cum0),
      Scenario = rep(c("Under H1 (power)", "Under H0 (type I error)"),
                     each = k)
    )
    ggplot(df, aes(x = Information, y = Prob, color = Scenario)) +
      geom_line(linewidth = 1) + geom_point(size = 3) +
      geom_text(aes(label = round(Prob, 3)), vjust = -0.9, size = 3.5,
                show.legend = FALSE) +
      scale_x_continuous(breaks = timing, labels = round(timing, 2)) +
      ylim(0, 1) +
      labs(title = "Cumulative probability of crossing the efficacy bound",
           x = "Information fraction", y = "Cumulative probability") +
      theme_minimal(base_size = 13) + theme(legend.position = "bottom")
  } else { # enrollment / events over time (TTE)
    if (!inherits(d, "gsSurv")) {
      plot.new()
      title("Enrollment and events plot is available for time-to-event designs only.")
      return(invisible())
    }
    tt <- d$T
    ev <- d$eDC + d$eDE
    df <- data.frame(Time = tt, Events = ev)
    ggplot(df, aes(x = Time, y = Events)) +
      geom_line(linewidth = 1, color = "steelblue") +
      geom_point(size = 3, color = "steelblue") +
      geom_text(aes(label = round(Events, 1)), vjust = -0.9, size = 3.5) +
      labs(title = "Expected cumulative events at each analysis",
           x = paste0("Calendar time (", info$time_units, ")"),
           y = "Expected events") +
      theme_minimal(base_size = 13)
  }
}

# Short textual summary of a design.
design_text <- function(d, info) {
  # d$en is a length-2 vector: expected sample size under H0, then under H1.
  # d$n.I[d$k] is the maximum sample size (or total events for TTE).
  gs_n <- if (inherits(d, "gsSurv")) {
    max(d$N)
  } else if (isTRUE(info$events_mode)) {
    d$nFixSurv
  } else {
    d$n.I[d$k]
  }
  lines <- c(
    paste0("Endpoint type: ", info$endpoint),
    paste0("Number of analyses: ", d$k, " (",
           d$k - 1, " interim ", if (d$k - 1 == 1) "analysis" else "analyses",
           " + final)"),
    paste0("One-sided alpha: ", format(d$alpha, digits = 4),
           "; power: ", format(1 - d$beta, digits = 4)),
    paste0("Test type: ", d$test.type,
           switch(as.character(d$test.type),
             "1" = " (one-sided)",
             "2" = " (two-sided symmetric)",
             "3" = " (two-sided asymmetric, beta-spending, binding futility)",
             "4" = " (two-sided asymmetric, beta-spending, non-binding futility)",
             "5" = " (two-sided asymmetric, H0 lower-bound spending, binding futility)",
             "6" = " (two-sided asymmetric, H0 lower-bound spending, non-binding futility)",
             "")),
    paste0("Upper spending function: ", info$sfu_name,
           if (!is.null(d$upper$param)) paste0(" (parameter: ",
             paste(d$upper$param, collapse = ", "), ")") else ""),
    if (!is.null(d$lower$bound) && any(is.finite(d$lower$bound)))
      paste0("Lower spending function: ", info$sfl_name,
             if (!is.null(d$lower$param)) paste0(" (parameter: ",
               paste(d$lower$param, collapse = ", "), ")") else "")
    else "Lower bound: none (efficacy only)",
    paste0("Fixed-design sample size: ", round(info$n_total, 1)),
    paste0("Group-sequential sample size: ", round(gs_n, 1)),
    if (inherits(d, "gsSurv") || isTRUE(info$events_mode))
      paste0("Total events: ", round(d$n.I[d$k], 1))
    else NULL,
    if (inherits(d, "gsSurv") && !is.null(info$gamma_derived))
      paste0("Enrollment rate (adjusted to obtain power): ",
             paste(round(info$gamma_derived, 2), collapse = ", "),
             " per ", info$time_units)
    else NULL,
    if (isTRUE(info$calendar_mode))
      paste0("Calendar times of analyses: ",
             paste(round(info$calendar_times, 1), collapse = ", "),
             " ", info$time_units)
    else NULL,
    if (!is.null(info$study_duration_solved))
      paste0("Study duration (solved): ",
             round(info$study_duration_solved, 1), " ", info$time_units,
             "; enrollment duration extended to ",
             round(info$enroll_duration_solved, 1))
    else NULL,
    paste0("Upper (efficacy) bounds (Z): ",
           paste(round(d$upper$bound, 3), collapse = ", ")),
    if (!is.null(d$lower$bound) && any(is.finite(d$lower$bound)))
      paste0("Lower (futility) bounds (Z): ",
             paste(round(d$lower$bound, 3), collapse = ", "))
    else NULL,
    paste0("Cumulative alpha spent: ",
           paste(round(cumsum(d$upper$spend), 4), collapse = ", ")),
    if (!is.null(d$lower$spend) && any(d$lower$spend > 0))
      paste0(lower_spend_labels(d$test.type)$cum,
             paste(round(cumsum(d$lower$spend), 4), collapse = ", "))
    else NULL,
    paste0("Expected sample size under H0: ", round(d$en[1], 1)),
    paste0("Expected sample size under H1: ", round(d$en[2], 1))
  )
  paste(lines[!vapply(lines, is.null, logical(1))], collapse = "\n")
}

# R code that reproduces the design (used by the Report tab).
design_code <- function(p) {
  sf_call <- function(name) {
    if (name == "None") return("NULL")
    switch(name,
      "LDOF" = "sfLDOF", "LDPocock" = "sfLDPocock", "HSD" = "sfHSD",
      "Power" = "sfPower", "Logistic" = "sfLogistic", "Points" = "sfPoints")
  }
  sf_par <- function(name, gamma, rho, nu, points_a) {
    if (name %in% c("HSD", "Power", "Logistic")) {
      switch(name, "HSD" = gamma, "Power" = rho, "Logistic" = nu)
    } else if (name == "Points") {
      sprintf("c(%s)", points_a)
    } else "NULL"
  }
  k <- p$n_interim + 1L
  timing <- if (p$equal_spacing) {
    sprintf("timing = (1:%d) / %d", k, k)
  } else {
    sprintf("timing = c(%s, 1)", p$info_frac)
  }
  test.type <- testing_to_test_type(p$testing)
  common <- sprintf(paste0(
    "  k = %d, test.type = %d, alpha = %s, beta = %s,\n",
    "  %s,\n",
    "  sfu = %s, sfupar = %s,\n",
    "  sfl = %s, sflpar = %s"),
    k, test.type, p$alpha, 1 - p$power, timing,
    sf_call(p$sfu_name),
    sf_par(p$sfu_name, p$sfu_gamma, p$sfu_rho, p$sfu_nu, p$sfu_points_a),
    if (p$sfl_name == "None") "NULL" else sf_call(p$sfl_name),
    if (p$sfl_name == "None") "NULL" else
      sf_par(p$sfl_name, p$sfl_gamma, p$sfl_rho, p$sfl_nu, p$sfl_points_a))
  # gsSurvCalendar takes no k or timing argument (k comes from the length
  # of calendarTime).
  common_cal <- sprintf(paste0(
    "  test.type = %d, alpha = %s, beta = %s,\n",
    "  sfu = %s, sfupar = %s,\n",
    "  sfl = %s, sflpar = %s"),
    test.type, p$alpha, 1 - p$power,
    sf_call(p$sfu_name),
    sf_par(p$sfu_name, p$sfu_gamma, p$sfu_rho, p$sfu_nu, p$sfu_points_a),
    if (p$sfl_name == "None") "NULL" else sf_call(p$sfl_name),
    if (p$sfl_name == "None") "NULL" else
      sf_par(p$sfl_name, p$sfl_gamma, p$sfl_rho, p$sfl_nu, p$sfl_points_a))
  lambdaC <- control_hazard(p$control_spec, p$control_median,
                            p$control_fail_rate, p$control_fail_time,
                            p$control_surv_rate, p$control_surv_time)
  enr_model <- if (identical(p$adjust_var, "Vary enrollment rate (Lachin-Foulkes)")) {
    "linear"
  } else {
    "step"
  }
  enr <- enrollment_gamma_R(p$enroll_rate, p$rampup, p$enroll_duration,
                            model = enr_model)
  gamma_R <- function() {
    if (length(enr$gamma) > 1L) {
      sprintf("gamma = c(%s), R = c(%s)",
              paste(as.character(signif(enr$gamma, 15)), collapse = ", "),
              paste(as.character(signif(enr$R, 15)), collapse = ", "))
    } else {
      sprintf("gamma = %s, R = %s",
              as.character(signif(enr$gamma, 15)),
              as.character(signif(enr$R, 15)))
    }
  }
  body <- switch(p$endpoint,
    "Time-to-event" = {
      if (identical(p$timing_type, "Calendar-based")) {
        sprintf(paste0("x <- gsSurvCalendar(\n%s,\n",
                       "  lambdaC = %s, hr = %s, hr0 = %s, eta = %s,\n",
                       "  %s, minfup = %s, ratio = %s,\n",
                       "  calendarTime = c(%s))"),
                common_cal, format(lambdaC, digits = 6), p$hr, p$hr0, p$eta,
                gamma_R(), p$minfup, p$ratio, p$calendar_times)
      } else if (identical(p$adjust_var, "Number of events")) {
        sprintf(paste0(
          "ss <- nSurvival(lambda1 = %s, lambda2 = %s * %s,\n",
          "  Ts = %s, Tr = %s, eta = %s, ratio = %s,\n",
          "  alpha = %s, beta = %s, sided = %d)\n\n",
          "x <- gsDesign(\n%s,\n",
          "  n.fix = ss$nEvents, nFixSurv = ss$n, delta1 = log(%s))\n",
          "x$hr0 <- %s  # for HR-at-bound calculations in gsBoundSummary()"),
          format(lambdaC, digits = 6), format(lambdaC, digits = 6), p$hr,
          p$study_duration, p$enroll_duration, p$eta, p$ratio,
          p$alpha, 1 - p$power, if (test.type == 1L) 1L else 2L,
          common, p$hr, p$hr0)
      } else if (identical(p$adjust_var, "Study duration")) {
        sprintf(paste0("x <- gsSurv(\n%s,\n",
                       "  lambdaC = %s, hr = %s, hr0 = %s, eta = %s,\n",
                       "  %s, T = NULL, minfup = %s, ratio = %s)"),
                common, format(lambdaC, digits = 6), p$hr, p$hr0, p$eta,
                gamma_R(), p$minfup, p$ratio)
      } else if (identical(p$adjust_var, "Vary enrollment rate (Lachin-Foulkes)")) {
        sprintf(paste0("x <- gsSurv(\n%s,\n",
                       "  lambdaC = %s, hr = %s, hr0 = %s, eta = %s,\n",
                       "  %s, T = %s, minfup = %s, ratio = %s,\n",
                       "  method = \"LachinFoulkes\")"),
                common, format(lambdaC, digits = 6), p$hr, p$hr0, p$eta,
                gamma_R(), p$study_duration, p$minfup, p$ratio)
      } else {
        sprintf(paste0("x <- gsSurv(\n%s,\n",
                       "  lambdaC = %s, hr = %s, hr0 = %s, eta = %s,\n",
                       "  %s, T = %s, minfup = %s, ratio = %s)"),
                common, format(lambdaC, digits = 6), p$hr, p$hr0, p$eta,
                gamma_R(), p$study_duration, p$minfup, p$ratio)
      }
    },
    "Binomial" = {
      bf <- binomial_fixed(p$p1, p$p2, p$alpha, 1 - p$power, p$ratio,
                           if (test.type == 1L) 1L else 2L,
                           p$bin_scale, p$delta0)
      sprintf(paste0("x <- gsDesign(\n%s,\n",
                     "  n.fix = %s, delta = %s, delta0 = 0, delta1 = %s)\n",
                     "# fixed-design N from nBinomial(p1 = %s, p2 = %s, ",
                     "scale = \"%s\")"),
              common, format(bf$n, digits = 6), format(bf$delta, digits = 6),
              format(bf$delta, digits = 6), p$p1, p$p2, p$bin_scale)
    },
    "Normal" = {
      nf <- normal_fixed(p$effect, p$sd_c, p$sd_e, p$alpha, 1 - p$power,
                         p$ratio, if (test.type == 1L) 1L else 2L, p$delta0)
      sprintf(paste0("x <- gsDesign(\n%s,\n",
                     "  n.fix = %s, delta = %s, delta0 = 0, delta1 = %s)\n",
                     "# fixed-design N from nNormal(delta1 = %s, sd = %s, ",
                     "sd2 = %s)"),
              common, format(nf$n, digits = 6), format(nf$delta, digits = 6),
              format(nf$delta, digits = 6),
              p$effect, p$sd_c, p$sd_e)
    },
    sprintf(paste0("x <- gsDesign(\n%s,\n",
                   "  n.fix = %s, delta = %s, delta0 = 0, delta1 = %s)"),
            common, p$n_fixed, p$delta_std, p$delta_std)
  )
  paste0(
    "library(gsDesign)\n\n",
    "# Group sequential design reproduced from the Group Sequential Design Explorer\n",
    "# Endpoint type: ", p$endpoint, "\n\n",
    body, "\n\n",
    "summary(x)\n",
    "gsBoundSummary(x)\n"
  )
}

# R code that reproduces a bound update (used by the Update Bounds tab).
# `d` is the base design, `fracs` the information fractions of the updated
# design, `spend_all_final` the final-analysis spending strategy.
update_code <- function(d, fracs, spend_all_final) {
  k_new <- length(fracs)
  paste0(
    "library(gsDesign)\n\n",
    "# Update bounds for the design created on the Create Design tab\n",
    "# (design parameters reproduced from the saved design object)\n\n",
    sprintf("x <- gsDesign(k = %d, test.type = %d, alpha = %s, beta = %s,\n",
            d$k, d$test.type, d$alpha, d$beta),
    sprintf("  timing = c(%s), sfu = %s, sfupar = c(%s),\n",
            paste(d$timing, collapse = ", "),
            sf_fn_name(d$upper$sf),
            paste(d$upper$param, collapse = ", ")),
    sprintf("  sfl = %s, sflpar = c(%s),\n",
            sf_fn_name(d$lower$sf), paste(d$lower$param, collapse = ", ")),
    sprintf("  n.fix = %s, delta = %s, delta0 = %s, delta1 = %s)\n\n",
            d$n.fix, format(d$delta, digits = 6),
            format(d$delta0, digits = 6), format(d$delta1, digits = 6)),
    sprintf("# Observed / planned information fractions: c(%s)\n",
            paste(fracs, collapse = ", ")),
    sprintf("y <- gsDesign(k = %d, test.type = x$test.type, alpha = x$alpha,\n",
            k_new),
    sprintf("  beta = x$beta, n.fix = x$n.fix,\n"),
    sprintf("  n.I = c(%s) * x$n.I[x$k], maxn.IPlan = x$n.I[x$k],\n",
            paste(fracs, collapse = ", ")),
    sprintf("  nFixSurv = x$nFixSurv,\n"),
    sprintf("  sfu = x$upper$sf, sfupar = x$upper$param,\n"),
    sprintf("  sfl = x$lower$sf, sflpar = x$lower$param,\n"),
    sprintf("  delta = x$delta, delta0 = x$delta0, delta1 = x$delta1,\n"),
    sprintf("  usTime = c(%s))\n\n",
            paste(if (isTRUE(spend_all_final)) c(fracs[-k_new], 1) else fracs,
                  collapse = ", ")),
    "summary(y)\n",
    "gsBoundSummary(y)\n"
  )
}

# Re-runnable R code for sample size re-estimation via gsDesign::ssrCP().
ssr_code <- function(design, z1 = NULL, cpadj = c(0.5, 1 - beta),
                     maxinc = 2, beta = design$beta, z2 = z2NC,
                     hr_obs = NULL, ratio = NULL, hr0 = NULL, hr1 = NULL,
                     include_design = TRUE) {
  if (is.null(design) || !inherits(design, "gsDesign")) {
    stop("design must be a gsDesign object.")
  }
  if (design$k != 2L) {
    stop("ssr_code requires a 2-stage design (k = 2).")
  }
  z2_name <- combination_test_name(combination_test_fn(z2))
  fmt_par <- function(par) {
    if (is.null(par)) "NULL" else sprintf("c(%s)", paste(par, collapse = ", "))
  }

  design_block <- if (isTRUE(include_design)) {
    paste0(
      "# Underlying 2-stage group sequential design\n",
      sprintf("x <- gsDesign(k = %d, test.type = %d, alpha = %s, beta = %s,\n",
              design$k, design$test.type, design$alpha, design$beta),
      sprintf("  timing = c(%s), sfu = %s, sfupar = %s,\n",
              paste(design$timing, collapse = ", "),
              sf_fn_name(design$upper$sf), fmt_par(design$upper$param)),
      sprintf("  sfl = %s, sflpar = %s,\n",
              sf_fn_name(design$lower$sf), fmt_par(design$lower$param)),
      sprintf("  n.fix = %s, delta = %s, delta0 = %s, delta1 = %s)\n",
              format(design$n.fix, digits = 15),
              format(design$delta, digits = 15),
              format(design$delta0, digits = 15),
              format(design$delta1, digits = 15)),
      "\n"
    )
  } else ""

  z1_line <- if (!is.null(hr_obs)) {
    r <- if (!is.null(ratio)) ratio else if (!is.null(design$ratio)) design$ratio else 1
    h0 <- if (!is.null(hr0)) hr0 else if (!is.null(design$hr0)) design$hr0 else 1
    h1 <- if (!is.null(hr1)) hr1
          else if (!is.null(design$delta1) && design$delta1 != 0) exp(design$delta1)
          else 0.7
    sprintf("z1 <- hrn2z(hr = %s, n = x$n.I[1], ratio = %s, hr0 = %s, hr1 = %s)\n",
            hr_obs, r, h0, h1)
  } else {
    sprintf("z1 <- %s\n", if (is.null(z1)) 1.5 else z1)
  }

  lb1 <- if (!is.null(design$lower$bound)) design$lower$bound[1] else -Inf
  z_lo <- if (is.finite(lb1) && lb1 > -4) min(-0.5, lb1 - 0.25) else 0
  z_hi <- design$upper$bound[1] + 0.3

  paste0(
    "library(gsDesign)\n\n",
    "# Unblinded sample size re-estimation (SSR) via promising-zone conditional power\n",
    "# Combination test preserves Type I error across Stage 1 and Stage 2.\n\n",
    design_block,
    "x_ssr <- x\n",
    "if (is.null(x_ssr$lower$bound)) x_ssr$lower <- list(bound = rep(-10, x_ssr$k))\n\n",
    z1_line,
    "ssr <- ssrCP(\n",
    sprintf("  z1 = z1, x = x_ssr,\n"),
    sprintf("  cpadj = c(%s, %s), maxinc = %s, beta = %s, z2 = %s\n",
            cpadj[1], cpadj[2], maxinc, beta, z2_name),
    ")\n",
    "ssr$dat\n",
    "Power.ssrCP(ssr, theta = c(0, x$delta))\n\n",
    "if (interactive() || isTRUE(getOption(\"knitr.in.progress\"))) {\n",
    sprintf("  ssr_curve <- ssrCP(z1 = seq(%s, %s, length.out = 151), x = x_ssr,\n",
            round(z_lo, 2), round(z_hi, 2)),
    sprintf("    cpadj = c(%s, %s), maxinc = %s, beta = %s, z2 = %s)\n",
            cpadj[1], cpadj[2], maxinc, beta, z2_name),
    "  plot(ssr_curve)\n",
    "}\n"
  )
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- navbarPage(
  title = "Group Sequential Design Explorer",
  id = "main_tabs",

  # ============================ CREATE DESIGN ==============================
  tabPanel(
    "Create Design",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Design Parameters"),
        tabsetPanel(
          id = "param_tabs", type = "tabs",

          # ---- Sample Size ----
          tabPanel(
            "Sample Size",
            br(),
            selectInput("endpoint", "Endpoint type",
                        choices = c("Time-to-event", "Binomial", "Normal",
                                    "Fixed design N"),
                        selected = "Time-to-event"),
            numericInput("alpha", "alpha (1-sided)", value = 0.025,
                         min = 0.0001, max = 0.5, step = 0.001),
            numericInput("power", "Power", value = 0.9,
                         min = 0.5, max = 0.999, step = 0.01),
            numericInput("ratio",
                         "Randomization ratio (experimental : control)",
                         value = 1, min = 0.1, max = 10, step = 0.1),
            textInput("time_units", "Time units", value = "Months"),
            conditionalPanel(
              "input.endpoint == 'Time-to-event'",
              selectInput("adjust_var",
                          "Variable to adjust to obtain desired power",
                          choices = c("Sample size", "Number of events",
                                      "Study duration",
                                      "Vary enrollment rate (Lachin-Foulkes)"),
                          selected = "Sample size"),
              helpText("'Sample size' scales the enrollment rate using a
                       half-rate ramp-up; 'Number of events' solves fixed-design
                       events via nSurvival; 'Study duration' holds the
                       enrollment rate fixed and solves for T; 'Vary enrollment
                       rate (Lachin-Foulkes)' solves for the steady-state
                       enrollment rate using a linear ramp from 0 to full rate
                       over the ramp-up period."),
              numericInput("hr", "Hazard ratio (H1)", value = 0.7,
                           min = 0.01, max = 5, step = 0.01),
              numericInput("hr0", "Hazard ratio (H0)", value = 1,
                           min = 0.01, max = 5, step = 0.01),
              numericInput("eta", "Censoring (dropout) rate", value = 0,
                           min = 0, max = 1, step = 0.01)
            ),
            conditionalPanel(
              "input.endpoint == 'Binomial'",
              numericInput("p1", "Control response rate", value = 0.3,
                           min = 0.001, max = 0.999, step = 0.01),
              numericInput("p2", "Experimental response rate", value = 0.45,
                           min = 0.001, max = 0.999, step = 0.01),
              selectInput("bin_scale", "Treatment effect scale",
                          choices = c("Difference" = "Difference",
                                      "Risk ratio" = "RR",
                                      "Odds ratio" = "OR"),
                          selected = "Difference"),
              numericInput("delta0", "H0 difference", value = 0,
                           step = 0.01),
              helpText("For risk ratio and odds ratio, the H0 difference
                       is on the log scale (0 = no difference).")
            ),
            conditionalPanel(
              "input.endpoint == 'Normal'",
              numericInput("effect",
                           "Treatment effect (alternative hypothesis)",
                           value = 1, step = 0.1),
              numericInput("delta0", "H0 difference", value = 0,
                           step = 0.1),
              numericInput("sd_c", "Standard deviation (control)",
                           value = 1, min = 0.01, step = 0.1),
              numericInput("sd_e", "Standard deviation (experimental)",
                           value = 1, min = 0.01, step = 0.1)
            ),
            conditionalPanel(
              "input.endpoint == 'Fixed design N'",
              numericInput("n_fixed", "N for fixed design", value = 100,
                           min = 2, step = 1),
              numericInput("delta_std", "Standardized treatment effect",
                           value = 0.5, step = 0.05)
            )
          ),

          # ---- Timing ----
          tabPanel(
            "Timing",
            br(),
            selectInput("timing_type", "Timing type",
                        choices = c("Information-based", "Calendar-based"),
                        selected = "Information-based"),
            conditionalPanel(
              "input.endpoint == 'Time-to-event' && input.timing_type == 'Calendar-based'",
              textInput("calendar_times",
                        "Calendar times of analyses (comma-separated)",
                        value = "12, 18"),
              helpText("Analyses occur at these calendar times; spending
                       is by information fraction at those times
                       (gsSurvCalendar). The number of interim analyses
                       above is ignored in calendar mode.")
            ),
            numericInput("n_interim", "Number of interim analyses",
                         value = 1, min = 0, max = 9, step = 1),
            checkboxInput("equal_spacing", "Equal information spacing",
                          value = TRUE),
            conditionalPanel(
              "!input.equal_spacing",
              textInput("info_frac",
                        "Information fraction at interim analyses
                        (comma-separated)",
                        value = "0.5"),
              helpText("Enter one value per interim analysis, increasing,
                       between 0 and 1. The final analysis is at 1.")
            ),
            helpText("Interim analyses must occur prior to enrollment
                     duration + minimum follow-up.")
          ),

          # ---- Boundaries ----
          tabPanel(
            "Boundaries",
            br(),
            selectInput("testing", "Testing",
                        choices = c(
                          "One-sided" = "one-sided",
                          "Two-sided symmetric" = "two-sided symmetric",
                          "Two-sided asymmetric, non-binding futility" =
                            "two-sided asymmetric, non-binding",
                          "Two-sided asymmetric, binding futility" =
                            "two-sided asymmetric, binding",
                          "Two-sided asymmetric, non-binding futility [H0 spending]" =
                            "two-sided asymmetric, non-binding [H0 spending]",
                          "Two-sided asymmetric, binding futility [H0 spending]" =
                            "two-sided asymmetric, binding [H0 spending]"),
                        selected = "one-sided"),
            helpText("Asymmetric options use beta-spending under H1 by default; ",
                     "[H0 spending] options compute lower-bound spending under H0. ",
                     "Binding futility assumes stopping if the lower bound is crossed."),
            h5("Upper spending"),
            selectInput("sfu_name", "Spending function",
                        choices = SPENDING_CHOICES, selected = "LDOF"),
            conditionalPanel(
              "input.sfu_name == 'HSD'",
              numericInput("sfu_gamma", "Gamma", value = -4, step = 0.5)
            ),
            conditionalPanel(
              "input.sfu_name == 'Power'",
              numericInput("sfu_rho", "Rho", value = 1, min = 0, step = 0.1)
            ),
            conditionalPanel(
              "input.sfu_name == 'Logistic'",
              numericInput("sfu_nu", "Nu", value = 0.5, step = 0.1)
            ),
            conditionalPanel(
              "input.sfu_name == 'Points'",
              textInput("sfu_points_a",
                        "Cumulative alpha-spend at interim analyses
                        (comma-separated proportions)",
                        value = "0.4"),
              helpText("One proportion per interim analysis, increasing,
                       between 0 and 1. The final analysis spends the
                       remaining alpha.")
            ),
            h5("Lower spending"),
            selectInput("sfl_name", "Spending function",
                        choices = c("None" = "None", SPENDING_CHOICES),
                        selected = "None"),
            conditionalPanel(
              "input.sfl_name == 'HSD'",
              numericInput("sfl_gamma", "Gamma", value = -4, step = 0.5)
            ),
            conditionalPanel(
              "input.sfl_name == 'Power'",
              numericInput("sfl_rho", "Rho", value = 1, min = 0, step = 0.1)
            ),
            conditionalPanel(
              "input.sfl_name == 'Logistic'",
              numericInput("sfl_nu", "Nu", value = 0.5, step = 0.1)
            ),
            conditionalPanel(
              "input.sfl_name == 'Points'",
              textInput("sfl_points_a",
                        "Cumulative lower-bound spend at interim analyses
                        (comma-separated proportions)",
                        value = "0.4"),
              helpText("One proportion per interim analysis, increasing,
                       between 0 and 1.")
            ),
            hr(),
            h5("Spending summary"),
            verbatimTextOutput("spending_summary")
          ),

          # ---- Failure Rates (TTE) ----
          tabPanel(
            "Failure Rates",
            br(),
            conditionalPanel(
              "input.endpoint == 'Time-to-event'",
              selectInput("control_spec",
                          "Control failure rate specification",
                          choices = c("Control median" = "median",
                                      "Control failure rate" = "failrate",
                                      "Control survival rate" = "survrate"),
                          selected = "median"),
              conditionalPanel(
                "input.control_spec == 'median'",
                numericInput("control_median", "Control median",
                             value = 12, min = 0.1, step = 0.5)
              ),
              conditionalPanel(
                "input.control_spec == 'failrate'",
                numericInput("control_fail_rate", "Control failure rate",
                             value = 0.2, min = 0.001, max = 0.999,
                             step = 0.01),
                numericInput("control_fail_time", "Time", value = 12,
                             min = 0.1, step = 0.5)
              ),
              conditionalPanel(
                "input.control_spec == 'survrate'",
                numericInput("control_surv_rate", "Control survival rate",
                             value = 0.5, min = 0.001, max = 0.999,
                             step = 0.01),
                numericInput("control_surv_time", "Time", value = 12,
                             min = 0.1, step = 0.5)
              ),
              helpText("Failure rates are assumed exponential. The control
                       hazard is derived from the specification above.")
            ),
            conditionalPanel(
              "input.endpoint != 'Time-to-event'",
              helpText("Failure rates apply to time-to-event designs only.")
            )
          ),

          # ---- Enrollment (TTE) ----
          tabPanel(
            "Enrollment",
            br(),
            conditionalPanel(
              "input.endpoint == 'Time-to-event'",
              numericInput("enroll_rate", "Steady-state enrollment rate",
                           value = 10, min = 0.01, step = 1),
              numericInput("enroll_duration", "Enrollment duration",
                           value = 12, min = 0.1, step = 0.5),
              numericInput("minfup", "Minimum follow-up duration",
                           value = 12, min = 0, step = 0.5),
              numericInput("rampup", "Enrollment ramp-up duration",
                           value = 0, min = 0, step = 0.5),
              numericInput("study_duration", "Maximum time (study duration)",
                           value = 24, min = 0.1, step = 0.5),
              helpText("Ramp-up is included within the total enrollment duration
                       (ramp-up followed by steady-state enrollment for the
                       remaining duration). When 'Sample size' is selected,
                       gsSurv scales the enrollment rate using a half-rate
                       ramp-up. When 'Vary enrollment rate (Lachin-Foulkes)' is
                       selected, enrollment rises linearly from 0 to the
                       steady-state rate over the ramp-up period, then remains
                       constant, and gsSurv solves for the steady-state rate.
                       When 'Study duration' is selected, study duration T is
                       solved for with the enrollment rate held fixed.")
            ),
            conditionalPanel(
              "input.endpoint != 'Time-to-event'",
              helpText("Enrollment applies to time-to-event designs only.")
            )
          )
        )
      ),

      mainPanel(
        width = 8,
        h4("Design Output"),
        tabsetPanel(
          id = "output_tabs", type = "tabs",
          tabPanel(
            "Plot",
            br(),
            selectInput("plot_type", "Plot type",
                        choices = c(
                          "Efficacy and futility bounds (Z-scale)" = "bounds_z",
                          "Nominal p-value bounds" = "bounds_p",
                          "Cumulative power" = "power",
                          "Enrollment and events over time" = "enroll"),
                        selected = "bounds_z"),
            plotOutput("design_plot", height = "520px")
          ),
          tabPanel(
            "Tabular",
            br(),
            DT::dataTableOutput("design_table"),
            br(),
            downloadButton("download_csv", "Download table (CSV)")
          ),
          tabPanel(
            "Text",
            br(),
            verbatimTextOutput("design_text")
          ),
          tabPanel(
            "Report",
            br(),
            p("The R code below reproduces this design with the gsDesign
              package. Download it as an R Markdown file to re-run later."),
            verbatimTextOutput("design_code"),
            br(),
            downloadButton("download_rmd", "Download R Markdown (.Rmd)"),
            downloadButton("download_html", "Download HTML report")
          )
        )
      )
    )
  ),

  # ============================ UPDATE BOUNDS ==============================
  tabPanel(
    "Update Bounds",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Bound Update Parameters"),
        checkboxInput("use_current_design",
                      "Use the design from the Create Design tab",
                      value = TRUE),
        conditionalPanel(
          "!input.use_current_design",
          fileInput("update_design_file",
                    "Upload a saved design (.rds)",
                    accept = ".rds")
        ),
        numericInput("ub_n_analyses", "Total number of analyses",
                     value = 3, min = 1, max = 10, step = 1),
        numericInput("ub_done", "Analyses completed so far",
                     value = 1, min = 1, max = 9, step = 1),
        textInput("ub_info_frac",
                  "Observed information fractions at completed analyses
                  (comma-separated)",
                  value = "0.5"),
        numericInput("ub_final_frac",
                     "Information fraction at final analysis",
                     value = 1, min = 0.05, max = 1, step = 0.05),
        selectInput("ub_final_strategy",
                    "Final analysis alpha spending strategy",
                    choices = c(
                      "Use spending function at final analysis" = "spending",
                      "Spend all remaining alpha at final analysis" =
                        "spend-all"),
                    selected = "spending"),
        helpText("Bounds are updated by re-running gsDesign() with the
                 observed information (n.I) and the planned maximum
                 information (maxn.IPlan). Future interim analyses, if
                 any, are placed at equal information spacing between the
                 last observed fraction and the final fraction. The
                 spend-all strategy only differs from the spending-function
                 strategy when the final analysis is at less than full
                 information (final fraction < 1): it then spends all
                 remaining alpha at the final analysis instead of only the
                 amount the spending function allocates at that fraction.")
      ),
      mainPanel(
        width = 8,
        h4("Bound Update Output"),
        tabsetPanel(
          id = "ub_output_tabs", type = "tabs",
          tabPanel(
            "Tabular",
            br(),
            DT::dataTableOutput("ub_table"),
            br(),
            downloadButton("ub_download_csv", "Download table (CSV)")
          ),
          tabPanel(
            "Report",
            br(),
            verbatimTextOutput("ub_code"),
            br(),
            downloadButton("ub_download_rmd", "Download R Markdown (.Rmd)")
          )
        )
      )
    )
  ),

  # ========================== SAMPLE SIZE RE-ESTIMATION ====================
  tabPanel(
    "Sample Size Re-estimation",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("SSR Parameters"),
        helpText("Uses the 2-stage design from the Create Design tab. Sample
                 size is adapted inside the promising zone using a combination
                 test to preserve Type I error."),
        selectInput("ssr_input_mode", "Interim statistic input",
                    choices = c("Interim Z-value (z1)" = "z1",
                                "Observed hazard ratio (HR)" = "hr"),
                    selected = "z1"),
        conditionalPanel(
          "input.ssr_input_mode == 'z1'",
          numericInput("ssr_z1", "Interim standardized Z-value (z1)",
                       value = 1.5, step = 0.05)
        ),
        conditionalPanel(
          "input.ssr_input_mode == 'hr'",
          numericInput("ssr_hr_obs", "Observed interim hazard ratio (HR)",
                       value = 0.80, min = 0.01, max = 5, step = 0.01),
          helpText("Available for time-to-event designs; converted to z1 using
                   planned Stage-1 events.")
        ),
        numericInput("ssr_cpadj_low", "Promising zone lower bound (CP min)",
                     value = 0.5, min = 0.01, max = 0.98, step = 0.05),
        numericInput("ssr_cpadj_high", "Promising zone upper bound (CP max)",
                     value = 0.9, min = 0.02, max = 0.99, step = 0.05),
        numericInput("ssr_maxinc", "Maximum fold-increase (maxinc)",
                     value = 2, min = 1.05, max = 10, step = 0.1),
        numericInput("ssr_target_cp", "Target conditional power (1 - beta)",
                     value = 0.9, min = 0.5, max = 0.99, step = 0.05),
        selectInput("ssr_z2", "Combination test",
                    choices = COMBINATION_TESTS, selected = "z2NC")
      ),
      mainPanel(
        width = 8,
        h4("Sample Size Re-estimation Output"),
        uiOutput("ssr_guard_msg"),
        tabsetPanel(
          id = "ssr_output_tabs", type = "tabs",
          tabPanel(
            "Summary & Tables",
            br(),
            verbatimTextOutput("ssr_summary"),
            h5("Re-estimated Stage-2 and Total Information / Events"),
            DT::dataTableOutput("ssr_table"),
            br(),
            h5("Unconditional Operating Characteristics (Power.ssrCP)"),
            DT::dataTableOutput("ssr_power_table")
          ),
          tabPanel(
            "Plot",
            br(),
            plotOutput("ssr_plot", height = "520px")
          ),
          tabPanel(
            "Report",
            br(),
            p("Re-runnable R code reproducing the SSR calculation with
              gsDesign::ssrCP()."),
            verbatimTextOutput("ssr_code"),
            br(),
            downloadButton("ssr_download_rmd", "Download R Markdown (.Rmd)")
          )
        )
      )
    )
  ),

  # ============================ SAVE / RESTORE =============================
  tabPanel(
    "Save / Restore",
    fluidRow(
      column(
        6,
        h4("Save design"),
        p("Download the current design (parameters and the computed
          gsDesign object) to restore it later."),
        downloadButton("download_rds", "Download design (.rds)"),
        br(), br(),
        downloadButton("download_json",
                       "Download parameters (.json)")
      ),
      column(
        6,
        h4("Restore design"),
        p("Upload a design file saved from this app. All design
          parameters are restored into the Create Design tab."),
        fileInput("restore_file", "Choose a design file (.rds)",
                  accept = ".rds"),
        verbatimTextOutput("restore_status")
      )
    )
  ),

  # ================================ ABOUT ==================================
  tabPanel(
    "About",
    fluidRow(
      column(
        8, offset = 1,
        h3("About this app"),
        p("This is a web interface to the open-source R package gsDesign
          for designing group sequential clinical trials. It was built
          independently with Shiny and calls the gsDesign package through
          its public API; it contains no code copied from any other web
          application."),
        h4("Features"),
        tags$ul(
          tags$li(strong("Create design: "), "designs for time-to-event,
                  binomial, and normal endpoints, as well as extending a
                  fixed-design sample size to a group sequential design."),
          tags$li("Information-based design with flexible timing and any
                  number of interim analyses."),
          tags$li("Spending-function boundaries: O'Brien-Fleming, Pocock,
                  Lan-DeMets, Hwang-Shih-DeCani, power family, logistic,
                  and custom spending points, for efficacy and futility."),
          tags$li("For time-to-event (proportional hazards) designs,
                  enrollment rates, dropout rates, and event rates can be
                  specified; expected calendar times of analyses are
                  shown."),
          tags$li("Tabular output that can be copied into a word
                  processor, a brief textual summary, and several plots."),
          tags$li("An R Markdown report generator that saves gsDesign
                  code which can be re-run to reproduce the design."),
          tags$li(strong("Update bounds: "), "update bounds at the time
                  of analysis, with a flexible number of total analyses
                  and alpha-spending strategies for the final analysis."),
          tags$li(strong("Sample size re-estimation: "), "unblinded promising-zone
                  sample size re-estimation for 2-stage designs via
                  gsDesign::ssrCP(), with combination tests (z2NC, z2Z,
                  z2Fisher), unconditional power via Power.ssrCP(), and
                  patient/duration translation for time-to-event trials."),
          tags$li(strong("Save and restore design: "), "save and restore
                  all parameters when creating a design or updating
                  bounds.")
        ),
        h4("Contributors"),
        p("gsDesign was created by Keaven Anderson, PhD, and is
          maintained by Nan Xiao, PhD. This web interface is an
          independent implementation built on the gsDesign package."),
        h4("License"),
        p("The gsDesign R package is licensed under GPL (>= 3). This
          application is provided for designing group sequential trials
          and carries no warranty; all calculations should be verified
          before use in a real trial."),
        h4("References"),
        tags$ul(
          tags$li(a("gsDesign on CRAN",
                    href = "https://cran.r-project.org/package=gsDesign")),
          tags$li(a("gsDesign documentation",
                    href = "https://keaven.github.io/gsDesign/")),
          tags$li("Jennison, C. and Turnbull, B. W. (2000). Group
                  Sequential Methods with Applications to Clinical Trials.
                  Chapman & Hall/CRC.")
        )
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Input registry (for save / restore)
# ---------------------------------------------------------------------------
INPUT_TYPES <- list(
  endpoint = "select", alpha = "numeric", power = "numeric",
  ratio = "numeric", time_units = "text", testing = "select",
  n_interim = "numeric", equal_spacing = "checkbox",
  info_frac = "text", timing_type = "select", calendar_times = "text",
  sfu_name = "select", sfu_gamma = "numeric", sfu_rho = "numeric",
  sfu_nu = "numeric", sfu_points_a = "text",
  sfl_name = "select", sfl_gamma = "numeric", sfl_rho = "numeric",
  sfl_nu = "numeric", sfl_points_a = "text",
  adjust_var = "select", hr = "numeric", hr0 = "numeric", eta = "numeric",
  control_spec = "select", control_median = "numeric",
  control_fail_rate = "numeric", control_fail_time = "numeric",
  control_surv_rate = "numeric", control_surv_time = "numeric",
  study_duration = "numeric", minfup = "numeric",
  enroll_rate = "numeric", enroll_duration = "numeric", rampup = "numeric",
  p1 = "numeric", p2 = "numeric", bin_scale = "select", delta0 = "numeric",
  effect = "numeric", sd_c = "numeric", sd_e = "numeric",
  n_fixed = "numeric", delta_std = "numeric",
  ssr_input_mode = "select", ssr_z1 = "numeric", ssr_hr_obs = "numeric",
  ssr_cpadj_low = "numeric", ssr_cpadj_high = "numeric",
  ssr_maxinc = "numeric", ssr_target_cp = "numeric", ssr_z2 = "select"
)

collect_params <- function(input) {
  p <- lapply(names(INPUT_TYPES), function(id) input[[id]])
  names(p) <- names(INPUT_TYPES)
  p
}

DESIGN_INPUT_NAMES <- setdiff(
  names(INPUT_TYPES),
  c("ssr_input_mode", "ssr_z1", "ssr_hr_obs", "ssr_cpadj_low",
    "ssr_cpadj_high", "ssr_maxinc", "ssr_target_cp", "ssr_z2")
)

# Information fractions for the updated design: observed fractions for the
# completed analyses, then (if the total number of analyses exceeds the
# completed ones plus the final) equally spaced future interim fractions
# between the last observed fraction and the final fraction, then the final
# analysis at `final_frac`.
update_fracs <- function(obs, m, k_new, final_frac = 1) {
  if (k_new < m + 1L) return(NULL)
  if (k_new == m + 1L) return(c(obs, final_frac))
  n_future <- k_new - m - 1L
  future <- obs[m] + (final_frac - obs[m]) * seq_len(n_future) / (n_future + 1L)
  c(obs, future, final_frac)
}

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {

  # --- current design -----------------------------------------------------
  params <- reactive(collect_params(input))

  design_params <- reactive({
    p <- lapply(DESIGN_INPUT_NAMES, function(id) input[[id]])
    names(p) <- DESIGN_INPUT_NAMES
    p
  })

  built <- reactive({
    p <- design_params()
    req(p$alpha, p$power, p$endpoint)
    build_design(p)
  })

  design_obj <- reactive({
    b <- built()
    if (!is.null(b$error)) {
      showNotification(b$error, type = "error", duration = 8)
      return(NULL)
    }
    b$design
  })

  design_info <- reactive({
    b <- built()
    b$info
  })

  # --- spending summary ---------------------------------------------------
  output$spending_summary <- renderText({
    d <- design_obj()
    if (is.null(d)) return("No design yet.")
    paste0(
      "Total alpha: ", format(d$alpha, digits = 4), "\n",
      "Alpha spent at each analysis: ",
      paste(round(d$upper$spend, 4), collapse = ", "), "\n",
      "Cumulative alpha spent: ",
      paste(round(cumsum(d$upper$spend), 4), collapse = ", "), "\n",
      if (!is.null(d$lower$spend) && any(d$lower$spend > 0)) {
        lbl <- lower_spend_labels(d$test.type)
        paste0(lbl$each,
               paste(round(d$lower$spend, 4), collapse = ", "), "\n",
               lbl$cum,
               paste(round(cumsum(d$lower$spend), 4), collapse = ", "))
      } else "Lower spending: none"
    )
  })

  # --- plots --------------------------------------------------------------
  output$design_plot <- renderPlot({
    d <- design_obj()
    info <- design_info()
    req(d, info)
    build_design_plot(d, info, input$plot_type)
  })

  # --- tabular output -----------------------------------------------------
  table_df <- reactive({
    d <- design_obj()
    info <- design_info()
    req(d, info)
    as.data.frame(design_table(d, info))
  })

  output$design_table <- DT::renderDataTable({
    DT::datatable(table_df(), rownames = FALSE,
                  options = list(pageLength = 25, dom = "t",
                                 scrollX = TRUE))
  })

  output$download_csv <- downloadHandler(
    filename = function() "gsdesign_summary.csv",
    content = function(file) write.csv(table_df(), file, row.names = FALSE)
  )

  # --- text output --------------------------------------------------------
  output$design_text <- renderText({
    d <- design_obj()
    info <- design_info()
    req(d, info)
    design_text(d, info)
  })

  # --- report -------------------------------------------------------------
  code_text <- reactive({
    p <- design_params()
    req(p$endpoint)
    design_code(p)
  })

  output$design_code <- renderText(code_text())

  full_report_rmd <- reactive({
    d <- design_obj()
    ssr_section <- ""
    if (!is.null(d) && d$k == 2L) {
      ev <- ssr_eval()
      if (is.null(ev$error) && !is.null(ev$res)) {
        ssr_section <- paste0(
          "\n## Sample Size Re-estimation (SSR)\n\n",
          "```{r}\n", ssr_code_text(), "```\n"
        )
      }
    }
    paste0(
      "---\ntitle: \"Group Sequential Design Report\"\n",
      "output: html_document\n---\n\n",
      "```{r setup, include=FALSE}\n",
      "knitr::opts_chunk$set(echo = TRUE)\n```\n\n",
      "## Design\n\n",
      "```{r}\n", code_text(), "```\n",
      ssr_section
    )
  })

  output$download_rmd <- downloadHandler(
    filename = function() "gsdesign_report.Rmd",
    content = function(file) {
      writeLines(full_report_rmd(), file)
    }
  )

  output$download_html <- downloadHandler(
    filename = function() "gsdesign_report.html",
    content = function(file) {
      if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        stop("The rmarkdown package is not installed on the server; ",
             "download the .Rmd file instead.")
      }
      tmp <- tempfile(fileext = ".Rmd")
      writeLines(full_report_rmd(), tmp)
      out <- rmarkdown::render(tmp, quiet = TRUE)
      file.copy(out, file, overwrite = TRUE)
    }
  )

  # --- update bounds ------------------------------------------------------
  base_design <- reactive({
    if (isTRUE(input$use_current_design)) {
      list(design = design_obj(), info = design_info())
    } else {
      req(input$update_design_file)
      obj <- readRDS(input$update_design_file$datapath)
      list(design = obj$design, info = obj$info)
    }
  })

  # Parsed, validated update inputs: list(fracs, spend_all) or NULL.
  update_inputs <- reactive({
    obs <- parse_num_vector(input$ub_info_frac)
    obs <- obs[!is.na(obs)]
    m <- as.integer(input$ub_done)
    k_new <- as.integer(input$ub_n_analyses)
    final_frac <- suppressWarnings(as.numeric(input$ub_final_frac))
    if (length(obs) != m || any(obs <= 0) || any(obs >= 1) ||
        is.unsorted(obs)) {
      showNotification(paste0("Observed information fractions must be ", m,
                              " increasing values between 0 and 1."),
                       type = "error", duration = 8)
      return(NULL)
    }
    if (is.null(final_frac) || length(final_frac) != 1L ||
        is.na(final_frac) || final_frac <= obs[m] || final_frac > 1) {
      showNotification("Final information fraction must be greater than
                       the last observed fraction and at most 1.",
                       type = "error", duration = 8)
      return(NULL)
    }
    fracs <- update_fracs(obs, m, k_new, final_frac)
    if (is.null(fracs)) {
      showNotification("Total number of analyses must be at least the
                       number completed plus one (the final analysis).",
                       type = "error", duration = 8)
      return(NULL)
    }
    list(fracs = fracs,
         spend_all = identical(input$ub_final_strategy, "spend-all"))
  })

  updated_bounds <- reactive({
    bd <- base_design()
    req(bd$design)
    ui <- update_inputs()
    req(ui)
    tryCatch(
      update_design_bounds(bd$design, ui$fracs, ui$spend_all),
      error = function(e) {
        showNotification(paste("Bound update failed:",
                               conditionMessage(e)),
                         type = "error", duration = 8)
        NULL
      }
    )
  })

  ub_table_df <- reactive({
    u <- updated_bounds()
    req(u)
    bd <- base_design()
    logdelta <- inherits(bd$design, "gsSurv") ||
      isTRUE(bd$info$events_mode)
    as.data.frame(gsBoundSummary(u, logdelta = logdelta,
                                 ratio = bd$info$ratio,
                                 timename = bd$info$time_units, tdigits = 1))
  })

  output$ub_table <- DT::renderDataTable({
    DT::datatable(ub_table_df(), rownames = FALSE,
                  options = list(pageLength = 25, dom = "t",
                                 scrollX = TRUE))
  })

  output$ub_download_csv <- downloadHandler(
    filename = function() "gsdesign_updated_bounds.csv",
    content = function(file) write.csv(ub_table_df(), file, row.names = FALSE)
  )

  ub_code_text <- reactive({
    bd <- base_design()
    req(bd$design)
    ui <- update_inputs()
    req(ui)
    update_code(bd$design, ui$fracs, ui$spend_all)
  })

  output$ub_code <- renderText(ub_code_text())

  output$ub_download_rmd <- downloadHandler(
    filename = function() "gsdesign_bound_update.Rmd",
    content = function(file) {
      rmd <- paste0(
        "---\ntitle: \"Group Sequential Bound Update\"\n",
        "output: html_document\n---\n\n",
        "```{r setup, include=FALSE}\n",
        "knitr::opts_chunk$set(echo = TRUE)\n```\n\n",
        "## Bound update\n\n",
        "```{r}\n",
        isolate(ub_code_text()),
        "```\n"
      )
      writeLines(rmd, file)
    }
  )

  # --- sample size re-estimation (SSR) ------------------------------------
  ssr_eval <- reactive({
    d <- design_obj()
    info <- design_info()
    p <- params()
    if (is.null(d)) {
      return(list(res = NULL, error = "No valid base design on the Create Design tab."))
    }
    if (d$k != 2L) {
      return(list(
        res = NULL,
        error = sprintf(
          paste0("This SSR implementation covers 2-stage designs only ",
                 "(ssrCP requires k = 2). The current design has k = %d stages; ",
                 "set Number of interim analyses to 1 on the Create Design tab."),
          d$k
        )
      ))
    }
    mode <- if (!is.null(input$ssr_input_mode)) input$ssr_input_mode else "z1"
    z1_val <- if (identical(mode, "z1")) input$ssr_z1 else NULL
    hr_val <- if (identical(mode, "hr")) input$ssr_hr_obs else NULL
    cpadj <- c(input$ssr_cpadj_low, input$ssr_cpadj_high)
    beta_target <- 1 - input$ssr_target_cp

    tryCatch({
      res <- ssr_reestimate(
        design = d,
        z1 = z1_val,
        cpadj = cpadj,
        maxinc = input$ssr_maxinc,
        beta = beta_target,
        z2 = input$ssr_z2,
        hr_obs = hr_val,
        design_info = info,
        design_params = p
      )
      list(res = res, error = NULL)
    }, error = function(e) {
      list(res = NULL, error = conditionMessage(e))
    })
  })

  ssr_result <- reactive({
    ev <- ssr_eval()
    if (!is.null(ev$error)) NULL else ev$res
  })

  output$ssr_guard_msg <- renderUI({
    ev <- ssr_eval()
    if (is.null(ev$error)) return(NULL)
    div(class = "alert alert-warning", ev$error)
  })

  output$ssr_summary <- renderText({
    ev <- ssr_eval()
    if (!is.null(ev$error)) return(ev$error)
    ssr_summary_text(ev$res, design_info())
  })

  ssr_table_df <- reactive({
    res <- ssr_result()
    req(res)
    ssr_summary_table(res, design_info())
  })

  output$ssr_table <- DT::renderDataTable({
    DT::datatable(ssr_table_df(), rownames = FALSE,
                  options = list(pageLength = 25, dom = "t",
                                 scrollX = TRUE))
  })

  ssr_power_df <- reactive({
    res <- ssr_result()
    req(res)
    ssr_power_table(res)
  })

  output$ssr_power_table <- DT::renderDataTable({
    DT::datatable(ssr_power_df(), rownames = FALSE,
                  options = list(pageLength = 10, dom = "t",
                                 scrollX = TRUE))
  })

  output$ssr_plot <- renderPlot({
    ev <- ssr_eval()
    if (!is.null(ev$error) || is.null(ev$res) || is.null(ev$res$curve)) {
      plot.new()
      title(if (!is.null(ev$error)) ev$error
            else "SSR plot requires a valid 2-stage design.")
      return(invisible())
    }
    res <- ev$res
    ylab <- if (!is.null(res$survival)) "Adapted total events"
            else "Adapted total sample size / information"
    plot(res$curve, ylab = ylab, lwd = 2)
    abline(h = res$planned_total_info, lty = 3, col = "grey45")
    abline(h = res$maxinc * res$planned_total_info, lty = 2, col = "steelblue")
    abline(v = res$z1[1], lty = 2, col = "firebrick")
    points(res$z1[1], res$total_info[1], pch = 19, col = "firebrick", cex = 1.3)
    legend("topleft",
           legend = c("Adapted total", "Planned total",
                      sprintf("Max cap (%.2fx)", res$maxinc),
                      sprintf("Observed z1 = %.2f", res$z1[1])),
           lty = c(1, 3, 2, 2), pch = c(NA, NA, NA, 19),
           col = c("black", "grey45", "steelblue", "firebrick"),
           bty = "n", cex = 0.9)
  })

  ssr_code_text <- reactive({
    ev <- ssr_eval()
    d <- design_obj()
    info <- design_info()
    if (!is.null(ev$error) || is.null(d) || d$k != 2L) {
      return(paste0("# ", if (!is.null(ev$error)) ev$error
                          else "SSR requires a 2-stage design (k = 2)."))
    }
    mode <- if (!is.null(input$ssr_input_mode)) input$ssr_input_mode else "z1"
    ssr_code(
      design = d,
      z1 = if (identical(mode, "z1")) input$ssr_z1 else NULL,
      cpadj = c(input$ssr_cpadj_low, input$ssr_cpadj_high),
      maxinc = input$ssr_maxinc,
      beta = 1 - input$ssr_target_cp,
      z2 = input$ssr_z2,
      hr_obs = if (identical(mode, "hr")) input$ssr_hr_obs else NULL,
      ratio = info$ratio,
      hr0 = if (!is.null(d$hr0)) d$hr0 else input$hr0,
      hr1 = if (!is.null(d$delta1) && d$delta1 != 0) exp(d$delta1) else input$hr
    )
  })

  output$ssr_code <- renderText(ssr_code_text())

  output$ssr_download_rmd <- downloadHandler(
    filename = function() "gsdesign_ssr_report.Rmd",
    content = function(file) {
      rmd <- paste0(
        "---\ntitle: \"Sample Size Re-estimation Report\"\n",
        "output: html_document\n---\n\n",
        "```{r setup, include=FALSE}\n",
        "knitr::opts_chunk$set(echo = TRUE)\n```\n\n",
        "## Sample Size Re-estimation (SSR)\n\n",
        "```{r}\n",
        isolate(ssr_code_text()),
        "```\n"
      )
      writeLines(rmd, file)
    }
  )

  # --- save / restore -----------------------------------------------------
  output$download_rds <- downloadHandler(
    filename = function() "gsdesign_design.rds",
    content = function(file) {
      saveRDS(list(params = params(), design = design_obj(),
                   info = design_info()), file)
    }
  )

  output$download_json <- downloadHandler(
    filename = function() "gsdesign_params.json",
    content = function(file) {
      writeLines(jsonlite::toJSON(params(), auto_unbox = TRUE, pretty = TRUE),
                 file)
    }
  )

  restore_msg <- reactiveVal("No file restored yet.")
  output$restore_status <- renderText(restore_msg())

  observeEvent(input$restore_file, {
    req(input$restore_file)
    obj <- tryCatch(readRDS(input$restore_file$datapath),
                    error = function(e) e)
    if (inherits(obj, "error")) {
      restore_msg(paste("Could not read file:", conditionMessage(obj)))
      return()
    }
    if (is.null(obj$params)) {
      restore_msg("This file does not contain saved design parameters.")
      return()
    }
    for (id in names(obj$params)) {
      type <- INPUT_TYPES[[id]]
      val <- obj$params[[id]]
      if (is.null(type) || is.null(val)) next
      # Only update inputs that exist in the current session.
      if (is.null(input[[id]])) next
      tryCatch({
        if (type == "numeric") {
          updateNumericInput(session, id, value = val)
        } else if (type == "text") {
          updateTextInput(session, id, value = val)
        } else if (type == "select") {
          updateSelectInput(session, id, selected = val)
        } else if (type == "checkbox") {
          updateCheckboxInput(session, id, value = isTRUE(val))
        }
      }, error = function(e) NULL)
    }
    restore_msg(paste0("Restored design from ", input$restore_file$name,
                       " (endpoint: ", obj$params$endpoint, ")."))
  })
}

# ---------------------------------------------------------------------------
shinyApp(ui = ui, server = server)
