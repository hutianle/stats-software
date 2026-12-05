# Validation script for the Group Sequential Design Explorer (v3).
# Run: Rscript test_validation.R
# Validates gsDesign 3.11.0 API usage and the app's own helper functions
# (build_design, design_power, design_table, design_text, design_code,
# update_design_bounds) by sourcing app.R (shinyApp() is not launched).
suppressPackageStartupMessages(library(gsDesign))

ok <- function(name, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", name))

cat("=== 1. Two-look O'Brien-Fleming (Lan-DeMets) design ===\n")
# Classic 2-look OF bounds at information fractions 0.5 / 1.
d2 <- gsDesign(k = 2, test.type = 1, alpha = 0.025, beta = 0.1,
               sfu = sfLDOF, timing = c(0.5, 1))
cat("LDOF upper bounds:", d2$upper$bound, "\n")
ok("LDOF 2-look bounds = 2.9626 / 1.9686",
   all(abs(d2$upper$bound - c(2.9626, 1.9686)) < 0.001))
# HSD(gamma = -4) is often quoted as "approximating" OF but is NOT the same.
d2h <- gsDesign(k = 2, test.type = 1, alpha = 0.025, beta = 0.1,
                sfu = sfHSD, sfupar = -4, timing = c(0.5, 1))
cat("HSD(-4) upper bounds:", d2h$upper$bound, " (not OF)\n")

cat("\n=== 2. gsSurv documented example ===\n")
xgs <- gsSurv(lambdaC = 0.2, hr = 0.5, eta = 0.1, T = 2, minfup = 1.5)
cat("N =", xgs$N, " events (n.I) =", xgs$n.I, "\n")
ok("gsSurv example N ~ 460, events ~ 97",
   abs(max(xgs$N) - 460) < 5 && abs(xgs$n.I[xgs$k] - 97) < 5)

cat("\n=== 3. gsSurv gamma scaling / T=NULL / piecewise enrollment ===\n")
a1 <- gsSurv(lambdaC = log(2) / 12, hr = 0.7, eta = 0, T = 24, minfup = 12,
             gamma = 10, R = 12)
cat("gamma=10,R=12: gamma derived =", a1$gamma, " N =", max(a1$N),
    " events =", a1$n.I[a1$k], "\n")
ok("gsSurv scales gamma up to reach power", a1$gamma > 10)
a4 <- gsSurv(lambdaC = log(2) / 12, hr = 0.7, eta = 0, T = NULL, minfup = 12,
             gamma = 10, R = 12)
cat("T=NULL: gamma =", a4$gamma, " R =", a4$R, " T =", a4$T, "\n")
ok("T=NULL keeps gamma fixed at 10", abs(a4$gamma - 10) < 1e-9)
a5 <- gsSurv(lambdaC = log(2) / 12, hr = 0.7, eta = 0, T = 24, minfup = 12,
             gamma = c(5, 10), R = c(2, 10))
cat("piecewise gamma=c(5,10), R=c(2,10): N =", max(a5$N),
    " events =", a5$n.I[a5$k], "\n")
ok("piecewise enrollment works", is.finite(max(a5$N)))

cat("\n=== 4. nNormal / nBinomial return numeric scalars ===\n")
nn <- nNormal(delta1 = 1, sd = 1, alpha = 0.025, beta = 0.1, ratio = 1, sided = 1)
cat("nNormal =", nn, " (hand calc total 42.04)\n")
ok("nNormal total N ~ 42", abs(as.numeric(nn) - 42) < 2)
nb <- nBinomial(p1 = 0.3, p2 = 0.45, alpha = 0.025, beta = 0.1,
                ratio = 1, sided = 1, scale = "Difference")
cat("nBinomial(Difference) =", nb, "\n")
ok("nBinomial total N ~ 434", abs(as.numeric(nb) - 434) < 5)

cat("\n=== 5. Source app.R and test build_design across endpoints ===\n")
source("app.R")  # defines helpers + ui/server; does not launch the app

# Default parameter list mirroring the UI defaults.
base_p <- list(
  endpoint = "Time-to-event", alpha = 0.025, power = 0.9, ratio = 1,
  time_units = "Months", testing = "one-sided",
  n_interim = 1L, equal_spacing = TRUE, info_frac = "0.5",
  timing_type = "Information-based", calendar_times = "12, 18",
  sfu_name = "LDOF", sfu_gamma = -4, sfu_rho = 1, sfu_nu = 0.5,
  sfu_points_a = "0.4",
  sfl_name = "None", sfl_gamma = -4, sfl_rho = 1, sfl_nu = 0.5,
  sfl_points_a = "0.4",
  adjust_var = "Sample size", hr = 0.7, hr0 = 1, eta = 0,
  control_spec = "median", control_median = 12,
  control_fail_rate = 0.2, control_fail_time = 12,
  control_surv_rate = 0.5, control_surv_time = 12,
  study_duration = 24, minfup = 12,
  enroll_rate = 10, enroll_duration = 12, rampup = 0,
  p1 = 0.3, p2 = 0.45, bin_scale = "Difference", delta0 = 0,
  effect = 1, sd_c = 1, sd_e = 1,
  n_fixed = 100, delta_std = 0.5
)

check_design <- function(label, p, target_power = 0.9) {
  b <- build_design(p)
  if (!is.null(b$error)) {
    cat(label, "ERROR:", b$error, "\n")
    ok(paste(label, "builds without error"), FALSE)
    return(NULL)
  }
  d <- b$design
  pwr <- design_power(d)
  cat(label, "power =", round(pwr, 4),
      " N =", round(if (inherits(d, "gsSurv")) max(d$N) else d$n.I[d$k], 1),
      " bounds =", paste(round(d$upper$bound, 3), collapse = ", "), "\n")
  ok(paste(label, "power within 0.01 of", target_power),
     abs(pwr - target_power) < 0.01)
  # Tabular and text output must run without error.
  tb <- tryCatch(as.data.frame(design_table(d, b$info)), error = function(e) e)
  ok(paste(label, "design_table runs"), !inherits(tb, "error"))
  tx <- tryCatch(design_text(d, b$info), error = function(e) e)
  ok(paste(label, "design_text runs"), !inherits(tx, "error"))
  # Generated R code must parse and reproduce the design.
  code <- design_code(p)
  env <- new.env()
  ev <- tryCatch({ eval(parse(text = code), envir = env); env$x },
                 error = function(e) e)
  if (inherits(ev, "error")) {
    cat(label, "generated code ERROR:", conditionMessage(ev), "\n")
    ok(paste(label, "generated code runs"), FALSE)
  } else {
    ok(paste(label, "generated code reproduces bounds"),
       all(abs(ev$upper$bound - d$upper$bound) < 1e-6))
  }
  b
}

b_tte <- check_design("TTE sample-size (default)", base_p)

p_bin <- base_p; p_bin$endpoint <- "Binomial"
b_bin <- check_design("Binomial difference", p_bin)
p_bin$bin_scale <- "RR"
invisible(check_design("Binomial risk ratio", p_bin))
p_bin$bin_scale <- "OR"
invisible(check_design("Binomial odds ratio", p_bin))

p_norm <- base_p; p_norm$endpoint <- "Normal"
invisible(check_design("Normal", p_norm))

p_fix <- base_p; p_fix$endpoint <- "Fixed design N"
invisible(check_design("Fixed design N", p_fix))

cat("\n=== 6. TTE adjust modes and calendar timing ===\n")
p_ev <- base_p; p_ev$adjust_var <- "Number of events"
b_ev <- check_design("TTE number of events", p_ev)
if (!is.null(b_ev)) {
  cat("  events =", round(b_ev$info$n_events, 1),
      " N =", round(b_ev$info$n_total, 1), "\n")
}
p_dur <- base_p; p_dur$adjust_var <- "Study duration"
b_dur <- check_design("TTE study duration", p_dur)
if (!is.null(b_dur)) {
  cat("  solved study duration =", round(b_dur$info$study_duration_solved, 2),
      " months\n")
}
p_cal <- base_p; p_cal$timing_type <- "Calendar-based"
b_cal <- check_design("TTE calendar timing", p_cal)
if (!is.null(b_cal)) {
  cat("  calendar times =", paste(round(b_cal$info$calendar_times, 1),
                                  collapse = ", "), "\n")
}
p_ramp <- base_p; p_ramp$rampup <- 2; p_ramp$enroll_duration <- 10
invisible(check_design("TTE ramp-up 2 months", p_ramp))

cat("\n=== 7. Spending functions through build_design ===\n")
p_hsd <- base_p; p_hsd$sfu_name <- "HSD"; p_hsd$sfu_gamma <- -4
invisible(check_design("HSD(-4) upper", p_hsd))
p_poc <- base_p; p_poc$sfu_name <- "LDPocock"
invisible(check_design("Pocock (Lan-DeMets) upper", p_poc))
p_pts <- base_p; p_pts$sfu_name <- "Points"; p_pts$sfu_points_a <- "0.4"
invisible(check_design("Custom points upper", p_pts))
p_beta <- base_p; p_beta$testing <- "two-sided asymmetric, non-binding"
p_beta$sfl_name <- "LDOF"
b_beta_nb <- check_design("Two-sided, beta-spending non-binding LDOF", p_beta)
ok("non-binding asymmetric maps to test.type 4",
   !is.null(b_beta_nb) && identical(b_beta_nb$design$test.type, 4L) &&
   grepl("Test type: 4 \\(two-sided asymmetric, beta-spending, non-binding futility\\)",
         design_text(b_beta_nb$design, b_beta_nb$info)) &&
   grepl("test\\.type = 4", design_code(p_beta)))

p_beta_b <- base_p; p_beta_b$testing <- "two-sided asymmetric, binding"
p_beta_b$sfl_name <- "LDOF"
b_beta_b <- check_design("Two-sided, beta-spending binding LDOF", p_beta_b)
ok("binding asymmetric maps to test.type 3",
   !is.null(b_beta_b) && identical(b_beta_b$design$test.type, 3L) &&
   grepl("Test type: 3 \\(two-sided asymmetric, beta-spending, binding futility\\)",
         design_text(b_beta_b$design, b_beta_b$info)) &&
   grepl("test\\.type = 3", design_code(p_beta_b)))

ok("testing_to_test_type maps all 6 options correctly",
   identical(testing_to_test_type("one-sided"), 1L) &&
   identical(testing_to_test_type("two-sided symmetric"), 2L) &&
   identical(testing_to_test_type("two-sided asymmetric, non-binding"), 4L) &&
   identical(testing_to_test_type("two-sided asymmetric, binding"), 3L) &&
   identical(testing_to_test_type("two-sided asymmetric, non-binding [H0 spending]"), 6L) &&
   identical(testing_to_test_type("two-sided asymmetric, binding [H0 spending]"), 5L))

p_h0_nb <- base_p; p_h0_nb$testing <- "two-sided asymmetric, non-binding [H0 spending]"
p_h0_nb$sfl_name <- "LDOF"
b_h0_nb <- check_design("Two-sided, H0-spending non-binding LDOF", p_h0_nb)
ok("non-binding [H0 spending] maps to test.type 6",
   !is.null(b_h0_nb) && identical(b_h0_nb$design$test.type, 6L) &&
   grepl("Test type: 6 \\(two-sided asymmetric, H0 lower-bound spending, non-binding futility\\)",
         design_text(b_h0_nb$design, b_h0_nb$info)) &&
   grepl("Cumulative H0 lower-bound spent:",
         design_text(b_h0_nb$design, b_h0_nb$info)) &&
   grepl("test\\.type = 6", design_code(p_h0_nb)))

p_h0_b <- base_p; p_h0_b$testing <- "two-sided asymmetric, binding [H0 spending]"
p_h0_b$sfl_name <- "LDOF"
b_h0_b <- check_design("Two-sided, H0-spending binding LDOF", p_h0_b)
ok("binding [H0 spending] maps to test.type 5",
   !is.null(b_h0_b) && identical(b_h0_b$design$test.type, 5L) &&
   grepl("Test type: 5 \\(two-sided asymmetric, H0 lower-bound spending, binding futility\\)",
         design_text(b_h0_b$design, b_h0_b$info)) &&
   grepl("Cumulative H0 lower-bound spent:",
         design_text(b_h0_b$design, b_h0_b$info)) &&
   grepl("test\\.type = 5", design_code(p_h0_b)))

p_h0_none <- p_h0_nb; p_h0_none$sfl_name <- "None"
b_h0_none <- build_design(p_h0_none)
ok("H0-spending asymmetric testing rejects sfl_name == None",
   is.null(b_h0_none$design) && !is.null(b_h0_none$error))

cat("\n=== 8. Bound update via update_design_bounds ===\n")
x <- gsDesign(k = 3, test.type = 1, alpha = 0.025, beta = 0.1,
              sfu = sfLDOF, timing = c(0.5, 0.75, 1), n.fix = 100)
cat("original upper:", x$upper$bound, "\n")
y <- update_design_bounds(x, c(0.5, 0.6, 1), spend_all_final = FALSE)
cat("updated upper (spending fn):", y$upper$bound, "\n")
ok("bound update keeps first bound, shifts later bounds",
   abs(y$upper$bound[1] - x$upper$bound[1]) < 1e-6 &&
   abs(y$upper$bound[2] - x$upper$bound[2]) > 0.01)
y2 <- update_design_bounds(x, c(0.5, 0.6, 0.9), spend_all_final = TRUE)
y3 <- update_design_bounds(x, c(0.5, 0.6, 0.9), spend_all_final = FALSE)
cat("spend-all final bound:", y2$upper$bound[3],
    " spending-fn final bound:", y3$upper$bound[3], "\n")
ok("spend-all strategy changes final bound",
   abs(y2$upper$bound[3] - y3$upper$bound[3]) > 0.01)
# Extra interim analysis (k_new = 4) with observed 0.5.
y4 <- update_design_bounds(x, c(0.5, 0.667, 0.833, 1), spend_all_final = FALSE)
ok("update to 4 analyses works", length(y4$upper$bound) == 4)
# Generated update code must parse and run.
uc <- update_code(x, c(0.5, 0.6, 1), FALSE)
env2 <- new.env()
ev2 <- tryCatch({ eval(parse(text = uc), envir = env2); env2$y },
                error = function(e) e)
ok("update code runs and reproduces bounds",
   !inherits(ev2, "error") &&
   all(abs(ev2$upper$bound - y$upper$bound) < 1e-6))
# gsBoundSummary on the updated design.
ut <- tryCatch(as.data.frame(gsBoundSummary(y, ratio = 1)), error = function(e) e)
ok("gsBoundSummary on updated design runs", !inherits(ut, "error"))

cat("\n=== 9. Sample size re-estimation (SSR) via ssr_reestimate & ssr_code ===\n")
n_fix_ssr <- nEvents(hr = 0.7, alpha = 0.025, beta = 0.1)
d_ssr <- gsDesign(k = 2, test.type = 1, alpha = 0.025, beta = 0.1,
                  sfu = sfLDOF, timing = 0.5, n.fix = n_fix_ssr,
                  delta1 = log(0.7))
cat("SSR base 2-stage design: n.fix =", round(n_fix_ssr, 2),
    "planned stage-1 =", round(d_ssr$n.I[1], 2),
    "planned total =", round(d_ssr$n.I[2], 2), "\n")

res_low <- ssr_reestimate(d_ssr, z1 = 0.5, cpadj = c(0.5, 0.9),
                          maxinc = 2, beta = 0.1, z2 = z2NC)
ok("outside promising zone (low z1=0.5) stays at planned total",
   abs(res_low$total_info - res_low$planned_total_info) < 1e-6 &&
   abs(res_low$stage2_info - res_low$planned_stage2_info) < 1e-6)

res_high <- ssr_reestimate(d_ssr, z1 = 2.5, cpadj = c(0.5, 0.9),
                           maxinc = 2, beta = 0.1, z2 = z2NC)
ok("outside promising zone (high z1=2.5) stays at planned total",
   abs(res_high$total_info - res_high$planned_total_info) < 1e-6)

res_pz <- ssr_reestimate(d_ssr, z1 = 1.5, cpadj = c(0.5, 0.9),
                         maxinc = 2, beta = 0.1, z2 = z2NC)
cat("Promising zone (z1=1.5): CP =", round(res_pz$cp, 4),
    "planned stage-2 =", round(res_pz$planned_stage2_info, 2),
    "re-est stage-2 =", round(res_pz$stage2_info, 2),
    "planned total =", round(res_pz$planned_total_info, 2),
    "re-est total =", round(res_pz$total_info, 2), "\n")
ok("inside promising zone (z1=1.5) increases stage-2 and total events",
   res_pz$stage2_info > res_pz$planned_stage2_info &&
   res_pz$total_info > res_pz$planned_total_info &&
   res_pz$total_info <= 2 * res_pz$planned_total_info + 1e-6)

res_cap <- ssr_reestimate(d_ssr, z1 = 1.45, cpadj = c(0.5, 0.9),
                          maxinc = 2, beta = 0.1, z2 = z2NC)
ok("promising zone respects maxinc = 2 cap",
   abs(res_cap$total_info - 2 * res_cap$planned_total_info) < 1e-6)

res_cap15 <- ssr_reestimate(d_ssr, z1 = 1.5, cpadj = c(0.5, 0.9),
                            maxinc = 1.5, beta = 0.1, z2 = z2NC)
ok("promising zone respects maxinc = 1.5 cap",
   abs(res_cap15$total_info - 1.5 * res_cap15$planned_total_info) < 1e-6)

ok("Power.ssrCP returns Type I error <= 0.026 and power >= 0.9",
   !is.null(res_pz$power) &&
   res_pz$power$Power[1] <= 0.026 && res_pz$power$Power[2] >= 0.9)

res_z2z <- ssr_reestimate(d_ssr, z1 = 1.5, cpadj = c(0.5, 0.9),
                          maxinc = 2, beta = 0.1, z2 = z2Z)
res_z2f <- ssr_reestimate(d_ssr, z1 = 1.5, cpadj = c(0.5, 0.9),
                          maxinc = 2, beta = 0.1, z2 = z2Fisher)
ok("z2Z and z2Fisher combination tests run",
   is.finite(res_z2z$total_info) && is.finite(res_z2f$total_info))

# Observed HR input & survival translation using build_design() TTE paths.
res_tte_hr <- ssr_reestimate(b_tte$design, hr_obs = 0.80,
                             cpadj = c(0.5, 0.9), maxinc = 2, beta = 0.1,
                             z2 = z2NC, design_info = b_tte$info,
                             design_params = base_p)
cat("TTE (gsSurv) at obs HR=0.80 (z1=", round(res_tte_hr$z1, 3),
    "): events", round(res_tte_hr$planned_total_info, 1), "->",
    round(res_tte_hr$total_info, 1),
    "| N(fixed T)=", round(res_tte_hr$survival$n_fixed_dur, 1),
    "| T(fixed rate)=", round(res_tte_hr$survival$T_extended, 1), "\n")
ok("TTE survival translation computes patients and study duration",
   !is.null(res_tte_hr$survival) &&
   res_tte_hr$total_info > res_tte_hr$planned_total_info &&
   res_tte_hr$survival$n_fixed_dur > res_tte_hr$survival$n_planned &&
   res_tte_hr$survival$T_extended > res_tte_hr$survival$T_planned)

res_ev_ssr <- ssr_reestimate(b_ev$design, z1 = 1.5,
                             cpadj = c(0.5, 0.9), maxinc = 2, beta = 0.1,
                             z2 = z2NC, design_info = b_ev$info,
                             design_params = p_ev)
ok("TTE events-mode (nSurvival) survival translation runs",
   !is.null(res_ev_ssr$survival) &&
   res_ev_ssr$survival$n_fixed_dur > res_ev_ssr$survival$n_planned &&
   res_ev_ssr$survival$T_extended > res_ev_ssr$survival$T_planned)

res_cal_ssr <- ssr_reestimate(b_cal$design, z1 = 1.75,
                              cpadj = c(0.5, 0.9), maxinc = 2, beta = 0.1,
                              z2 = z2NC, design_info = b_cal$info,
                              design_params = p_cal)
ok("TTE calendar-mode (gsSurvCalendar) survival translation runs",
   !is.null(res_cal_ssr$survival) &&
   res_cal_ssr$survival$n_fixed_dur > res_cal_ssr$survival$n_planned)

err_3stage <- tryCatch(ssr_reestimate(x, z1 = 1.5), error = function(e) e)
ok("k != 2 design is rejected with k = 2 message",
   inherits(err_3stage, "error") && grepl("k = 2", conditionMessage(err_3stage)))

# Generated ssr_code() must parse and reproduce the ssrCP result.
sc <- ssr_code(d_ssr, z1 = 1.5, cpadj = c(0.5, 0.9), maxinc = 2,
               beta = 0.1, z2 = z2NC)
env3 <- new.env()
ev3 <- tryCatch({ eval(parse(text = sc), envir = env3); env3$ssr },
                error = function(e) e)
ok("ssr_code runs and reproduces ssrCP n2 and CP",
   !inherits(ev3, "error") &&
   abs(ev3$dat$n2 - res_pz$total_info) < 1e-6 &&
   abs(ev3$dat$CP - res_pz$cp) < 1e-6)

sc_hr <- ssr_code(b_tte$design, hr_obs = 0.80, cpadj = c(0.5, 0.9),
                  maxinc = 2, beta = 0.1, z2 = "z2NC")
env4 <- new.env()
ev4 <- tryCatch({ eval(parse(text = sc_hr), envir = env4); env4$ssr },
                error = function(e) e)
ok("ssr_code with observed HR runs and reproduces ssrCP n2",
   !inherits(ev4, "error") &&
   abs(ev4$dat$n2 - res_tte_hr$total_info) < 1e-4)

cat("\n=== 10. Enrollment model, Lachin-Foulkes, reference scenario, bounds plots ===\n")
enr_step <- enrollment_gamma_R(rate = 10, rampup = 6, duration = 12)
ok("enrollment_gamma_R step model sums to total duration 12",
   identical(enr_step$gamma, c(5, 10)) &&
   identical(enr_step$R, c(6, 6)) &&
   abs(sum(enr_step$R) - 12) < 1e-12)

enr_lin <- enrollment_gamma_R(rate = 10, rampup = 6, duration = 12, model = "linear")
ok("enrollment_gamma_R linear model uses 3 ramp steps + steady state summing to 12",
   identical(enr_lin$gamma, c(2.5, 5, 7.5, 10)) &&
   identical(enr_lin$R, c(2, 2, 2, 6)) &&
   abs(sum(enr_lin$R) - 12) < 1e-12)

enr_clamp <- enrollment_gamma_R(rate = 10, rampup = 12, duration = 12)
enr_clamp2 <- enrollment_gamma_R(rate = 10, rampup = 15, duration = 12)
ok("enrollment_gamma_R handles rampup >= duration safely",
   identical(enr_clamp$R, 12) && identical(enr_clamp2$R, 12))

p_bad_ramp <- base_p; p_bad_ramp$rampup <- 12; p_bad_ramp$enroll_duration <- 12
b_bad_ramp <- build_design(p_bad_ramp)
ok("build_design rejects rampup >= enroll_duration with clear message",
   is.null(b_bad_ramp$design) && !is.null(b_bad_ramp$error) &&
   grepl("ramp-up", b_bad_ramp$error, ignore.case = TRUE))

# Reference scenario (gsDesign official app comparison)
p_ref <- base_p
p_ref$hr <- 0.6; p_ref$hr0 <- 1; p_ref$alpha <- 0.025; p_ref$power <- 0.9
p_ref$n_interim <- 2L; p_ref$equal_spacing <- TRUE
p_ref$testing <- "two-sided asymmetric, non-binding"
p_ref$sfu_name <- "LDOF"; p_ref$sfl_name <- "LDOF"
p_ref$control_spec <- "median"; p_ref$control_median <- 6; p_ref$eta <- 0.01
p_ref$enroll_duration <- 12; p_ref$rampup <- 6; p_ref$minfup <- 6
p_ref$study_duration <- 18
p_ref$adjust_var <- "Vary enrollment rate (Lachin-Foulkes)"

b_ref <- check_design("Reference scenario (Lachin-Foulkes)", p_ref)
if (!is.null(b_ref)) {
  d_ref <- b_ref$design
  cat("Reference scenario: test.type =", d_ref$test.type,
      "N =", round(max(d_ref$N), 2),
      "events =", round(d_ref$n.I[d_ref$k], 2), "\n")
  cat("  upper Z =", round(d_ref$upper$bound, 4), "\n")
  cat("  lower Z =", round(d_ref$lower$bound, 4), "\n")
  cat("  gamma   =", round(as.numeric(d_ref$gamma), 2),
      "R =", d_ref$R, "\n")
  ok("reference scenario test.type is 4", identical(d_ref$test.type, 4L))
  ok("reference scenario efficacy Z matches 3.7103, 2.5114, 1.9930 (+/-0.001)",
     all(abs(d_ref$upper$bound - c(3.7103, 2.5114, 1.9930)) < 0.001))
  ok("reference scenario futility Z matches -0.69, 1.01, 1.993 (+/-0.01)",
     all(abs(d_ref$lower$bound - c(-0.69, 1.01, 1.993)) < 0.01))
  ok("reference scenario N ~ 296 and events ~ 171 (+/-5%)",
     abs(max(d_ref$N) - 296) / 296 <= 0.05 &&
     abs(d_ref$n.I[d_ref$k] - 171) / 171 <= 0.05)

  # Bounds plots event counts must match Tabular tab exactly and never say "N=".
  tb_ref <- as.data.frame(design_table(d_ref, b_ref$info))
  ev_rows <- tb_ref$Analysis[grepl("^Events:", tb_ref$Analysis)]
  ev_tab <- as.numeric(sub("^Events:\\s*", "", ev_rows))
  ev_plot <- bounds_plot_counts(d_ref, b_ref$info)
  lbl_ref <- bounds_x_labels(d_ref, b_ref$info)
  ok("reference scenario bounds plot counts match Tabular tab (57, 114, 171)",
     identical(ev_plot, c(57, 114, 171)) && identical(ev_plot, ev_tab) &&
     all(grepl("events$", lbl_ref)) && !any(grepl("N=", lbl_ref)))

  pz_ref <- build_design_plot(d_ref, b_ref$info, "bounds_z")
  pp_ref <- build_design_plot(d_ref, b_ref$info, "bounds_p")
  gb_z <- ggplot2::ggplot_build(pz_ref)
  gb_p <- ggplot2::ggplot_build(pp_ref)
  ok("reference scenario bounds_z and bounds_p plots carry event labels",
     identical(gb_z$layout$panel_params[[1]]$x$get_labels(), lbl_ref) &&
     identical(gb_p$layout$panel_params[[1]]$x$get_labels(), lbl_ref))
}

# Reference scenario for [H0 spending] options (test.type 6 and 5) vs direct gsSurv
p_ref_h0_nb <- p_ref
p_ref_h0_nb$testing <- "two-sided asymmetric, non-binding [H0 spending]"
b_ref_h0_nb <- check_design("Reference scenario H0 non-binding (test.type 6)", p_ref_h0_nb)
if (!is.null(b_ref_h0_nb)) {
  d_ref6 <- b_ref_h0_nb$design
  direct6 <- gsSurv(k = 3, test.type = 6, alpha = 0.025, beta = 0.1,
                    timing = (1:3) / 3, sfu = sfLDOF, sfl = sfLDOF,
                    lambdaC = log(2) / 6, hr = 0.6, hr0 = 1, eta = 0.01,
                    gamma = c(2.5, 5, 7.5, 10), R = c(2, 2, 2, 6),
                    T = 18, minfup = 6, ratio = 1, method = "LachinFoulkes")
  cat("Reference H0 non-binding (test.type = 6): upper Z =",
      round(d_ref6$upper$bound, 4), "| lower Z =", round(d_ref6$lower$bound, 4), "\n")
  ok("reference scenario H0 non-binding test.type is 6", identical(d_ref6$test.type, 6L))
  ok("reference scenario H0 non-binding efficacy Z matches 3.7103, 2.5114, 1.9930 (+/-0.001)",
     all(abs(d_ref6$upper$bound - c(3.7103, 2.5114, 1.9930)) < 0.001))
  ok("reference scenario H0 non-binding futility Z matches 1.9688, 1.7046, 1.9930 (+/-0.01)",
     all(abs(d_ref6$lower$bound - c(1.9688, 1.7046, 1.9930)) < 0.01))
  ok("reference scenario H0 non-binding matches direct gsSurv call",
     all(abs(d_ref6$upper$bound - direct6$upper$bound) < 1e-9) &&
     all(abs(d_ref6$lower$bound - direct6$lower$bound) < 1e-9) &&
     abs(max(d_ref6$N) - max(direct6$N)) < 1e-9)
}

p_ref_h0_b <- p_ref
p_ref_h0_b$testing <- "two-sided asymmetric, binding [H0 spending]"
b_ref_h0_b <- check_design("Reference scenario H0 binding (test.type 5)", p_ref_h0_b)
if (!is.null(b_ref_h0_b)) {
  d_ref5 <- b_ref_h0_b$design
  direct5 <- gsSurv(k = 3, test.type = 5, alpha = 0.025, beta = 0.1,
                    timing = (1:3) / 3, sfu = sfLDOF, sfl = sfLDOF,
                    lambdaC = log(2) / 6, hr = 0.6, hr0 = 1, eta = 0.01,
                    gamma = c(2.5, 5, 7.5, 10), R = c(2, 2, 2, 6),
                    T = 18, minfup = 6, ratio = 1, method = "LachinFoulkes")
  cat("Reference H0 binding (test.type = 5): upper Z =",
      round(d_ref5$upper$bound, 4), "| lower Z =", round(d_ref5$lower$bound, 4), "\n")
  ok("reference scenario H0 binding test.type is 5", identical(d_ref5$test.type, 5L))
  ok("reference scenario H0 binding efficacy Z matches 3.7103, 2.3157, 0.8742 (+/-0.01)",
     all(abs(d_ref5$upper$bound - c(3.7103, 2.3157, 0.8742)) < 0.01))
  ok("reference scenario H0 binding futility Z matches 1.7138, 1.0866, 0.8742 (+/-0.02)",
     all(abs(d_ref5$lower$bound - c(1.7138, 1.0866, 0.8742)) < 0.02))
  ok("reference scenario H0 binding matches direct gsSurv call",
     all(abs(d_ref5$upper$bound - direct5$upper$bound) < 1e-9) &&
     all(abs(d_ref5$lower$bound - direct5$lower$bound) < 1e-9) &&
     abs(max(d_ref5$N) - max(direct5$N)) < 1e-9)
}

# App defaults: bounds plot event counts match Tabular tab (166, 332).
tb_def <- as.data.frame(design_table(b_tte$design, b_tte$info))
ev_def_tab <- as.numeric(sub("^Events:\\s*", "",
                             tb_def$Analysis[grepl("^Events:", tb_def$Analysis)]))
ev_def_plot <- bounds_plot_counts(b_tte$design, b_tte$info)
lbl_def <- bounds_x_labels(b_tte$design, b_tte$info)
ok("default TTE bounds plot counts match Tabular tab",
   identical(ev_def_plot, ev_def_tab) &&
   all(grepl("events$", lbl_def)) && !any(grepl("N=", lbl_def)))

# Non-TTE (Binomial): bounds plot N matches Tabular tab.
tb_bin <- as.data.frame(design_table(b_bin$design, b_bin$info))
n_bin_tab <- as.numeric(sub("^N:\\s*", "",
                            tb_bin$Analysis[grepl("^N:", tb_bin$Analysis)]))
n_bin_plot <- bounds_plot_counts(b_bin$design, b_bin$info)
lbl_bin <- bounds_x_labels(b_bin$design, b_bin$info)
ok("Binomial bounds plot N matches Tabular tab",
   identical(n_bin_plot, n_bin_tab) && all(grepl("N = ", lbl_bin)))

cat("\nDone.\n")
