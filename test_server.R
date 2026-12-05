# Server-level tests for the Group Sequential Design Explorer (v1).
# Run: Rscript test_server.R
# Uses shiny::testServer() to exercise the server reactives and outputs
# without a browser: default design, endpoint switching, bound update,
# and the save/restore parameter round-trip.
suppressPackageStartupMessages(library(shiny))

ok <- function(name, cond) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", name))

source("app.R")  # defines ui/server; does not launch the app

# Full default input set, mirroring the UI defaults.
defaults <- list(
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
  n_fixed = 100, delta_std = 0.5,
  use_current_design = TRUE,
  ub_n_analyses = 3L, ub_done = 1L, ub_info_frac = "0.5",
  ub_final_frac = 1, ub_final_strategy = "spending",
  plot_type = "bounds_z",
  ssr_input_mode = "z1", ssr_z1 = 1.5, ssr_hr_obs = 0.80,
  ssr_cpadj_low = 0.5, ssr_cpadj_high = 0.9,
  ssr_maxinc = 2, ssr_target_cp = 0.9, ssr_z2 = "z2NC"
)

testServer(server, {
  do.call(session$setInputs, defaults)

  # No mirrored hazard-ratio / dropout inputs: hr/hr0/eta are the
  # single source of truth (Hazard Ratios tab and eta2 mirror removed).
  ok("no mirrored hr2 input", is.null(input$hr2))
  ok("no mirrored hr02 input", is.null(input$hr02))
  ok("no mirrored eta2 input", is.null(input$eta2))
  ok("single hr/hr0/eta inputs hold defaults",
     isTRUE(input$hr == 0.7) && isTRUE(input$hr0 == 1) && isTRUE(input$eta == 0))

  cat("=== 1. Default design (TTE, LDOF) ===\n")
  d <- design_obj()
  ok("default design builds", !is.null(d))
  ok("default design power ~ 0.9",
     !is.null(d) && abs(design_power(d) - 0.9) < 0.01)
  txt <- output$design_text
  ok("text output mentions sample size",
     is.character(txt) && grepl("Group-sequential sample size", txt))
  ss <- output$spending_summary
  ok("spending summary shows total alpha",
     is.character(ss) && grepl("Total alpha: 0.025", ss))
  code <- output$design_code
  ok("report code contains gsSurv",
     is.character(code) && grepl("gsSurv", code))
  tb <- tryCatch(output$design_table, error = function(e) e)
  ok("tabular output renders", !inherits(tb, "error") && !is.null(tb))
  pl <- tryCatch(output$design_plot, error = function(e) e)
  ok("bounds plot renders", !inherits(pl, "error") && !is.null(pl))

  cat("\n=== 2. Endpoint switching ===\n")
  session$setInputs(endpoint = "Binomial")
  d_bin <- design_obj()
  ok("binomial design builds",
     !is.null(d_bin) && abs(design_power(d_bin) - 0.9) < 0.01)
  session$setInputs(endpoint = "Normal")
  d_norm <- design_obj()
  ok("normal design builds",
     !is.null(d_norm) && abs(design_power(d_norm) - 0.9) < 0.01)
  session$setInputs(endpoint = "Fixed design N")
  d_fix <- design_obj()
  ok("fixed-design N builds",
     !is.null(d_fix) && abs(design_power(d_fix) - 0.9) < 0.01)

  cat("\n=== 3. Spending function switching ===\n")
  session$setInputs(endpoint = "Time-to-event", sfu_name = "LDPocock")
  d_poc <- design_obj()
  ok("Pocock design builds",
     !is.null(d_poc) && abs(design_power(d_poc) - 0.9) < 0.01)
  session$setInputs(sfu_name = "Points", sfu_points_a = "0.4")
  d_pts <- design_obj()
  ok("custom-points design builds",
     !is.null(d_pts) && abs(design_power(d_pts) - 0.9) < 0.01)

  cat("\n=== 4. Bound update ===\n")
  session$setInputs(sfu_name = "LDOF")
  # Final analysis at 90% of planned information: the spend-all strategy
  # must then differ from the spending-function strategy.
  session$setInputs(ub_n_analyses = 3L, ub_done = 1L,
                    ub_info_frac = "0.5", ub_final_frac = 0.9,
                    ub_final_strategy = "spending")
  u <- updated_bounds()
  ok("bound update returns 3 bounds",
     !is.null(u) && length(u$upper$bound) == 3)
  session$setInputs(ub_final_strategy = "spend-all")
  u2 <- updated_bounds()
  ok("spend-all changes final bound (final at 0.9)",
     !is.null(u) && !is.null(u2) &&
     abs(u2$upper$bound[3] - u$upper$bound[3]) > 0.01)
  # At full information (final fraction 1) both strategies coincide.
  session$setInputs(ub_final_frac = 1, ub_final_strategy = "spending")
  u_full <- updated_bounds()
  session$setInputs(ub_final_strategy = "spend-all")
  u_full2 <- updated_bounds()
  ok("strategies coincide at full information",
     !is.null(u_full) && !is.null(u_full2) &&
     abs(u_full2$upper$bound[3] - u_full$upper$bound[3]) < 1e-9)
  ubt <- tryCatch(ub_table_df(), error = function(e) e)
  ok("updated bounds table renders",
     !inherits(ubt, "error") && !is.null(ubt) && nrow(ubt) > 0)
  ubc <- output$ub_code
  ok("update report code contains n.I",
     is.character(ubc) && grepl("n\\.I", ubc))

  cat("\n=== 5. Save / restore parameter round-trip ===\n")
  p <- collect_params(input)
  ok("collect_params covers all registered inputs",
     all(names(INPUT_TYPES) %in% names(p)) &&
     all(!vapply(p[names(INPUT_TYPES)], is.null, logical(1))))
  # Restoring the collected parameters must reproduce the same design.
  session$setInputs(endpoint = "Normal")
  for (id in names(p)) {
    val <- p[[id]]
    if (is.null(val)) next
    args <- list(val)
    names(args) <- id
    do.call(session$setInputs, args)
  }
  d_restored <- design_obj()
  ok("restored parameters reproduce the TTE design",
     !is.null(d_restored) && inherits(d_restored, "gsSurv") &&
     abs(design_power(d_restored) - 0.9) < 0.01)

  cat("\n=== 6. Sample size re-estimation (SSR) ===\n")
  r_ssr <- ssr_result()
  ok("SSR result computes for default 2-stage TTE design",
     !is.null(r_ssr) && is.finite(r_ssr$total_info))
  ok("SSR increases total and stage-2 events in promising zone (z1=1.5)",
     !is.null(r_ssr) &&
     r_ssr$total_info > r_ssr$planned_total_info &&
     r_ssr$stage2_info > r_ssr$planned_stage2_info &&
     r_ssr$total_info <= 2 * r_ssr$planned_total_info + 1e-6)
  ok("SSR survival translation increases patients and duration",
     !is.null(r_ssr$survival) &&
     r_ssr$survival$n_fixed_dur > r_ssr$survival$n_planned &&
     r_ssr$survival$T_extended > r_ssr$survival$T_planned)
  ssr_txt <- output$ssr_summary
  ok("SSR summary explains promising zone and combination test",
     is.character(ssr_txt) && grepl("promising-zone", ssr_txt) &&
     grepl("Type I error", ssr_txt))
  ssr_tb <- tryCatch(ssr_table_df(), error = function(e) e)
  ok("SSR summary table renders",
     !inherits(ssr_tb, "error") && is.data.frame(ssr_tb) && nrow(ssr_tb) >= 8)
  ssr_pw <- tryCatch(ssr_power_df(), error = function(e) e)
  ok("SSR Power.ssrCP table renders",
     !inherits(ssr_pw, "error") && is.data.frame(ssr_pw) && nrow(ssr_pw) == 2)
  ssr_pl <- tryCatch(output$ssr_plot, error = function(e) e)
  ok("SSR plot renders", !inherits(ssr_pl, "error") && !is.null(ssr_pl))
  ssr_cd <- output$ssr_code
  ok("SSR report code contains ssrCP",
     is.character(ssr_cd) && grepl("ssrCP", ssr_cd))
  rmd_txt <- full_report_rmd()
  ok("Full R Markdown report includes SSR code",
     is.character(rmd_txt) && grepl("ssrCP", rmd_txt) &&
     grepl("gsSurv", rmd_txt))

  session$setInputs(ssr_input_mode = "hr", ssr_hr_obs = 0.80)
  r_hr <- ssr_result()
  ok("SSR accepts observed HR input for TTE design",
     !is.null(r_hr) && r_hr$total_info > r_hr$planned_total_info)

  session$setInputs(ssr_input_mode = "z1", ssr_z1 = 1.5, ssr_z2 = "z2Z")
  ok("SSR z2Z combination test computes", !is.null(ssr_result()))
  session$setInputs(ssr_z2 = "z2Fisher")
  ok("SSR z2Fisher combination test computes", !is.null(ssr_result()))

  session$setInputs(n_interim = 2L)
  ok("SSR returns NULL and shows k = 2 message when k = 3",
     is.null(ssr_result()) && grepl("k = 2", output$ssr_summary))

  cat("\n=== 7. Reference scenario, Lachin-Foulkes, and bounds plots ===\n")
  session$setInputs(
    endpoint = "Time-to-event",
    hr = 0.6, hr0 = 1, alpha = 0.025, power = 0.9,
    n_interim = 2L, equal_spacing = TRUE,
    timing_type = "Information-based",
    testing = "two-sided asymmetric, non-binding",
    sfu_name = "LDOF", sfl_name = "LDOF",
    control_spec = "median", control_median = 6, eta = 0.01,
    enroll_duration = 12, rampup = 6, minfup = 6, study_duration = 18,
    adjust_var = "Vary enrollment rate (Lachin-Foulkes)",
    plot_type = "bounds_z"
  )
  d_ref <- design_obj()
  ok("reference scenario builds in server with test.type 4",
     !is.null(d_ref) && identical(d_ref$test.type, 4L))
  ok("reference scenario bounds and N/events within tolerance in server",
     !is.null(d_ref) &&
     all(abs(d_ref$upper$bound - c(3.7103, 2.5114, 1.9930)) < 0.001) &&
     all(abs(d_ref$lower$bound - c(-0.69, 1.01, 1.993)) < 0.01) &&
     abs(max(d_ref$N) - 296) / 296 <= 0.05 &&
     abs(d_ref$n.I[d_ref$k] - 171) / 171 <= 0.05)
  pl_z <- tryCatch(output$design_plot, error = function(e) e)
  ok("reference scenario bounds_z plot renders",
     !inherits(pl_z, "error") && !is.null(pl_z))
  session$setInputs(plot_type = "bounds_p")
  pl_p <- tryCatch(output$design_plot, error = function(e) e)
  ok("reference scenario bounds_p plot renders",
     !inherits(pl_p, "error") && !is.null(pl_p))

  session$setInputs(testing = "two-sided asymmetric, non-binding [H0 spending]")
  d_ref6 <- design_obj()
  ok("reference scenario H0 non-binding builds in server with test.type 6",
     !is.null(d_ref6) && identical(d_ref6$test.type, 6L))
  ok("reference scenario H0 non-binding bounds match in server",
     !is.null(d_ref6) &&
     all(abs(d_ref6$upper$bound - c(3.7103, 2.5114, 1.9930)) < 0.001) &&
     all(abs(d_ref6$lower$bound - c(1.9688, 1.7046, 1.9930)) < 0.01))
  ok("H0 non-binding report code and summary reflect test.type 6",
     grepl("test\\.type = 6", output$design_code) &&
     grepl("Test type: 6", output$design_text) &&
     grepl("H0 lower-bound spent", output$spending_summary))

  session$setInputs(testing = "two-sided asymmetric, binding [H0 spending]")
  d_ref5 <- design_obj()
  ok("reference scenario H0 binding builds in server with test.type 5",
     !is.null(d_ref5) && identical(d_ref5$test.type, 5L))
  ok("reference scenario H0 binding bounds match in server",
     !is.null(d_ref5) &&
     all(abs(d_ref5$upper$bound - c(3.7103, 2.3157, 0.8742)) < 0.01) &&
     all(abs(d_ref5$lower$bound - c(1.7138, 1.0866, 0.8742)) < 0.02))
  ok("H0 binding report code and summary reflect test.type 5",
     grepl("test\\.type = 5", output$design_code) &&
     grepl("Test type: 5", output$design_text) &&
     grepl("H0 lower-bound spent", output$spending_summary))

  session$setInputs(rampup = 12)
  ok("rampup >= enroll_duration returns NULL without crashing",
     is.null(design_obj()))
})

cat("\nDone.\n")
