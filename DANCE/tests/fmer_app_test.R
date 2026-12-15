# ==============================================================================
# tests/fmer_app_test.R -- functional mixed-effects regression through the app
#
# A study with known structure: two groups whose trajectories differ by a
# time-varying amount, a continuous covariate with no effect, participant
# random intercepts, and two ordinal items (one tracking the rhythm's
# amplitude, one unrelated). The FMER mode is fitted from the curves chosen at
# Data Import; every section renders; the group difference is recovered and
# covered by its simultaneous band; the item with an effect is found and the
# other is not; the hybrid mode recovers a localized departure; the exported
# script refits the same model and reproduces the app's numbers.
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
`%||%` <- function(a, b) if (is.null(a)) b else a
suppressPackageStartupMessages({ library(shiny); library(shinydashboard); library(DT); library(plotly)
  for (p in c("fda", "shinyWidgets")) if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE) })
app_dir <- if (dir.exists("server")) "." else "DANCE"
dance_source <- function(file, envir) { eval(parse(file, encoding = "UTF-8"), envir = envir); invisible(NULL) }
server_files <- sort(list.files(file.path(app_dir, "server"), full.names = TRUE, pattern = "[.]R$"))
failures <- 0L
chk <- function(cond, good, bad) if (isTRUE(cond)) cat("ok  :", good, "\n") else { cat("FAIL:", bad, "\n"); failures <<- failures + 1L }
render <- function(label, expr) {
  v <- tryCatch(force(expr), shiny.silent.error = function(e) structure(conditionMessage(e), class = "render_msg"),
                error = function(e) structure(conditionMessage(e), class = "render_err"))
  if (inherits(v, "render_err")) { cat("FAIL:", label, "->", as.character(v), "\n"); failures <<- failures + 1L; return(invisible(NULL)) }
  invisible(v)
}

set.seed(11)
n <- 60; clock <- c(8:23, 0:7)                     # 24 hourly ratings from 08:00 to 07:00 next day
el <- seq_along(clock) - 1
grp <- rep(c("ctrl", "case"), each = n / 2); age <- round(rnorm(n, 40, 10))
item_amp <- sample(1:5, n, TRUE); item_null <- sample(1:5, n, TRUE)
truth_diff <- function(t) 4 * exp(-0.5 * ((t - 16) / 3)^2)        # cases higher around 00:00
Y <- t(sapply(seq_len(n), function(i) round(40 + (8 + 1.5 * item_amp[i]) * cos(2 * pi * (el - 16) / 24) +
              (grp[i] == "case") * truth_diff(el) + rnorm(1, 0, 4) + rnorm(24, 0, 1.5), 2)))
d0 <- data.frame(ID = sprintf("P%02d", 1:n), group = grp, age = age, item_amp = item_amp, item_null = item_null, Y)
names(d0)[-(1:5)] <- sprintf("%02d:00", clock)
d0$age[c(5, 40)] <- NA                               # two participants without an age: left out, with a note
csv <- tempfile(fileext = ".csv"); write.csv(d0, csv, row.names = FALSE)

server <- function(input, output, session) for (f in server_files) dance_source(f, envir = environment())
testServer(server, {
  session$setInputs(datafile = list(name = "stars.csv", datapath = csv), header = TRUE, sep = ",", data_format = "wide", load_data = 1)
  session$setInputs(sel_data_vars = names(d0)[-(1:5)], sel_cov_vars = c("group", "age", "item_amp", "item_null"),
                    subject_id_var = "ID", apply_selection = 1)
  session$setInputs(fosr_mode = "fmer", fmer_source = "curves", fmer_time_type = "clock", fmer_outcome_label = "sleepiness",
                    fmer_units = "points", fmer_predictors = c("group", "age"), fmer_random = "fs", fmer_nsim = 2000)
  render("predictor settings", output$fmer_pred_settings_ui)
  session$setInputs(fmer_pt_1 = "categorical", fmer_pr_1 = "ctrl", fmer_pc_1 = "treatment", fmer_pt_2 = "continuous",
                    fmer_pe_2 = "tv_linear", fmer_ps_2 = "z", fmer_run = 1)
  f <- values$fmer_fit
  chk(isTRUE(f$ok), sprintf("the model is fitted (%s, %.1f s)", f$engine, f$seconds %||% NA), paste("not fitted:", f$message))
  if (!isTRUE(f$ok)) quit(status = 1)
  chk(setequal(f$excluded, c("P05", "P40")) && any(grepl("2 participant\\(s\\) left out .*age: 2.*58 analysed", f$warnings)),
      "participants with a missing age are left out and reported", "missing predictor values are not handled as stated")
  chk(any(grepl("2 participant\\(s\\) with a missing predictor value were excluded", unlist(dance_fmer_methods_text(f, f$outputs, "sleepiness", "points")))),
      "the report states the exclusion", "the report does not state the exclusion")
  cf <- f$outputs$coef$x_group_case
  truth <- truth_diff(f$grid - min(f$grid))
  chk(max(abs(cf$band$est - truth)) < 2 && mean(cf$band$slo <= truth & cf$band$shi >= truth) == 1,
      sprintf("the group difference is recovered (max error %.2f) and inside its simultaneous band", max(abs(cf$band$est - truth))),
      "the group difference is not recovered")
  tst <- f$outputs$tests
  chk(tst$p[tst$predictor == "group" & tst$component == "complete effect"] < .01 &&
        tst$p[tst$predictor == "age" & tst$component == "complete effect"] > .05,
      "the group effect is detected and the null covariate is not", "the global tests are wrong")
  iv <- cf$intervals
  chk(nrow(iv) == 1 && iv$start < 16 + 8 && iv$end > 16 + 8, sprintf("one supported interval around midnight (%s to %s)",
      dance_fmer_time_label(iv$start, f$time), dance_fmer_time_label(iv$end, f$time)), "the supported interval is wrong")
  dec <- f$outputs$decomposition
  chk(!is.null(dec$icc) && all(dec$icc > .5 & dec$icc < 1), sprintf("the functional ICC is defined (%.2f to %.2f)", min(dec$icc), max(dec$icc)), "no ICC")
  # contrasts and windows
  session$setInputs(fmer_ca_1 = "case", fmer_cb_1 = "ctrl", fmer_ca_2 = 40, fmer_cb_2 = 40, fmer_contrast_label = "case minus control",
                    fmer_add_contrast = 1, fmer_windows = "night: 22:00 - 04:00\nday: 08:00 - 18:00", fmer_sd_type = "conditional")
  cr <- render("contrast", fmer_contrast_res())
  chk(length(cr) == 1 && isTRUE(all.equal(cr[[1]]$band$est, cf$band$est, tolerance = 1e-8)),
      "the case-control contrast equals the group coefficient function", "the contrast differs from the coefficient")
  w <- render("windows", fmer_windows())
  chk(!is.null(w) && nrow(w) == 2 && abs(w$start[1] - 22) < 1e-8 && abs(w$end[1] - 28) < 1e-8,
      "clock-time windows are read onto the index (22:00 to 04:00 = 22 to 28 h)", "windows misread")
  for (o in c("fmer_spec_ui", "fmer_spec_table", "fmer_overview_ui", "fmer_raw_plot", "fmer_mean_plot", "fmer_coverage_plot", "fmer_pred_summary",
              "fmer_tests_table", "fmer_coef_select_ui", "fmer_coef_plot", "fmer_r2_plot", "fmer_r2_note", "fmer_vary_ui", "fmer_traj_plot",
              "fmer_contrast_table", "fmer_contrast_plot", "fmer_d_plot", "fmer_windows_table", "fmer_participant_ui", "fmer_individual_plot",
              "fmer_deviation_plot", "fmer_re_dist_plot", "fmer_comp_select_ui", "fmer_var_plot", "fmer_icc_plot", "fmer_dec_plot",
              "fmer_var_table", "fmer_var_windows", "fmer_fpca_note", "fmer_scree_plot", "fmer_eigfun_plot", "fmer_pm_plot",
              "fmer_warnings_ui", "fmer_diag_fitted", "fmer_diag_resid", "fmer_diag_qq", "fmer_diag_index", "fmer_diag_acf",
              "fmer_diag_rescurves", "fmer_diag_rescor", "fmer_diag_prmse", "fmer_smooth_table", "fmer_report_html", "fmer_method_ui"))
    render(o, output[[o]])
  session$setInputs(fmer_coef_sel = "x_group_case", fmer_participants = c("P01", "P40"), fmer_comp_sel = names(dance_fmer_re_cov(f))[1],
                    fmer_cov_kind = "model", fmer_vary = "group")
  for (o in c("fmer_coef_plot", "fmer_individual_plot", "fmer_cov_heat", "fmer_cor_heat", "fmer_vary_values_ui")) render(o, output[[o]])
  session$setInputs(fmer_vary_values = c("ctrl", "case"), fmer_pred_type = "marginal"); render("marginal trajectories", output$fmer_traj_plot)
  # the user's crashes: inputs still holding an earlier choice for a moment, and
  # a residual fPCA whose components stay under 90% of the variance
  session$setInputs(fmer_pred_type = "mean", fmer_vary_values = c("Q1", "Q2")); render("trajectories with stale levels", output$fmer_traj_plot)
  session$setInputs(fmer_contrast_sel = "3"); for (o in c("fmer_contrast_plot", "fmer_d_plot")) render(paste(o, "with a stale selection"), output[[o]])
  session$setInputs(fmer_contrast_sel = "1", fmer_fpca_target = "cond_resid", fmer_fpca_n = 2)
  render("residual fPCA under 90%", output$fmer_fpca_note)
  chk(grepl("did not reach 90%", dance_fmer_fpca_text(fmer_fpca(), f)) || any(fmer_fpca()$cumulative >= .9),
      "an fPCA under 90% of the variance is reported as such", "the fPCA text does not say 90% was not reached")
  session$setInputs(fmer_fpca_target = "model", fmer_fpca_n = 4)
  # items
  session$setInputs(fmer_item_vars = c("item_amp", "item_null"), fmer_item_type = "numeric", fmer_item_mode = "separate",
                    fmer_item_adjust = TRUE, fmer_items_run = 1)
  it <- values$fmer_items
  chk(isTRUE(it$ok) && it$table$p_adj[it$table$item == "item_amp"] < .01 && it$table$p_adj[it$table$item == "item_null"] > .05,
      "the amplitude item has a signature and the unrelated item does not", paste("items:", it$message %||% ""))
  session$setInputs(fmer_item_sel = "item_amp", fmer_templates = c("constant", "amplitude", "phase", "linear"), fmer_tpl_period = 24, fmer_tpl_delta = 0)
  tm <- render("templates", fmer_template_res())
  s <- tm$item_amp$similarity
  chk(s$template[which.max(abs(s$cosine))] == "amplitude", "the amplitude item's signature matches the amplitude template best",
      paste("best template:", s$template[which.max(abs(s$cosine))]))
  for (o in c("fmer_items_table", "fmer_items_freq", "fmer_item_heat", "fmer_item_sig_plot", "fmer_item_cat_plot", "fmer_tpl_table", "fmer_item_r2_plot", "fmer_item_diff_plot"))
    render(o, output[[o]])
  # comparison and cross-validation
  session$setInputs(fmer_cmp_models = c("fixed_only", "harmonic"), fmer_cmp_period = 24, fmer_cmp_harm = 2,
                    fmer_cv_scheme = "participant", fmer_cv_k = 4, fmer_cv_rep = 1, fmer_cv_seed = 3, fmer_cv_run = 1)
  cv <- values$fmer_cv
  chk(isTRUE(cv$ok) && nrow(cv$summary) == 3, "participant-level cross-validation of three models ran", paste("cv:", cv$message %||% ""))
  session$setInputs(fmer_insample_run = 1)
  chk(!is.null(values$fmer_insample) && all(values$fmer_insample$ok), "in-sample ML comparison ran", "in-sample comparison failed")
  for (o in c("fmer_cv_table", "fmer_cv_paired", "fmer_insample_table", "fmer_cmp_traj", "fmer_cmp_time", "fmer_cmp_part", "fmer_cmp_folds",
              "fmer_cmp_calib", "fmer_cmp_complexity")) render(o, output[[o]])
  # report text and exports
  session$setInputs(fmer_report_mode = "supplementary")
  rep <- paste(render("report", fmer_report_md()), collapse = "\n")
  chk(grepl("simultaneous band excluded zero", rep) && grepl("Under participant-level 4-fold cross-validation", rep) &&
        grepl("item_amp", rep) && grepl("Scheipl, F., Staicu", rep),
      "the report states the supported interval, the cross-validation, the items and the references", "the report is incomplete")
  tabs <- render("all tables", fmer_all_tables())
  chk(all(c("specification", "global_tests", "coefficient_functions", "contrasts", "variance_functions", "item_table", "cv_summary") %in% names(tabs)),
      sprintf("%d tables for export", length(tabs)), paste("tables:", paste(names(tabs), collapse = ",")))
  figs <- render("figures", fmer_figures())
  chk(length(figs) >= 30, sprintf("%d figures available as static plots", length(figs)), sprintf("only %d figures", length(figs)))
  d <- tempfile(); dir.create(d); dance_fmer_save(figs$coefficient, file.path(d, "c.tiff"), "tiff", 6, 4, 150)
  chk(file.exists(file.path(d, "c.tiff")) && file.size(file.path(d, "c.tiff")) > 1000, "a figure saves as TIFF", "TIFF export failed")
  apa <- paste(render("APA report", dance_apa_report(values, input, "T")), collapse = "\n")
  chk(grepl("Functional mixed-effects regression", apa) && grepl("simultaneous band excluded zero", apa),
      "the publication report has the FMER section", "the publication report lacks the FMER section")
  assign("app_fit", f, envir = globalenv()); assign("app_items", it, envir = globalenv()); assign("app_cv", cv, envir = globalenv())
  assign("app_code", render("script", generate_analysis_code(full = TRUE)), envir = globalenv())
  assign("app_data", values$data, envir = globalenv()); assign("app_contr", fmer_contrast_res(), envir = globalenv())

  # the hybrid mode: harmonic + localized departure
  session$setInputs(fosr_mode = "hybrid", fmer_time_type = "elapsed", fmer_predictors = "group", fmer_h_period = 24, fmer_h_harm = 1,
                    fmer_h_trend = "none", fmer_h_bypred = TRUE, fmer_h_corr = TRUE, fmer_h_corrby = TRUE, fmer_h_strategy = "joint")
  render("hybrid predictor settings", output$fmer_pred_settings_ui)
  session$setInputs(fmer_pt_1 = "categorical", fmer_pr_1 = "ctrl", fmer_run = 2)
  h <- values$fmer_fit
  chk(isTRUE(h$ok) && !is.null(h$hybrid), "the hybrid model is fitted", paste("hybrid:", h$message))
  if (isTRUE(h$ok)) {
    dep <- render("departures", fmer_hyb_dep())
    b <- dep$x_group_case$bands$departure
    chk(abs(h$grid[which.max(b$est)] - 16) < 2.5, sprintf("the cases' localized departure peaks near 16 h (%.1f h)", h$grid[which.max(b$est)]),
        "the departure is misplaced")
    for (o in c("fmer_hybrid_note", "fmer_harm_table", "fmer_hybrid_decomp", "fmer_hybrid_combined", "fmer_hybrid_correction", "fmer_dep_select_ui",
                "fmer_hybrid_departure")) render(o, output[[o]])
    code_h <- render("hybrid script", generate_analysis_code(full = TRUE))
    env <- new.env(parent = globalenv()); env$dance_input_data <- values$data
    ok <- tryCatch({ eval(parse(text = code_h), envir = env); TRUE }, error = function(e) { cat("   script error:", conditionMessage(e), "\n"); FALSE })
    chk(ok && isTRUE(all.equal(stats::coef(env$fmer_fit$model), stats::coef(h$model), tolerance = 1e-6)),
        "the script refits the hybrid model with the app's coefficients", "the hybrid script differs")
  }

  # a long table (one row per observation), with unequal spacing and missing rows
  set.seed(5)
  lt <- do.call(rbind, lapply(1:40, function(i) { tt <- sort(sample(c(0, 1, 2, 3.5, 5, 7, 9, 12, 15, 18, 21, 24), 10))
    data.frame(pid = sprintf("S%02d", i), hour = tt, cond = rep(c("a", "b"), 20)[i],
               score = 10 + 3 * sin(2 * pi * tt / 24) + (i %% 2 == 0) * 2 * (tt > 10) + rnorm(1) + rnorm(length(tt), 0, .5)) }))
  csv2 <- tempfile(fileext = ".csv"); write.csv(lt, csv2, row.names = FALSE)
  session$setInputs(datafile = list(name = "long.csv", datapath = csv2), data_format = "wide", load_data = 2)
  session$setInputs(fosr_mode = "fmer", fmer_source = "table", fmer_tbl_outcome = "score", fmer_tbl_time = "hour", fmer_tbl_id = "pid",
                    fmer_tbl_curve = "", fmer_tbl_cluster = "", fmer_time_type = "index", fmer_predictors = "cond")
  render("table predictor settings", output$fmer_pred_settings_ui)
  session$setInputs(fmer_pt_1 = "categorical", fmer_pr_1 = "a", fmer_run = 3)
  g <- values$fmer_fit
  chk(isTRUE(g$ok) && g$summary$n_unique_t == 12 && !g$summary$equally_spaced && nrow(g$data) == 400,
      "a long table with unequal spacing is fitted at its recorded times", paste("long table:", g$message %||% ""))
  if (isTRUE(g$ok)) {
    tb <- g$outputs$coef$x_cond_b
    chk(mean(tb$band$est[g$grid > 13]) > 1 && abs(mean(tb$band$est[g$grid < 8])) < 1,
        "the late condition difference is recovered from the irregular data", "the long-table effect is wrong")
    code_t <- render("table script", generate_analysis_code(full = TRUE))
    env <- new.env(parent = globalenv()); env$dance_input_data <- values$data
    ok <- tryCatch({ eval(parse(text = code_t), envir = env); TRUE }, error = function(e) { cat("   script error:", conditionMessage(e), "\n"); FALSE })
    chk(ok && isTRUE(all.equal(stats::coef(env$fmer_fit$model), stats::coef(g$model), tolerance = 1e-6)),
        "the script refits the long-table model with the app's coefficients", "the long-table script differs")
  }
  # a categorical, participant-level predictor in the random slopes; a
  # participant characteristic used as a scenario; sex used as a cluster:
  # each refused with what to do instead (a user's real mistake)
  session$setInputs(fosr_mode = "fmer", fmer_source = "curves", fmer_time_type = "elapsed", fmer_predictors = "group", fmer_random = "fs")
  session$setInputs(datafile = list(name = "stars.csv", datapath = csv), header = TRUE, sep = ",", data_format = "wide", load_data = 9)
  session$setInputs(sel_data_vars = names(d0)[-(1:5)], sel_cov_vars = c("group", "age", "item_amp", "item_null"), subject_id_var = "ID", apply_selection = 9)
  session$setInputs(fmer_pt_1 = "categorical", fmer_pr_1 = "ctrl", fmer_re_slopes = "group", fmer_run = 10)
  chk(isFALSE(values$fmer_fit$ok) && grepl("random slope for group needs a numeric predictor", values$fmer_fit$message, ignore.case = TRUE),
      "a categorical predictor in the random slopes is refused with what to do", paste("slopes:", values$fmer_fit$message))
  chk(is.null(output$fmer_slopes_ui), "no random-slope box is offered when no predictor varies within participants", "slope box offered")
  session$setInputs(fmer_re_slopes = character(0), fmer_random = "fs_curve", fmer_scenario_var = "item_null", fmer_run = 11)
  chk(isFALSE(values$fmer_fit$ok) && grepl("scenario variable is the same", values$fmer_fit$message),
      "a participant characteristic used as a scenario is refused with the reason", paste("scenario:", values$fmer_fit$message))
  session$setInputs(fmer_random = "fs_cluster", fmer_cluster_var = "group", fmer_run = 12)
  chk(isFALSE(values$fmer_fit$ok) && grepl("only 2 levels", values$fmer_fit$message), "a two-level 'cluster' is refused with the reason",
      paste("cluster:", values$fmer_fit$message))
  session$setInputs(fmer_random = "fs", fmer_run = 13)
  chk(isTRUE(values$fmer_fit$ok), "with the default random effects the same model fits", paste("default:", values$fmer_fit$message))
  render("getting started", fmer_getting_started())
  # refusals: participant and curve random functions with one curve each
  session$setInputs(fmer_random = "fs_curve", fmer_run = 4)
  chk(isFALSE(values$fmer_fit$ok) && grepl("one curve", values$fmer_fit$message),
      "participant + curve random functions with one curve per participant are refused, with the reason", "a non-identifiable model was fitted")
  session$setInputs(fmer_random = "fs", fmer_family = "binomial", fmer_run = 5)
  chk(isFALSE(values$fmer_fit$ok) && grepl("binomial", values$fmer_fit$message), "a binomial model of a rating is refused", "binomial accepted a rating")
  session$setInputs(fmer_family = "gaussian", fmer_cyclic = TRUE, fmer_period = 12, fmer_run = 6)
  chk(isFALSE(values$fmer_fit$ok) && grepl("cyclic", values$fmer_fit$message), "a cyclic basis over more than one cycle is refused", "a cyclic basis was forced on 24 h")
  # categories written with < and > (a user's "<50y" / ">50y" became the same
  # column and the model was refused): they stay distinct, are drawn as
  # written, and the script refits the same model
  d1 <- cbind(d0[, 1:5], age_cat = ifelse(d0$age < 40, "<40y", ">40y"), d0[, -(1:5)])
  names(d1)[-(1:6)] <- names(d0)[-(1:5)]
  csv1 <- tempfile(fileext = ".csv"); write.csv(d1, csv1, row.names = FALSE)
  session$setInputs(datafile = list(name = "ages.csv", datapath = csv1), header = TRUE, sep = ",", data_format = "wide", load_data = 10)
  session$setInputs(sel_data_vars = names(d1)[-(1:6)], sel_cov_vars = c("group", "age_cat"), subject_id_var = "ID", apply_selection = 10)
  session$setInputs(fosr_mode = "fmer", fmer_source = "curves", fmer_time_type = "clock", fmer_predictors = c("group", "age_cat"),
                    fmer_random = "fs", fmer_re_slopes = character(0), fmer_cyclic = FALSE, fmer_family = "gaussian")
  render("predictor settings (<, >)", output$fmer_pred_settings_ui)
  session$setInputs(fmer_pt_1 = "categorical", fmer_pr_1 = "ctrl", fmer_pt_2 = "categorical", fmer_pr_2 = "<40y", fmer_run = 14)
  h <- values$fmer_fit
  chk(isTRUE(h$ok) && "x_age_cat_gt_40y" %in% h$code$terms$col && any(h$code$terms$label == "age_cat: >40y vs <40y"),
      "categories '<40y' and '>40y' are coded as two levels and fitted", paste("< > levels:", h$message %||% ""))
  if (isTRUE(h$ok)) {
    session$setInputs(fmer_vary = "age_cat"); render("vary (<, >)", output$fmer_vary_values_ui)
    session$setInputs(fmer_vary_values = c("<40y", ">40y"), fmer_pred_type = "mean")
    w <- render("trajectories (<, >)", fmer_ly(fig_traj()))
    nms <- unlist(lapply(w$x$data, `[[`, "name"))
    chk(all(c("age_cat = &lt;40y", "age_cat = &gt;40y") %in% nms), "the plot shows '<40y' and '>40y' as written (escaped for plotly)",
        paste("trace names:", paste(nms, collapse = ", ")))
    chk(grepl("&lt;40y", dance_fmer_md_html("age_cat: >40y vs <40y")) && !grepl("<40y", dance_fmer_md_html("<40y")),
        "the report shows '<40y' as text, not as an HTML tag", "the report reads '<' as HTML")
    code_a <- render("script (<, >)", generate_analysis_code(full = TRUE))
    env <- new.env(parent = globalenv()); env$dance_input_data <- values$data
    ok <- tryCatch({ eval(parse(text = code_a), envir = env); TRUE }, error = function(e) { cat("   script error:", conditionMessage(e), "\n"); FALSE })
    chk(ok && isTRUE(all.equal(stats::coef(env$fmer_fit$model), stats::coef(h$model), tolerance = 1e-6)),
        "the script refits the '<' / '>' model with the app's coefficients", "the '<' / '>' script differs")
  }
})

# ---- the exported script refits the same model --------------------------------
if (exists("app_code") && !is.null(app_code)) {
  env <- new.env(parent = globalenv()); env$dance_input_data <- app_data
  ok <- tryCatch({ eval(parse(text = app_code), envir = env); TRUE }, error = function(e) { cat("   script error:", conditionMessage(e), "\n"); FALSE })
  sf <- if (ok) env$fmer_fit else NULL
  chk(ok && isTRUE(sf$ok), "the script runs and fits the model", "the script failed")
  chk(ok && setequal(sf$excluded, c("P05", "P40")), "the script leaves out the same participants", "the script's exclusions differ")
  if (ok && isTRUE(sf$ok)) {
    chk(isTRUE(all.equal(stats::coef(sf$model), stats::coef(app_fit$model), tolerance = 1e-6)), "the script's coefficients equal the app's", "coefficients differ")
    chk(isTRUE(all.equal(env$fmer_outputs$tests[, c("statistic", "p", "p_adj")], app_fit$outputs$tests[, c("statistic", "p", "p_adj")], tolerance = 1e-6)),
        "the script's global tests equal the app's", "tests differ")
    chk(isTRUE(all.equal(env$fmer_outputs$coef$x_group_case$band, app_fit$outputs$coef$x_group_case$band, tolerance = 1e-6)),
        "the script's coefficient function and simultaneous band equal the app's", "bands differ")
    chk(isTRUE(all.equal(env$fmer_outputs$contrasts[[1]]$band$est, app_contr[[1]]$band$est, tolerance = 1e-6)), "the script's contrast equals the app's", "contrast differs")
    chk(isTRUE(all.equal(env$fmer_outputs$decomposition$icc, app_fit$outputs$decomposition$icc, tolerance = 1e-6)), "the script's ICC(t) equals the app's", "ICC differs")
    chk(!is.null(env$fmer_items) && isTRUE(all.equal(env$fmer_items$table[, c("p", "IAD", "incremental_r2")], app_items$table[, c("p", "IAD", "incremental_r2")], tolerance = 1e-6)),
        "the script's item table equals the app's", "item table differs")
    chk(!is.null(env$fmer_cv) && isTRUE(all.equal(env$fmer_cv$summary, app_cv$summary, tolerance = 1e-6)), "the script's cross-validation equals the app's", "CV differs")
  }
}
cat(if (failures) sprintf("\n%d CHECK(S) FAILED\n", failures) else "\nALL CHECKS PASSED\n")
quit(status = as.integer(failures > 0))
