# ==============================================================================
# server/71_fmer.R -- FMER and hybrid modes of the FoSR tab: data, settings,
# fit, and the core results sections (ui/69_fmer.R)
#
# Fits are cached in values$fmer_*; figure settings only redraw. Every number
# shown comes from the pure helpers in server/08r-08y, which the exported
# script calls as well.
# ==============================================================================

fmer_ok <- function() { f <- values$fmer_fit; !is.null(f) && isTRUE(f$ok) }
fmer_nz <- function(x) if (is.null(x) || length(x) == 0 || (length(x) == 1 && (is.na(x) || !nzchar(as.character(x))))) NULL else x
# ggplot's font family "sans" is not a font name a browser knows (it falls
# back to serif). Remove it, so every text element uses the same font as the
# app's other interactive plots (plotly's default, or the restyled font).
fmer_drop_family <- function(x) {
  if (is.list(x)) {
    if (!is.null(x$family) && identical(x$family, "sans")) x$family <- NULL
    x[] <- lapply(x, fmer_drop_family)
  }
  x
}
fmer_ly <- function(p, tooltip = "all") {
  b <- plotly::plotly_build(plotly::ggplotly(p, tooltip = tooltip))
  b$x$layout <- fmer_drop_family(b$x$layout); b$x$data <- fmer_drop_family(b$x$data)
  plotly::config(b, displaylogo = FALSE)
}
fmer_dt <- function(df, digits = 3, pageLength = 10) {
  if (is.null(df) || !nrow(df)) return(DT::datatable(data.frame(Note = "Nothing to show yet."), rownames = FALSE, options = list(dom = "t")))
  num <- which(vapply(df, is.numeric, logical(1)))
  dt <- DT::datatable(df, rownames = FALSE, options = list(pageLength = pageLength, scrollX = TRUE, dom = "tip"))
  if (length(num)) dt <- DT::formatSignif(dt, num, digits = digits)
  dt
}

# ---- the figure settings ----------------------------------------------------------
fmer_gs <- reactive(list(
  title = fmer_nz(input$fmer_g_title), subtitle = fmer_nz(input$fmer_g_subtitle), xlab = fmer_nz(input$fmer_g_xlab), ylab = fmer_nz(input$fmer_g_ylab),
  ylim = if (is.finite(input$fmer_g_ymin %||% NA) && is.finite(input$fmer_g_ymax %||% NA)) c(input$fmer_g_ymin, input$fmer_g_ymax) else NULL,
  x_step = fmer_nz(input$fmer_g_xstep), legend = input$fmer_g_legend %||% "bottom", palette = input$fmer_g_palette %||% "dance",
  lwd = input$fmer_g_lwd %||% 0.9, band = input$fmer_g_band %||% "simultaneous", alpha = input$fmer_g_alpha %||% 0.22,
  ref = input$fmer_g_ref %||% 0, intervals = isTRUE(input$fmer_g_intervals %||% TRUE), facet_ncol = input$fmer_g_ncol %||% 3,
  style = input$plot_style %||% "legacy"))

# ---- data ------------------------------------------------------------------------------
output$fmer_table_ui <- renderUI({
  df <- values$raw_df
  if (is.null(df)) return(dance_status("Load a file at Data Import first (as 'Wide': one row per observation)."))
  cols <- names(df); none <- c("(none)" = "")
  tagList(fluidRow(column(6, selectInput("fmer_tbl_outcome", "Outcome", cols)), column(6, selectInput("fmer_tbl_time", "Time / index", cols))),
          fluidRow(column(4, selectInput("fmer_tbl_id", "Participant", cols)), column(4, selectInput("fmer_tbl_curve", "Curve / scenario", c(none, cols))),
                   column(4, selectInput("fmer_tbl_cluster", "Cluster", c(none, cols)))))
})

fmer_candidate_predictors <- reactive({
  if (identical(input$fmer_source, "table")) {
    df <- values$raw_df; if (is.null(df)) return(character(0))
    setdiff(names(df), c(input$fmer_tbl_outcome, input$fmer_tbl_time, input$fmer_tbl_id))
  } else names(values$covariates %||% data.frame())
})

output$fmer_predictor_ui <- renderUI({
  cand <- fmer_candidate_predictors()
  sel <- isolate(input$fmer_predictors)
  tagList(
    selectizeInput("fmer_predictors", "Predictors", choices = cand, selected = intersect(sel, cand), multiple = TRUE),
    dance_help("The variables whose association with the trajectory you want to estimate: e.g. age group, sex, a questionnaire score. ",
               "Each gets a coefficient function (how the trajectory differs with it across the index)."))
})

# The design variables, only when the chosen random-effects structure uses
# them: a SCENARIO (condition, day, session) varies within participants, each
# participant contributing one curve per scenario; a CLUSTER (centre, school)
# groups participants. Neither is a predictor.
fmer_needs_scenario <- function(r) r %in% c("fs_curve", "fs_curve_only", "fs_crossed")
output$fmer_design_ui <- renderUI({
  r <- input$fmer_random %||% "fs"
  if (!identical(input$fmer_source, "curves")) {
    if (fmer_needs_scenario(r) && is.null(fmer_nz(input$fmer_tbl_curve)))
      return(tags$div(class = "alert alert-warning", "This random-effects structure needs the curve / scenario column (above)."))
    if (r == "fs_cluster" && is.null(fmer_nz(input$fmer_tbl_cluster)))
      return(tags$div(class = "alert alert-warning", "This random-effects structure needs the cluster column (above)."))
    return(NULL)
  }
  cand <- names(values$covariates %||% data.frame())
  tagList(
    if (fmer_needs_scenario(r)) tagList(
      selectInput("fmer_scenario_var", "Scenario / condition / day", c("(choose)" = "", cand), selected = isolate(input$fmer_scenario_var)),
      dance_help("The variable that tells a participant's curves apart (condition, day, session). It must CHANGE within participants: each participant contributes one curve per scenario. A participant characteristic (age group, a questionnaire category) is a predictor, not a scenario.")),
    if (r == "fs_cluster") tagList(
      selectInput("fmer_cluster_var", "Cluster", c("(choose)" = "", cand), selected = isolate(input$fmer_cluster_var)),
      dance_help("A grouping of participants (study centre, school, family), with enough clusters (5 or more) to estimate their variance. A characteristic with a few categories, such as sex, is a predictor, not a cluster.")))
})

fmer_raw_column <- function(nm) {
  if (identical(input$fmer_source, "table")) values$raw_df[[nm]] else values$covariates[[nm]]
}

output$fmer_pred_settings_ui <- renderUI({
  pr <- input$fmer_predictors
  if (!length(pr)) return(NULL)
  rows <- lapply(seq_along(pr), function(i) {
    x <- fmer_raw_column(pr[i]); num <- is.numeric(x) && length(unique(stats::na.omit(x))) > 7
    ordn <- is.numeric(x) && !num
    lv <- sort(unique(as.character(stats::na.omit(x))))
    tags$div(style = "border-left:3px solid #dcd8ee;padding:2px 0 2px 8px;margin:4px 0",
      tags$b(pr[i]),
      fluidRow(column(6, selectInput(paste0("fmer_pt_", i), NULL, c("Continuous" = "continuous", "Categorical" = "categorical",
                                       "Ordinal as number" = "ordinal_numeric", "Ordinal as categories" = "ordinal_categorical"),
                                     selected = if (num) "continuous" else if (ordn) "ordinal_numeric" else "categorical")),
               column(6, conditionalPanel(sprintf("input.fmer_pt_%d == 'continuous' || input.fmer_pt_%d == 'ordinal_numeric'", i, i),
                        selectInput(paste0("fmer_pe_", i), NULL, c("Time-varying linear" = "tv_linear", "Time-constant linear" = "const_linear",
                                    "Nonlinear, time-constant" = "nonlin_const", "Nonlinear, time-varying (surface)" = "nonlin_tv"))),
                      conditionalPanel(sprintf("input.fmer_pt_%d == 'categorical' || input.fmer_pt_%d == 'ordinal_categorical'", i, i),
                        selectInput(paste0("fmer_pr_", i), NULL, c(setNames(lv, paste("reference:", lv))))))),
      fluidRow(column(6, conditionalPanel(sprintf("input.fmer_pt_%d == 'continuous' || input.fmer_pt_%d == 'ordinal_numeric'", i, i),
                        selectInput(paste0("fmer_ps_", i), NULL, c("z-standardized" = "z", "Mean-centred" = "center", "As is" = "none")))),
               column(6, conditionalPanel(sprintf("input.fmer_pt_%d == 'categorical' || input.fmer_pt_%d == 'ordinal_categorical'", i, i),
                        selectInput(paste0("fmer_pc_", i), NULL, c("Reference coding" = "treatment", "Sum-to-zero coding" = "sum"))))))
  })
  pairs <- if (length(pr) > 1) utils::combn(pr, 2, simplify = FALSE) else list()
  tagList(rows,
    if (length(pairs)) selectizeInput("fmer_interactions", "Interactions (both main effects stay in)", multiple = TRUE,
                                      choices = stats::setNames(vapply(pairs, paste, "", collapse = "|||"), vapply(pairs, paste, "", collapse = " x "))),
    dance_help("Continuous predictors are z-standardized over participants by default (not over observations). Ordinal items can enter as numbers (equal spacing assumed, stated) or as categories (no spacing assumed). ",
              "A time-varying linear effect beta(t) x is the expected difference in the outcome per unit of x at each index value; a surface f(t, x) lets the association be nonlinear in x as well."))
})

output$fmer_slopes_ui <- renderUI({
  # only numeric predictors that change WITHIN participants can have a
  # participant-specific slope; anything else is not identifiable
  pr <- input$fmer_predictors; if (!length(pr)) return(NULL)
  ids <- if (identical(input$fmer_source, "table")) values$raw_df[[input$fmer_tbl_id %||% ""]] else values$subject_ids
  ok <- pr[vapply(pr, function(p) {
    x <- fmer_raw_column(p)
    if (!is.numeric(x) || is.null(ids) || length(ids) != length(x)) return(FALSE)
    any(tapply(x, ids, function(v) length(unique(stats::na.omit(v))) > 1), na.rm = TRUE)
  }, logical(1))]
  if (!length(ok)) return(NULL)
  tags$details(tags$summary(tags$b("Random slopes (optional)")),
    selectizeInput("fmer_re_slopes", "Scalar random slopes", choices = ok, multiple = TRUE),
    selectizeInput("fmer_fs_slopes", "Functional random slopes", choices = ok, multiple = TRUE),
    dance_help("Only numeric predictors that change within participants are offered: a slope for a characteristic that is constant within a participant cannot be told apart from that participant's intercept."))
})

fmer_predictor_list <- reactive({
  pr <- input$fmer_predictors %||% character(0)
  lapply(seq_along(pr), function(i) {
    type <- input[[paste0("fmer_pt_", i)]] %||% "continuous"
    cat <- type %in% c("categorical", "ordinal_categorical")
    list(name = pr[i], type = type,
         effect = if (cat) "tv_linear" else input[[paste0("fmer_pe_", i)]] %||% "tv_linear",
         scaling = if (cat) NULL else input[[paste0("fmer_ps_", i)]] %||% "z",
         ref = if (cat) input[[paste0("fmer_pr_", i)]] else NULL,
         contrast = if (cat) input[[paste0("fmer_pc_", i)]] %||% "treatment" else NULL)
  })
})

fmer_interaction_list <- reactive(lapply(input$fmer_interactions %||% character(0), function(s) strsplit(s, "|||", fixed = TRUE)[[1]]))

fmer_random_list <- reactive({
  r <- input$fmer_random %||% "fs"
  F <- function(f, type, label) list(factor = f, type = type, label = label)
  out <- switch(r,
    fs = list(F(".id", "fs", "participant")), pcre = list(F(".id", "pcre", "participant")),
    re = list(F(".id", "re", "participant")), re_t = list(F(".id", "re", "participant"), F(".id", "re_t", "participant")),
    fs_curve = list(F(".id", "fs", "participant"), F(".curve", "fs", "curve")), fs_curve_only = list(F(".curve", "fs", "curve")),
    fs_cluster = list(F(".cluster", "fs", "cluster"), F(".id", "fs", "participant")),
    fs_crossed = list(F(".id", "fs", "participant"), F(".scenario", "fs", "scenario")), none = list())
  for (v in input$fmer_re_slopes %||% character(0)) out[[length(out) + 1]] <- list(factor = ".id", type = "re_slope", var = paste0("x_", dance_fmer_safe(v)), label = "participant")
  for (v in input$fmer_fs_slopes %||% character(0)) out[[length(out) + 1]] <- list(factor = ".id", type = "fs_slope", var = paste0("x_", dance_fmer_safe(v)), label = "participant")
  out
})

fmer_spec_now <- reactive({
  bl <- c(input$fmer_bound_lo %||% NA, input$fmer_bound_hi %||% NA)
  dance_fmer_spec(
    family = input$fmer_family %||% "gaussian", rescale = input$fmer_rescale %||% 1,
    boundary = if (isTRUE(input$fmer_squeeze)) "squeeze" else "none", bounds = if (all(is.finite(bl))) bl else NULL,
    bs = input$fmer_bs %||% "tp", cyclic = isTRUE(input$fmer_cyclic), period = input$fmer_period %||% 24,
    k_mean = input$fmer_k_mean %||% 10, k_fixed = input$fmer_k_fixed %||% 8, k_re = input$fmer_k_re %||% 5,
    k_nonlin = input$fmer_k_nonlin %||% 6, k_int = input$fmer_k_int %||% 5, decompose = isTRUE(input$fmer_decompose %||% TRUE),
    random = fmer_random_list(), engine = input$fmer_engine %||% "bam", method = input$fmer_method %||% "fREML",
    discrete = isTRUE(input$fmer_discrete %||% TRUE), ar1 = isTRUE(input$fmer_ar1), rho = input$fmer_rho %||% 0,
    select = isTRUE(input$fmer_select),
    conf = input$fmer_conf %||% 0.95, n_sim = as.integer(input$fmer_nsim %||% 10000), seed = as.integer(input$fmer_seed %||% 20251213),
    cov = input$fmer_cov %||% "Vc", adjust = input$fmer_adjust %||% "holm",
    pcre_var = input$fmer_pcre_var %||% 0.95, pcre_max = input$fmer_pcre_max %||% 6)
})

fmer_hybrid_now <- reactive({
  dance_fmer_hybrid_spec(period = input$fmer_h_period %||% 24, n_harmonics = input$fmer_h_harm %||% 1,
                         trend = input$fmer_h_trend %||% "none",
                         tau = if (identical(input$fmer_h_trend, "exp_sat") && identical(input$fmer_h_tau_mode, "fixed")) input$fmer_h_tau else NULL,
                         by_predictor = isTRUE(input$fmer_h_bypred %||% TRUE), correction = isTRUE(input$fmer_h_corr %||% TRUE),
                         correction_by = isTRUE(input$fmer_h_corrby %||% TRUE), strategy = input$fmer_h_strategy %||% "joint")
})

# The settings that define the data, recorded for the script.
fmer_data_settings <- reactive({
  src <- input$fmer_source %||% "curves"
  list(source = src, time_type = input$fmer_time_type %||% "elapsed", origin = fmer_nz(input$fmer_time_origin),
       period = input$fmer_period %||% 24, predictors_raw = input$fmer_predictors %||% character(0),
       scenario = if (fmer_needs_scenario(input$fmer_random %||% "fs")) fmer_nz(input$fmer_scenario_var) else NULL,
       cluster = if (identical(input$fmer_random, "fs_cluster")) fmer_nz(input$fmer_cluster_var) else NULL,
       tbl = if (src == "table") list(outcome = input$fmer_tbl_outcome, time = input$fmer_tbl_time, id = input$fmer_tbl_id,
                                      curve = fmer_nz(input$fmer_tbl_curve), cluster = fmer_nz(input$fmer_tbl_cluster)) else NULL)
})

# The long frame (an error message on failure).
fmer_build_long <- function(ds) {
  if (ds$source == "table") {
    df <- values$raw_df; if (is.null(df)) stop("No file is loaded.")
    d <- dance_fmer_long_table(df, ds$tbl$outcome, ds$tbl$time, ds$tbl$id, ds$tbl$curve, ds$tbl$cluster,
                               predictors = unique(c(ds$predictors_raw)))
    clock <- isTRUE(attr(d, "clock_text"))
  } else {
    Y <- values$data; if (is.null(Y)) stop("No curves are selected at Data Import.")
    tm <- dance_fmer_times(values$time_clock, values$time_numeric, ncol(Y))
    ids <- values$subject_ids %||% rownames(Y) %||% seq_len(nrow(Y))
    cv <- values$covariates
    use <- unique(c(ds$predictors_raw, ds$scenario, ds$cluster)); use <- intersect(use, names(cv %||% data.frame()))
    d <- dance_fmer_long_wide(Y, tm$times, ids, if (length(use)) cv[, use, drop = FALSE] else NULL)
    if (!is.null(ds$scenario)) d$.scenario <- factor(d[[ds$scenario]])
    if (!is.null(ds$cluster)) d$.cluster <- factor(d[[ds$cluster]])
    if (!is.null(ds$scenario)) d$.curve <- factor(paste(d$.id, d$.scenario, sep = "|"))
    clock <- tm$clock
  }
  origin <- if (!is.null(ds$origin)) dance_fmer_parse_time(ds$origin) else NULL
  dance_fmer_time(d, ds$time_type, origin = origin, period = ds$period, clock = clock)
}

# ---- FIT -----------------------------------------------------------------------------------
observeEvent(input$fmer_run, {
  ds <- fmer_data_settings(); spec <- fmer_spec_now(); preds <- fmer_predictor_list(); ia <- fmer_interaction_list()
  hybrid <- identical(input$fosr_mode, "hybrid"); hs <- if (hybrid) fmer_hybrid_now() else NULL
  res <- withProgress(message = if (hybrid) "Fitting the hybrid model" else "Fitting the functional mixed model", value = 0.2, {
    d <- tryCatch(fmer_build_long(ds), error = function(e) e)
    if (inherits(d, "error")) list(ok = FALSE, message = conditionMessage(d)) else {
      cx <- dance_fmer_complexity(d, spec, length(preds) + length(ia))
      if (!is.null(cx$warning)) showNotification(cx$warning, type = "warning", duration = 15)
      incProgress(0.2, detail = sprintf("%d observations, about %d coefficients", nrow(d), round(cx$coefficients)))
      f <- tryCatch(if (hybrid) dance_fmer_hybrid_fit(d, spec, preds, hs) else dance_fmer_fit(d, spec, preds, ia),
                    error = function(e) list(ok = FALSE, message = conditionMessage(e)))
      if (isTRUE(f$ok)) { incProgress(0.3, detail = "simultaneous bands"); f$outputs <- dance_fmer_outputs(f) }
      f
    }
  })
  values$fmer_fit <- res
  values$fmer_settings <- list(data = ds, spec = spec, predictors = preds, interactions = ia, hybrid = hs, mode = input$fosr_mode,
                               outcome = input$fmer_outcome_label %||% "the outcome", units = input$fmer_units %||% "")
  values$fmer_contrasts <- list(); values$fmer_items <- NULL; values$fmer_cv <- NULL; values$fmer_insample <- NULL
  values$fmer_sens <- NULL; values$fmer_infl <- NULL; values$fmer_boot <- NULL
  if (!isTRUE(res$ok)) showNotification(paste("The model was not fitted:", res$message), type = "error", duration = 12)
  else showNotification(sprintf("Fitted in %.1f s.", res$seconds %||% NA), type = "message")
})

output$fmer_run_note <- renderUI({
  f <- values$fmer_fit
  if (is.null(f)) return(dance_status("Nothing fitted yet."))
  if (!isTRUE(f$ok)) return(tags$div(class = "alert alert-danger", style = "margin-top:8px", tags$b("Not fitted. "), f$message))
  tags$div(style = "margin-top:8px;color:#3c6e47", sprintf("Fitted: %s, %d observations, %.1f s.", f$engine, nrow(f$data), f$seconds %||% NA))
})

# show only the sections that apply
observe({
  f <- values$fmer_fit; ok <- !is.null(f) && isTRUE(f$ok)
  has_pred <- ok && nrow(f$code$terms) > 0
  has_re <- ok && length(f$re_smooths) > 0
  has_hyb <- ok && (!is.null(f$hybrid) || !is.null(f$two_stage))
  vis <- c(spec = TRUE, method = TRUE, overview = ok, fixed = has_pred, traj = ok, contrasts = has_pred, random = has_re,
           variance = has_re, fpca = ok, items = ok, hybrid = has_hyb, diag = ok, compare = ok, report = ok, export = ok)
  for (v in names(vis)) if (vis[[v]]) showTab("fmer_tabs", v) else hideTab("fmer_tabs", v)
})

# ---- SPECIFICATION ----------------------------------------------------------------------------
output$fmer_spec_ui <- renderUI({
  f <- values$fmer_fit
  if (is.null(f)) return(fmer_getting_started())
  if (!isTRUE(f$ok)) return(tagList(tags$div(class = "alert alert-danger", tags$b("The model was not fitted. "), f$message,
                                              if (length(f$warnings)) tags$ul(lapply(f$warnings, tags$li))), fmer_getting_started()))
  withMathJax(tags$div(
    tags$p(tags$b("Model: "), sprintf("$$%s$$", dance_fmer_equation(f))),
    tags$p(tags$b("Formula: "), tags$code(f$formula)),
    tags$p(tags$b("Covariance for inference: "), f$V_label),
    if (!is.null(f$pcre)) tags$p(sprintf("FPC random effects: %d eigenfunctions (%s%% of the residual-curve variance).", f$pcre$npc,
                                         dance_fmer_fmt(100 * sum(f$pcre$share), 1)))))
})
output$fmer_spec_table <- DT::renderDT({ req(fmer_ok()); fmer_dt(dance_fmer_spec_table(values$fmer_fit, list(outcome = values$fmer_settings$outcome)), pageLength = 25) })

# ---- OVERVIEW -----------------------------------------------------------------------------------
output$fmer_overview_ui <- renderUI({
  req(fmer_ok()); f <- values$fmer_fit; s <- f$summary; r2 <- f$outputs$r2
  tags$div(
    tags$p(sprintf("%d participants, %d curves, %d observations, %d distinct index values (%s). Observations per participant: %g to %g (median %g); per curve: %g to %g. Curves per participant: up to %g.",
                   s$n_participants, s$n_curves, s$n_obs, s$n_unique_t, if (isTRUE(s$equally_spaced)) "equally spaced" else "unequally spaced",
                   s$obs_per_participant[1], s$obs_per_participant[3], s$obs_per_participant[2], s$obs_per_curve[1], s$obs_per_curve[3], s$curves_per_participant[3])),
    tags$p(sprintf("In-sample integrated R-squared: %s (population predictions), %s (with the random effects).",
                   dance_fmer_fmt(r2$integrated_population), dance_fmer_fmt(r2$integrated_conditional))),
    if (length(f$warnings)) tags$div(class = "alert alert-warning", tags$b("Stated caveats"), tags$ul(lapply(f$warnings, tags$li))))
})

fmer_unit_scale <- function(f) f$spec$rescale %||% 1

fig_raw <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; d <- f$data
  cu <- levels(d$.curve); n <- min(length(cu), input$fmer_n_curves %||% 30)
  keep <- d$.curve %in% cu[seq_len(n)]
  col_by <- (values$fmer_settings$predictors %||% list())
  grp <- if (length(col_by) && col_by[[1]]$type %in% c("categorical", "ordinal_categorical")) as.character(d[[col_by[[1]]$name]]) else "curve"
  df <- data.frame(t = d$.t[keep], est = d$.y[keep] * fmer_unit_scale(f), curve = d$.curve[keep], group = grp[keep])
  gs <- dance_fmer_gs(fmer_gs())
  p <- ggplot2::ggplot(df, ggplot2::aes(x = t, y = est, group = curve, colour = group)) + ggplot2::geom_line(alpha = 0.45, linewidth = 0.4) +
    ggplot2::scale_colour_manual(values = dance_fmer_palette(unique(df$group), gs)) + dance_fmer_xscale(f$time, range(df$t), gs) + dance_fmer_theme(gs)
  if (length(unique(df$group)) == 1) p <- p + ggplot2::guides(colour = "none")
  dance_fmer_labs(p, gs, f$time$label, values$fmer_settings$outcome, sprintf("Observed curves (%d of %d)", n, length(cu)))
})
output$fmer_raw_plot <- plotly::renderPlotly(fmer_ly(fig_raw()))

fig_mean <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; o <- f$outputs; d <- f$data
  obs <- stats::aggregate(list(y = d$.y * fmer_unit_scale(f)), list(t = d$.t), mean)
  df <- rbind(dance_fmer_band_df(o$at_means, f$grid, "estimated (others at their means)"),
              if (!is.null(o$marginal$band$slo)) dance_fmer_band_df(o$marginal$band, f$grid, "covariate-standardized"))
  dance_fmer_gg_lines(df, f$time, fmer_gs(), f$time$label, values$fmer_settings$outcome, "Observed mean and estimated population trajectory",
                      points = data.frame(t = obs$t, y = obs$y, group = "observed mean"), ref = NA)
})
output$fmer_mean_plot <- plotly::renderPlotly(fmer_ly(fig_mean()))

output$fmer_coverage_plot <- plotly::renderPlotly({
  req(fmer_ok()); f <- values$fmer_fit; cv <- f$summary$coverage
  p <- ggplot2::ggplot(cv, ggplot2::aes(x = t, y = share)) + ggplot2::geom_col(fill = DANCE_SERIES1, width = min(diff(sort(unique(cv$t))), 1) * 0.8) +
    dance_fmer_xscale(f$time, range(cv$t), dance_fmer_gs(fmer_gs())) + dance_fmer_theme(dance_fmer_gs(fmer_gs())) +
    ggplot2::labs(x = f$time$label, y = "Share of curves observed", title = "Observations across the domain")
  fmer_ly(p)
})
output$fmer_pred_summary <- DT::renderDT({
  req(fmer_ok()); f <- values$fmer_fit
  pr <- unique(vapply(values$fmer_settings$predictors, `[[`, "", "name"))
  fmer_dt(if (length(pr)) dance_fmer_predictor_summary(f$data, pr) else NULL)
})

# ---- FIXED EFFECTS -------------------------------------------------------------------------------
output$fmer_tests_table <- DT::renderDT({
  req(fmer_ok()); t <- values$fmer_fit$outputs$tests
  fmer_dt(t[, intersect(c("predictor", "component", "test", "statistic", "edf", "ref_df", "p", "p_adj", "adjust"), names(t)), drop = FALSE])
})
output$fmer_tests_note <- renderUI(dance_help(
  "Constant part: the average level of the effect (Wald). Time-varying part: whether the effect changes across the index (Wood 2013 test of the smooth constrained to zero at the start). ",
  "Complete effect: whether beta(t) is zero everywhere, from the simultaneous band (sup-t). A significant complete effect does not mean the effect varies over time: that is the time-varying test. ",
  "p_adj adjusts across predictors within each kind of test; the functional domain itself is covered by the simultaneous band."))

output$fmer_coef_select_ui <- renderUI({
  req(fmer_ok()); oc <- values$fmer_fit$outputs$coef
  if (!length(oc)) return(dance_status("No linear coefficient functions in this model."))
  selectInput("fmer_coef_sel", "Coefficient function", stats::setNames(names(oc), vapply(oc, `[[`, "", "label")))
})
fig_coef <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; cf <- f$outputs$coef[[input$fmer_coef_sel %||% names(f$outputs$coef)[1]]]; req(cf)
  cc <- f$code$coding[[f$code$terms$predictor[match(cf$col, f$code$terms$col)]]]
  per <- if (!is.null(cc) && cc$type %in% c("continuous", "ordinal_numeric")) (if (identical(cc$scaling, "z")) " per SD" else " per unit") else ""
  dance_fmer_gg_lines(dance_fmer_band_df(cf$band, f$grid, cf$label, fmer_unit_scale(f)), f$time, fmer_gs(), f$time$label,
                      sprintf("Coefficient%s", per), cf$label, intervals = cf$intervals,
                      subtitle = sprintf("%g%% simultaneous band (critical value %.2f); shaded: supported intervals", 100 * f$spec$conf, attr(cf$band, "crit")))
})
output$fmer_coef_plot <- plotly::renderPlotly(fmer_ly(fig_coef()))
output$fmer_coef_note <- renderUI({
  req(fmer_ok()); f <- values$fmer_fit; cf <- f$outputs$coef[[input$fmer_coef_sel %||% ""]]; req(cf)
  es <- cf$effect; iv <- cf$intervals; tl <- function(x) dance_fmer_time_label(x, f$time)
  tags$div(style = "font-size:12px;color:#555",
    sprintf("IMD %s, IAD %s, RMSFD %s; maximum |beta| %s (%s) at %s. Supported intervals: %s.",
            dance_fmer_fmt(es$IMD), dance_fmer_fmt(es$IAD), dance_fmer_fmt(es$RMSFD), dance_fmer_fmt(es$max_abs),
            if (es$max_sign > 0) "positive" else "negative", tl(es$max_at),
            if (nrow(iv)) paste(sprintf("%s to %s (%s)", tl(iv$start), tl(iv$end), iv$direction), collapse = "; ") else "none"),
    dance_help("Interval boundaries are interpolated estimates, not change points. A region where the band includes zero is not evidence of no association."))
})

# nonlinear predictors: the surface f(t, x) as a heatmap (difference from the median) and in 3-D
output$fmer_nonlin_ui <- renderUI({
  req(fmer_ok()); tt <- values$fmer_fit$code$terms
  nl <- unique(tt$predictor[tt$effect %in% c("nonlin_const", "nonlin_tv")])
  if (!length(nl)) return(NULL)
  tagList(tags$h4("Nonlinear predictor effects"), selectInput("fmer_nl_sel", NULL, nl),
          fluidRow(column(6, plotlyOutput("fmer_surface_heat", height = "380px")), column(6, plotlyOutput("fmer_surface_3d", height = "380px"))))
})
fmer_surface <- reactive({
  req(fmer_ok(), input$fmer_nl_sel); f <- values$fmer_fit; cc <- f$code$coding[[input$fmer_nl_sel]]
  xs <- seq(cc$raw_q[1], cc$raw_q[5], length.out = 25); th <- stats::coef(f$model)
  ref <- drop(dance_fmer_X(f, dance_fmer_newdata(f, stats::setNames(list(cc$raw_q[3]), input$fmer_nl_sel))) %*% th)
  M <- vapply(xs, function(x) drop(dance_fmer_X(f, dance_fmer_newdata(f, stats::setNames(list(x), input$fmer_nl_sel))) %*% th), numeric(length(f$grid)))
  list(x = xs, M = M * fmer_unit_scale(f), D = (M - ref) * fmer_unit_scale(f))
})
output$fmer_surface_heat <- plotly::renderPlotly({
  s <- fmer_surface(); f <- values$fmer_fit
  fmer_ly(dance_fmer_gg_heat(t(s$D), f$grid, s$x, fmer_gs(), TRUE, f$time, NULL, f$time$label, input$fmer_nl_sel,
                             sprintf("Difference from %s at its median", input$fmer_nl_sel), "difference"))
})
output$fmer_surface_3d <- plotly::renderPlotly({
  s <- fmer_surface(); f <- values$fmer_fit
  plotly::layout(plotly::plot_ly(x = f$grid, y = s$x, z = t(s$M), type = "surface", colorscale = "Viridis", showscale = FALSE),
                 scene = list(xaxis = list(title = "index"), yaxis = list(title = input$fmer_nl_sel), zaxis = list(title = "predicted")),
                 title = "Predicted surface (interactive only)")
})

fig_r2 <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; r2 <- f$outputs$r2
  df <- rbind(data.frame(t = r2$t, est = r2$population, group = "population (fixed effects)"),
              data.frame(t = r2$t, est = r2$conditional, group = "conditional (with random effects)"))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label, "R-squared(t)", "Explained variance across the index", ref = 0)
})
output$fmer_r2_plot <- plotly::renderPlotly(fmer_ly(fig_r2()))
output$fmer_r2_note <- renderUI({
  req(fmer_ok()); r2 <- values$fmer_fit$outputs$r2
  tags$div(style = "font-size:12px", tags$p(sprintf("Integrated R-squared = 1 - integral SSE / integral SST: %s (population), %s (conditional). In sample; RMSE %s / %s.",
                                                    dance_fmer_fmt(r2$integrated_population), dance_fmer_fmt(r2$integrated_conditional),
                                                    dance_fmer_fmt(r2$rmse_population), dance_fmer_fmt(r2$rmse_conditional))),
           dance_help("The integrated value is a ratio of integrals over the index, not the average of R-squared(t). Out-of-sample R-squared is on the Model comparison section (and may be negative)."))
})

# ---- PREDICTED TRAJECTORIES ---------------------------------------------------------------------
output$fmer_vary_ui <- renderUI({
  req(fmer_ok()); pr <- names(values$fmer_fit$code$coding)
  selectInput("fmer_vary", "Vary", c("(population only)" = "", pr))
})
output$fmer_vary_values_ui <- renderUI({
  req(fmer_ok(), fmer_nz(input$fmer_vary)); cc <- values$fmer_fit$code$coding[[input$fmer_vary]]
  if (cc$type %in% c("continuous", "ordinal_numeric"))
    textInput("fmer_vary_values", "Values (comma-separated)", paste(signif(cc$raw_q[c(1, 3, 5)], 3), collapse = ", "))
  else selectizeInput("fmer_vary_values", "Levels", cc$levels, selected = cc$levels, multiple = TRUE)
})
fmer_vary_set <- reactive({
  req(fmer_ok()); v <- fmer_nz(input$fmer_vary)
  if (is.null(v)) return(list(list(label = "population", values = list())))
  cc <- values$fmer_fit$code$coding[[v]]
  vals <- if (cc$type %in% c("continuous", "ordinal_numeric")) suppressWarnings(as.numeric(strsplit(input$fmer_vary_values %||% "", ",")[[1]]))
          else input$fmer_vary_values
  vals <- vals[!is.na(vals)]
  # the level box can still hold the previous predictor's levels for a moment
  # after the predictor is changed: wait until it shows this one's
  if (!cc$type %in% c("continuous", "ordinal_numeric")) req(length(vals), all(vals %in% cc$levels))
  lapply(vals, function(x) list(label = sprintf("%s = %s", v, x), values = stats::setNames(list(x), v)))
})
fig_traj <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; type <- input$fmer_pred_type %||% "mean"
  rows <- lapply(fmer_vary_set(), function(s) {
    b <- if (type == "marginal") dance_fmer_trajectory_marginal(f, s$values) else dance_fmer_trajectory(f, s$values, others = type)
    if (is.null(b)) return(NULL)
    dance_fmer_band_df(b, f$grid, s$label)
  })
  df <- do.call(rbind, rows); validate(need(!is.null(df), "Covariate-standardized trajectories need an identity link and linear terms."))
  dance_fmer_gg_lines(df, f$time, fmer_gs(), f$time$label, values$fmer_settings$outcome, "Population-level predicted trajectories", ref = NA)
})
output$fmer_traj_plot <- plotly::renderPlotly(fmer_ly(fig_traj()))
output$fmer_traj_note <- renderUI(dance_help(
  "Population-level predictions: the fixed effects only, without any participant's random deviation (for an identity link this is also the population-average trajectory). ",
  "'At the means' holds the other predictors at their participant means (reference level for factors); 'reference' at 0 after coding; 'covariate-standardized' averages over the participants' own predictor values. ",
  "For a non-identity link a conditional (random effect = 0) prediction is not the population average; the response-scale band is simulated from the coefficient covariance."))

# ---- CONTRASTS -------------------------------------------------------------------------------------
output$fmer_contrast_builder <- renderUI({
  req(fmer_ok()); cod <- values$fmer_fit$code$coding
  rows <- lapply(seq_along(cod), function(i) {
    nm <- names(cod)[i]; cc <- cod[[i]]
    if (cc$type %in% c("continuous", "ordinal_numeric"))
      fluidRow(column(4, tags$b(nm)), column(4, numericInput(paste0("fmer_ca_", i), "A", signif(cc$raw_q[5], 3))), column(4, numericInput(paste0("fmer_cb_", i), "B", signif(cc$raw_q[1], 3))))
    else fluidRow(column(4, tags$b(nm)), column(4, selectInput(paste0("fmer_ca_", i), "A", cc$levels, utils::tail(cc$levels, 1))),
                  column(4, selectInput(paste0("fmer_cb_", i), "B", cc$levels, cc$ref)))
  })
  tagList(rows, textInput("fmer_contrast_label", "Label", ""),
          dance_help("A minus B, the other predictors at their means / reference levels. The difference is in the outcome's own units (on the response scale for a non-identity link, from the full predictions)."))
})
observeEvent(input$fmer_add_contrast, {
  req(fmer_ok()); cod <- values$fmer_fit$code$coding
  A <- B <- list()
  for (i in seq_along(cod)) { A[[names(cod)[i]]] <- input[[paste0("fmer_ca_", i)]]; B[[names(cod)[i]]] <- input[[paste0("fmer_cb_", i)]] }
  diffs <- names(cod)[vapply(names(cod), function(n) !identical(as.character(A[[n]]), as.character(B[[n]])), logical(1))]
  lab <- fmer_nz(input$fmer_contrast_label) %||% paste(vapply(diffs, function(n) sprintf("%s %s vs %s", n, A[[n]], B[[n]]), ""), collapse = ", ")
  if (!length(diffs)) { showNotification("A and B are the same.", type = "warning"); return() }
  for (n in diffs) if (!cod[[n]]$type %in% c("continuous", "ordinal_numeric") &&
                       !all(c(A[[n]], B[[n]]) %in% cod[[n]]$levels)) {
    showNotification(sprintf("Pick the levels of %s again: the boxes still show those of an earlier model.", n), type = "warning"); return()
  }
  values$fmer_contrasts <- c(values$fmer_contrasts %||% list(), list(list(label = lab, A = A[diffs], B = B[diffs])))
})
fmer_contrast_res <- reactive({
  req(fmer_ok()); cl <- values$fmer_contrasts %||% list(); if (!length(cl)) return(list())
  f <- values$fmer_fit; dec <- f$outputs$decomposition
  lapply(cl, function(cn) {
    r <- dance_fmer_contrast(f, cn$A, cn$B, cn$label)
    sdr <- dance_fmer_sd_ref(f, input$fmer_sd_type %||% "conditional", dec)
    if (!is.null(sdr)) { r$d <- r$band$est / sdr; r$d_type <- input$fmer_sd_type }
    r
  })
})
output$fmer_contrast_table <- DT::renderDT({
  cr <- fmer_contrast_res(); if (!length(cr)) return(fmer_dt(NULL))
  f <- values$fmer_fit; tl <- function(x) dance_fmer_time_label(x, f$time)
  fmer_dt(do.call(rbind, lapply(cr, function(r) data.frame(contrast = r$label, IMD = r$effect$IMD, IAD = r$effect$IAD, RMSFD = r$effect$RMSFD,
    max_abs = r$effect$max_abs, direction = ifelse(r$effect$max_sign > 0, "A higher", "A lower"), at = tl(r$effect$max_at), p_sup = r$p_sup,
    intervals = if (nrow(r$intervals)) paste(sprintf("%s to %s (%s)", tl(r$intervals$start), tl(r$intervals$end), r$intervals$direction), collapse = "; ") else "none",
    scale = r$scale, stringsAsFactors = FALSE))))
})
output$fmer_contrast_select_ui <- renderUI({
  cr <- fmer_contrast_res(); if (!length(cr)) return(dance_status("Add a contrast above."))
  selectInput("fmer_contrast_sel", "Contrast", stats::setNames(seq_along(cr), vapply(cr, `[[`, "", "label")))
})
# the selection can point past the list for a moment after a refit: wait for it
fmer_contrast_i <- reactive({
  n <- length(values$fmer_contrasts %||% list()); i <- suppressWarnings(as.integer(input$fmer_contrast_sel %||% 1))
  req(n, is.finite(i), i >= 1, i <= n); i
})
fmer_contrast_cur <- reactive({ i <- fmer_contrast_i(); cr <- fmer_contrast_res(); req(length(cr) >= i); cr[[i]] })
fig_contrast <- reactive({
  r <- fmer_contrast_cur(); f <- values$fmer_fit
  dance_fmer_gg_lines(dance_fmer_band_df(r$band, f$grid, r$label), f$time, fmer_gs(), f$time$label,
                      sprintf("Difference (%s)", fmer_nz(values$fmer_settings$units) %||% "outcome units"), r$label, intervals = r$intervals,
                      subtitle = sprintf("IAD %s, max %s at %s", dance_fmer_fmt(r$effect$IAD), dance_fmer_fmt(r$effect$max_abs * r$effect$max_sign),
                                         dance_fmer_time_label(r$effect$max_at, f$time)))
})
output$fmer_contrast_plot <- plotly::renderPlotly(fmer_ly(fig_contrast()))
fig_d <- reactive({
  r <- fmer_contrast_cur(); f <- values$fmer_fit
  validate(need(!is.null(r$d), "Standardized effects need a Gaussian model (and linear terms for the marginal SD)."))
  lab <- c(conditional = "conditional model-implied SD", marginal = "marginal model-implied SD", residual = "residual SD")[[r$d_type]]
  dance_fmer_gg_lines(data.frame(t = f$grid, est = r$d, group = "standardized"), f$time, utils::modifyList(fmer_gs(), list(band = "none")),
                      f$time$label, "Standardized difference", sprintf("Difference / %s (not Cohen's d)", lab))
})
output$fmer_d_plot <- plotly::renderPlotly(fmer_ly(fig_d()))
output$fmer_equiv_note <- renderUI({
  m <- input$fmer_equiv_margin; if (!is.finite(m %||% NA) || m <= 0) return(NULL)
  r <- fmer_contrast_cur(); f <- values$fmer_fit
  if (!identical(f$family$link, "identity")) return(dance_status("Equivalence regions are offered on the identity-link scale only."))
  cn <- values$fmer_contrasts[[fmer_contrast_i()]]
  L <- dance_fmer_X(f, dance_fmer_newdata(f, cn$A)) - dance_fmer_X(f, dance_fmer_newdata(f, cn$B))
  eq <- dance_fmer_equivalence(f, L, m / fmer_unit_scale(f), 1 - f$spec$conf)
  k <- eq$inside; tl <- function(x) dance_fmer_time_label(x, f$time)
  runs <- if (any(k)) { r2 <- rle(k); e <- cumsum(r2$lengths); s <- e - r2$lengths + 1; which(r2$values) } else integer(0)
  txt <- if (length(runs)) paste(vapply(runs, function(j) sprintf("%s to %s", tl(f$grid[s[j]]), tl(f$grid[e[j]])), ""), collapse = "; ") else "nowhere"
  tags$div(class = "alert alert-info", sprintf("The %g%% simultaneous band lies within +/- %s %s: %s.", 100 * eq$level, m, values$fmer_settings$units, txt),
           dance_help("Descriptive inclusion of a (1 - 2 alpha) simultaneous band in the margin; not a formally calibrated functional equivalence test."))
})

fmer_windows <- reactive({
  req(fmer_ok()); dance_fmer_parse_windows(input$fmer_windows, values$fmer_fit$time, input$fmer_windows_source %||% "user-defined")
})
output$fmer_windows_table <- DT::renderDT({
  w <- fmer_windows(); if (is.null(w)) return(fmer_dt(NULL))
  f <- values$fmer_fit; o <- f$outputs; o$contrasts <- fmer_contrast_res()
  fmer_dt(dance_fmer_windows(f, w, o))
})

# ---- RANDOM EFFECTS -----------------------------------------------------------------------------------
output$fmer_participant_ui <- renderUI({
  req(fmer_ok()); ids <- levels(values$fmer_fit$data$.id)
  selectizeInput("fmer_participants", "Participants", ids, selected = utils::head(ids, 3), multiple = TRUE, options = list(maxOptions = 2000))
})
fig_individual <- reactive({
  req(fmer_ok(), input$fmer_participants); f <- values$fmer_fit; d <- f$data; th <- stats::coef(f$model)
  rows <- lapply(input$fmer_participants, function(id) {
    di <- d[as.character(d$.id) == id, , drop = FALSE]; if (!nrow(di)) return(NULL)
    coded <- lapply(stats::setNames(f$code$terms$col, f$code$terms$col), function(cl) di[[cl]][1])
    nd <- dance_fmer_newdata(f, coded = coded)
    for (fc in c(".id", ".curve", ".cluster", ".scenario")) if (fc %in% names(d)) nd[[fc]] <- factor(as.character(di[[fc]][1]), levels = levels(d[[fc]]))
    cond <- f$family$linkinv(drop(dance_fmer_X(f, nd, random = TRUE) %*% th)) * fmer_unit_scale(f)
    pop <- f$family$linkinv(drop(dance_fmer_X(f, nd) %*% th)) * fmer_unit_scale(f)
    list(lines = rbind(data.frame(t = f$grid, est = cond, group = paste(id, "conditional")), data.frame(t = f$grid, est = pop, group = paste(id, "population"))),
         pts = data.frame(t = di$.t, y = di$.y * fmer_unit_scale(f), group = paste(id, "conditional")))
  })
  rows <- Filter(Negate(is.null), rows)
  dance_fmer_gg_lines(do.call(rbind, lapply(rows, `[[`, "lines")), f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label,
                      values$fmer_settings$outcome, "Conditional (subject-specific) and population predictions",
                      points = do.call(rbind, lapply(rows, `[[`, "pts")), ref = NA)
})
output$fmer_individual_plot <- plotly::renderPlotly(fmer_ly(fig_individual()))
fmer_re_dev <- reactive({ req(fmer_ok()); f <- values$fmer_fit
  fac <- dance_fmer_smooth_factor(f, f$model$smooth[[f$re_smooths[1]]])
  ids <- utils::head(levels(f$data[[fac]]), input$fmer_n_curves %||% 30)
  list(fac = fac, M = dance_fmer_re_curves(f, fac, levels = ids)) })
fig_deviation <- reactive({
  r <- fmer_re_dev(); f <- values$fmer_fit; req(r$M)
  df <- data.frame(t = rep(f$grid, nrow(r$M)), est = as.vector(t(r$M)) * fmer_unit_scale(f), group = rep(rownames(r$M), each = length(f$grid)))
  gs <- utils::modifyList(fmer_gs(), list(band = "none", legend = "none", palette = "grey"))
  dance_fmer_gg_lines(df, f$time, gs, f$time$label, "Deviation", sprintf("Predicted %s deviations b_i(t) (shrunken)", dance_fmer_factor_label(r$fac, f$spec)))
})
output$fmer_deviation_plot <- plotly::renderPlotly(fmer_ly(fig_deviation()))
output$fmer_re_dist_plot <- plotly::renderPlotly({
  r <- fmer_re_dev(); f <- values$fmer_fit; w <- dance_fmer_trap(f$grid)
  v <- drop(r$M %*% w) / sum(w) * fmer_unit_scale(f)
  fmer_ly(dance_fmer_gg_dist(v, fmer_gs(), "hist", xlab = "Average deviation over the domain", title = "Distribution of the predicted deviations"))
})
output$fmer_random_note <- renderUI(dance_help(
  "Each participant's curve is the population trajectory plus an estimated deviation that is shrunk towards zero (partial pooling): participants with few or noisy observations are pulled more towards the population. ",
  "These are estimated deviations, not independently observed trajectories. For a non-identity link the conditional curve (random effect included) is not the population average."))

# ---- VARIANCE AND COVARIANCE ---------------------------------------------------------------------------
fmer_recov <- reactive({ req(fmer_ok()); dance_fmer_re_cov(values$fmer_fit) })
output$fmer_comp_select_ui <- renderUI({
  rc <- Filter(function(z) !is.null(z$K), fmer_recov()); req(length(rc))
  selectInput("fmer_comp_sel", "Component", stats::setNames(names(rc), vapply(rc, `[[`, "", "describe")))
})
fmer_dec <- reactive({ req(fmer_ok()); values$fmer_fit$outputs$decomposition })
fig_var <- reactive({
  dec <- fmer_dec(); f <- values$fmer_fit; req(dec)
  sc <- fmer_unit_scale(f)
  df <- do.call(rbind, c(lapply(seq_len(ncol(dec$V)), function(j) data.frame(t = dec$t, est = sqrt(dec$V[, j]) * sc, group = colnames(dec$V)[j])),
                         if (dec$gaussian) list(data.frame(t = dec$t, est = sqrt(dec$residual) * sc, group = "residual"))))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label,
                      sprintf("SD (%s)", fmer_nz(values$fmer_settings$units) %||% "outcome units"), "Model-implied SD by component", ref = NA)
})
output$fmer_var_plot <- plotly::renderPlotly(fmer_ly(fig_var()))
fig_icc <- reactive({
  dec <- fmer_dec(); f <- values$fmer_fit; validate(need(!is.null(dec$icc), "No functional ICC: it needs a Gaussian model with a participant random component."))
  dance_fmer_gg_lines(data.frame(t = dec$t, est = dec$icc, group = "ICC"), f$time, utils::modifyList(fmer_gs(), list(band = "none")),
                      f$time$label, "ICC(t)", "Functional ICC", ref = NA)
})
output$fmer_icc_plot <- plotly::renderPlotly(fmer_ly(fig_icc()))
fmer_cov_mat <- reactive({
  req(input$fmer_comp_sel); f <- values$fmer_fit; z <- fmer_recov()[[input$fmer_comp_sel]]; req(z)
  if (identical(input$fmer_cov_kind, "empirical")) {
    e <- dance_fmer_re_empirical(f, z$label)
    validate(need(!is.null(e), "An empirical covariance of predicted curves is available for functional random effects only."))
    list(K = e$K, label = "empirical covariance of the predicted (shrunken) curves")
  } else list(K = z$K, label = "model-implied covariance")
})
fig_cov <- reactive({ m <- fmer_cov_mat(); f <- values$fmer_fit; sc <- fmer_unit_scale(f)^2
  dance_fmer_gg_heat(m$K * sc, f$grid, f$grid, fmer_gs(), FALSE, f$time, f$time, "t", "s", if (grepl("empirical", m$label)) "Covariance (empirical)" else "Covariance (model-implied)", "squared units") })
fig_cor <- reactive({ m <- fmer_cov_mat(); f <- values$fmer_fit
  dance_fmer_gg_heat(dance_fmer_cor(m$K), f$grid, f$grid, fmer_gs(), TRUE, f$time, f$time, "t", "s", "Correlation (-1 to 1)", "r") })
output$fmer_cov_heat <- plotly::renderPlotly(fmer_ly(fig_cov()))
output$fmer_cor_heat <- plotly::renderPlotly(fmer_ly(fig_cor()))
fig_dec <- reactive({
  dec <- fmer_dec(); f <- values$fmer_fit; req(dec)
  df <- do.call(rbind, c(lapply(seq_len(ncol(dec$V)), function(j) data.frame(t = dec$t, v = dec$V[, j], group = colnames(dec$V)[j])),
                         if (dec$gaussian) list(data.frame(t = dec$t, v = dec$residual, group = "residual"))))
  rel <- identical(input$fmer_dec_rel, "rel")
  dance_fmer_gg_stack(df, f$time, fmer_gs(), f$time$label, if (rel) "Share of the conditional variance" else "Variance",
                      sprintf("Variance decomposition (%s)", dec$scale), relative = rel)
})
output$fmer_dec_plot <- plotly::renderPlotly(fmer_ly(fig_dec()))
fmer_var_table <- reactive({
  dec <- fmer_dec(); f <- values$fmer_fit; req(dec); rc <- fmer_recov(); tl <- function(x) dance_fmer_time_label(x, f$time)
  sc <- fmer_unit_scale(f)^2
  out <- do.call(rbind, lapply(seq_len(ncol(dec$V)), function(j) data.frame(component = colnames(dec$V)[j],
    parameters = { z <- rc[[j]]; if (!is.null(z$sd)) sprintf("SD %.4g", z$sd * sqrt(sc)) else sprintf("random-function covariance from %d coefficients", ncol(z$G %||% matrix(0, 0, 0))) },
    mean_variance = dec$integrated[j] * sc, share_of_integrated = if (dec$gaussian) dec$integrated_share[j] else NA,
    max_at = tl(dec$t[which.max(dec$V[, j])]), min_at = tl(dec$t[which.min(dec$V[, j])]), stringsAsFactors = FALSE)))
  if (dec$gaussian) out <- rbind(out, data.frame(component = "residual", parameters = sprintf("SD %.4g", sqrt(dec$residual * sc)),
                                                 mean_variance = dec$residual * sc, share_of_integrated = utils::tail(dec$integrated_share, 1),
                                                 max_at = "constant", min_at = "constant"))
  out
})
output$fmer_var_table <- DT::renderDT(fmer_dt(fmer_var_table()))
output$fmer_var_windows <- DT::renderDT({ w <- fmer_windows(); dec <- fmer_dec(); if (is.null(w) || is.null(dec)) return(fmer_dt(NULL))
  fmer_dt(dance_fmer_window_variance(dec, w)) })
output$fmer_var_note <- renderUI({
  dec <- fmer_dec(); req(dec)
  dance_help(tags$p("Model-implied variance and covariance come from the estimated random-effect covariance (K(s,t) = B(s)'GB(t)); the empirical option shows the covariance of the predicted, shrunken curves, which is smaller. Covariance is in squared outcome units; correlation runs from -1 to 1 and is masked where the variance is near zero."),
             tags$p(sprintf("Scale: %s. %s", dec$scale, dec$icc_definition %||% "No ICC is reported for this model.")),
             tags$p("'Share of integrated' is the ratio of integrated variances; the window table also gives the average of the time-varying ICC. These differ, and both are labelled."),
             tags$p("Factor-smooth random functions impose a spline-structured covariance (variance can rise near the ends of the domain); FPC-basis random functions are the flexible alternative when curves share their sampling times."))
})

# ---- RESIDUAL FPCA ----------------------------------------------------------------------------------------
output$fmer_fpca_comp_ui <- renderUI({
  req(fmer_ok()); f <- values$fmer_fit; if (!length(f$re_smooths)) return(NULL)
  facs <- unique(vapply(f$model$smooth[f$re_smooths], function(s) dance_fmer_smooth_factor(f, s), ""))
  selectInput("fmer_fpca_comp", "Random factor", stats::setNames(facs, vapply(facs, dance_fmer_factor_label, "", spec = f$spec)))
})
output$fmer_fpca_color_ui <- renderUI({ req(fmer_ok()); selectInput("fmer_fpca_color", "Colour scores by", c("(none)" = "", names(values$fmer_fit$code$coding))) })
fmer_fpca <- reactive({ req(fmer_ok()); dance_fmer_fpca(values$fmer_fit, input$fmer_fpca_target %||% "model", input$fmer_fpca_comp, input$fmer_fpca_n %||% 4) })
fmer_fpca_uncond <- reactive({ req(fmer_ok()); dance_fmer_fpca(values$fmer_fit, "unconditional", n_comp = input$fmer_fpca_n %||% 4) })
output$fmer_fpca_note <- renderUI({
  fp <- fmer_fpca()
  if (!isTRUE(fp$ok)) return(tags$div(class = "alert alert-warning", fp$message))
  dance_status(paste(dance_fmer_fpca_text(fp, values$fmer_fit), fp$score_note))
})
fig_scree <- reactive({
  fp <- fmer_fpca(); req(isTRUE(fp$ok)); un <- fmer_fpca_uncond()
  df <- data.frame(label = paste0("PC", seq_along(fp$share)), value = fp$share, group = "this target")
  if (isTRUE(un$ok) && fp$target != "unconditional") df <- rbind(df, data.frame(label = paste0("PC", seq_along(un$share)), value = un$share, group = "unconditional"))
  dance_fmer_gg_bar(df, fmer_gs(), "", "Share of functional variance", "Scree (bars) by target", horizontal = FALSE)
})
output$fmer_scree_plot <- plotly::renderPlotly(fmer_ly(fig_scree()))
fig_eigfun <- reactive({
  fp <- fmer_fpca(); req(isTRUE(fp$ok)); f <- values$fmer_fit
  df <- do.call(rbind, lapply(seq_len(ncol(fp$functions)), function(k) data.frame(t = fp$t, est = fp$functions[, k],
           group = sprintf("PC%d (%s%%)", k, dance_fmer_fmt(100 * fp$share[k], 1)))))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label, "Eigenfunction", "Eigenfunctions (sign arbitrary)")
})
output$fmer_eigfun_plot <- plotly::renderPlotly(fmer_ly(fig_eigfun()))
fig_pm <- reactive({
  fp <- fmer_fpca(); req(isTRUE(fp$ok)); f <- values$fmer_fit; cc <- input$fmer_fpca_c %||% 2
  mu <- stats::approx(f$grid, f$outputs$at_means$est, xout = fp$t, rule = 2)$y
  sc <- fmer_unit_scale(f)
  df <- do.call(rbind, lapply(seq_len(min(3, ncol(fp$functions))), function(k) {
    a <- cc * sqrt(fp$values[k]) * fp$functions[, k] * sc
    rbind(data.frame(t = fp$t, est = mu, group = "mean", pc = sprintf("PC%d", k)),
          data.frame(t = fp$t, est = mu + a, group = "+ c sqrt(lambda) phi", pc = sprintf("PC%d", k)),
          data.frame(t = fp$t, est = mu - a, group = "- c sqrt(lambda) phi", pc = sprintf("PC%d", k)))
  }))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label, values$fmer_settings$outcome,
                      sprintf("Mean plus / minus %g sqrt(lambda) x eigenfunction", cc), facet = "pc", ref = NA)
})
output$fmer_pm_plot <- plotly::renderPlotly(fmer_ly(fig_pm()))
fmer_score_frame <- reactive({
  fp <- fmer_fpca(); req(isTRUE(fp$ok), !is.null(fp$scores)); f <- values$fmer_fit
  key <- if (all(rownames(fp$scores) %in% levels(f$data$.curve))) ".curve" else ".id"
  first <- f$data[!duplicated(f$data[[key]]), , drop = FALSE]
  g <- fmer_nz(input$fmer_fpca_color)
  data.frame(x = fp$scores[, 1], y = if (ncol(fp$scores) > 1) fp$scores[, 2] else 0,
             group = if (is.null(g)) "score" else as.character(first[[g]][match(rownames(fp$scores), as.character(first[[key]]))]))
})
output$fmer_score_scatter <- plotly::renderPlotly({ s <- fmer_score_frame()
  fmer_ly(dance_fmer_gg_scatter(s, fmer_gs(), "PC1 score", "PC2 score", "Component scores")) })
output$fmer_score_box <- plotly::renderPlotly({ s <- fmer_score_frame()
  fmer_ly(dance_fmer_gg_dist(s$x, fmer_gs(), if (length(unique(s$group)) > 1) "box" else "hist", if (length(unique(s$group)) > 1) s$group else NULL, "PC1 score", "PC1 scores")) })
output$fmer_score_assoc <- DT::renderDT({
  fp <- fmer_fpca(); req(isTRUE(fp$ok), !is.null(fp$scores)); f <- values$fmer_fit
  pr <- names(f$code$coding); if (!length(pr)) return(fmer_dt(NULL))
  fmer_dt(dance_fmer_score_assoc(f, fp$scores[, seq_len(min(3, ncol(fp$scores))), drop = FALSE], pr))
})

# What to do first, shown until a model is fitted (and after a refusal).
fmer_getting_started <- function() tags$div(style = "background:#f7f6fc;border:1px solid #e4e1f0;border-radius:10px;padding:12px 16px",
  tags$h4("How to start"),
  tags$ol(
    tags$li(tags$b("Data: "), "keep 'Curves chosen at Data Import' (the ratings you selected there, one row per participant)."),
    tags$li(tags$b("Functional index: "), "'Clock time' when your columns are clock times (e.g. 08:00 ... 07:00), else 'Elapsed time'."),
    tags$li(tags$b("Outcome name and units: "), "only used in the text (e.g. 'sleepiness', 'points')."),
    tags$li(tags$b("Predictors: "), "the participant characteristics you want to relate to the trajectory (e.g. AGE_CAT, SEX, ESS_CAT5). ",
            "For each, say whether it is categorical (and which category is the reference) or continuous."),
    tags$li(tags$b("Random effects: "), "keep the default (a functional random intercept per participant). ",
            "The other structures are for designs where each participant has several curves (scenarios, days) or participants are grouped in clusters."),
    tags$li("Press ", tags$b("Fit the model"), ". The results appear in the sections above; 'Functional fixed effects' shows each predictor's coefficient function and its tests.")),
  tags$p(style = "color:#555;font-size:12px", "Settings the data cannot support are refused with the reason; the model is never silently replaced by a different one."))
