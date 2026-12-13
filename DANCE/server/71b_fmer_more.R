# ==============================================================================
# server/71b_fmer_more.R -- FMER: psychometric validation, hybrid views,
# diagnostics, model comparison, scientific reporting, methodological
# information and export (ui/69_fmer.R)
# ==============================================================================

# ---- PSYCHOMETRIC VALIDATION ----------------------------------------------------------------
output$fmer_items_ui <- renderUI({
  req(fmer_ok())
  cand <- if (identical(values$fmer_settings$data$source, "table")) names(values$raw_df) else names(values$covariates %||% data.frame())
  num <- cand[vapply(cand, function(v) is.numeric(fmer_raw_column(v)), logical(1))]
  selectizeInput("fmer_item_vars", "Items", num, multiple = TRUE)
})
output$fmer_item_reverse_ui <- renderUI(selectizeInput("fmer_item_reverse", "Reverse-coded items", input$fmer_item_vars %||% character(0), multiple = TRUE))
fmer_parse_pairs <- function(txt) {
  l <- trimws(strsplit(txt %||% "", "\n")[[1]]); l <- l[grepl("=", l)]
  if (!length(l)) return(NULL)
  stats::setNames(trimws(sub("^[^=]*=", "", l)), trimws(sub("=.*$", "", l)))
}
observeEvent(input$fmer_items_run, {
  req(fmer_ok(), length(input$fmer_item_vars))
  st <- values$fmer_settings; items <- input$fmer_item_vars
  rev <- lapply(stats::setNames(input$fmer_item_reverse %||% character(0), input$fmer_item_reverse %||% character(0)),
                function(i) c(input$fmer_item_min %||% 1, input$fmer_item_max %||% 5))
  ds <- st$data; ds$predictors_raw <- unique(c(ds$predictors_raw, items))
  base <- if (isTRUE(input$fmer_item_adjust)) Filter(function(p) !p$name %in% items, st$predictors) else list()
  res <- withProgress(message = "Item analyses", value = 0, {
    d <- tryCatch(fmer_build_long(ds), error = function(e) e)
    if (inherits(d, "error")) list(ok = FALSE, message = conditionMessage(d)) else
      tryCatch(dance_fmer_items(d, items, st$spec, base, input$fmer_item_type %||% "numeric", input$fmer_item_mode %||% "separate",
                                rev, progress = function(fr, det) setProgress(fr, detail = det)),
               error = function(e) list(ok = FALSE, message = conditionMessage(e)))
  })
  res$settings <- list(items = items, reverse = rev, base = base, item_type = input$fmer_item_type, mode = input$fmer_item_mode,
                       data = ds, labels = fmer_parse_pairs(input$fmer_item_labels), dims = fmer_parse_pairs(input$fmer_item_dims))
  values$fmer_items <- res
  if (!isTRUE(res$ok)) showNotification(res$message, type = "error", duration = 10)
})
fmer_items_ok <- function() isTRUE(values$fmer_items$ok)
output$fmer_items_note <- renderUI({
  it <- values$fmer_items; if (is.null(it)) return(NULL)
  if (!isTRUE(it$ok)) return(tags$div(class = "alert alert-danger", it$message))
  tagList(if (length(it$notes)) tags$div(class = "alert alert-warning", tags$ul(lapply(it$notes, tags$li))),
          dance_status(paste(dance_fmer_items_text(it), collapse = " ")))
})
fmer_item_table <- reactive({
  req(fmer_items_ok()); it <- values$fmer_items; tab <- it$table; st <- it$settings
  tab$wording <- unname(st$labels[tab$item] %||% NA); tab$dimension <- unname(st$dims[tab$item] %||% NA)
  tab$model <- sprintf("%s; %s; adjusted for %s", it$mode, it$item_type,
                       if (length(st$base)) paste(vapply(st$base, `[[`, "", "name"), collapse = ", ") else "nothing")
  tm <- fmer_template_res()
  if (!is.null(tm)) { best <- vapply(tab$item, function(i) { s <- tm[[i]]$similarity; s <- s[is.finite(s$cosine), ]; sprintf("%s (cosine %.2f)", s$template[which.max(abs(s$cosine))], s$cosine[which.max(abs(s$cosine))]) }, "")
                      tab$best_template <- best }
  tab[, c("item", intersect(c("wording", "dimension"), names(tab)), setdiff(names(tab), c("item", "wording", "dimension")))]
})
output$fmer_items_table <- DT::renderDT(fmer_dt(fmer_item_table()))
output$fmer_items_freq <- DT::renderDT({ req(fmer_items_ok()); fmer_dt(values$fmer_items$frequencies) })
output$fmer_item_select_ui <- renderUI({ req(fmer_items_ok()); selectInput("fmer_item_sel", "Item", names(values$fmer_items$items)) })
fig_item_heat <- reactive({
  req(fmer_items_ok()); it <- values$fmer_items
  mm <- dance_fmer_item_matrix(it, input$fmer_heat_scale %||% "standardized")
  ord <- dance_fmer_item_order(it, input$fmer_heat_order %||% "questionnaire", it$settings$dims)
  i <- match(ord, rownames(mm$M))
  dance_fmer_gg_heat(mm$M[i, , drop = FALSE], mm$t, ord, fmer_gs(), TRUE, it$time, NULL, it$time$label, "",
                     sprintf("Functional item signatures (%s)", c(standardized = "per SD / highest vs lowest category", original = "per coded unit", shape = "shape only: magnitudes not comparable")[[mm$scale]]),
                     "effect", mask = if (isTRUE(input$fmer_heat_mask)) mm$sig[i, , drop = FALSE] else NULL, discrete_y = TRUE)
})
output$fmer_item_heat <- plotly::renderPlotly(fmer_ly(fig_item_heat()))
fig_item_sig <- reactive({
  req(fmer_items_ok(), input$fmer_item_sel); it <- values$fmer_items; r <- it$items[[input$fmer_item_sel]]
  dance_fmer_gg_lines(dance_fmer_band_df(r$curve_std, it$grid, r$contrast), it$time, fmer_gs(), it$time$label, "Coefficient",
                      sprintf("Functional item signature: %s", r$contrast), intervals = r$intervals)
})
output$fmer_item_sig_plot <- plotly::renderPlotly(fmer_ly(fig_item_sig()))
fig_item_cat <- reactive({
  req(fmer_items_ok(), input$fmer_item_sel); it <- values$fmer_items; r <- it$items[[input$fmer_item_sel]]
  df <- data.frame(t = r$trajectories$t, est = r$trajectories$est, group = r$trajectories$category)
  dance_fmer_gg_lines(df, it$time, utils::modifyList(fmer_gs(), list(band = "none")), it$time$label, "Predicted", "Trajectories by response", ref = NA)
})
output$fmer_item_cat_plot <- plotly::renderPlotly(fmer_ly(fig_item_cat()))
fig_item_facets <- reactive({
  req(fmer_items_ok()); it <- values$fmer_items
  df <- do.call(rbind, lapply(it$items, function(r) cbind(dance_fmer_band_df(r$curve_std, it$grid, "signature"), item = r$item)))
  dance_fmer_gg_lines(df, it$time, fmer_gs(), it$time$label, "Coefficient", "Functional item signatures", facet = "item")
})
output$fmer_item_facets <- renderPlot(fig_item_facets())
fmer_item_mat <- reactive({ req(fmer_items_ok()); dance_fmer_item_matrix(values$fmer_items, "standardized") })
fig_sim <- reactive({
  mm <- fmer_item_mat(); req(nrow(mm$M) > 1); met <- input$fmer_sim_metric %||% "fcor"
  S <- dance_fmer_similarity(mm$M, mm$t, met)
  dance_fmer_gg_heat(S, seq_len(ncol(S)), rownames(S), fmer_gs(), met %in% c("fcor", "cosine"), NULL, NULL, "", "",
                     sprintf("Signature %s", c(fcor = "functional correlation (shape)", cosine = "cosine similarity (offset kept)",
                                               euclid = "integrated distance (magnitude)", shape = "shape-normalized distance")[[met]]), met, discrete_y = TRUE) +
    ggplot2::scale_x_continuous(breaks = seq_len(ncol(S)), labels = colnames(S)) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
})
output$fmer_sim_heat <- plotly::renderPlotly(fmer_ly(fig_sim()))
fmer_clusters <- reactive({ mm <- fmer_item_mat(); req(nrow(mm$M) > 2)
  dance_fmer_item_clusters(mm$M, mm$t, if ((input$fmer_sim_metric %||% "fcor") %in% c("euclid", "shape")) input$fmer_sim_metric else "shape", input$fmer_item_k %||% 2) })
fig_dendro <- reactive({ cl <- fmer_clusters(); dance_fmer_gg_dendro(cl$hclust, fmer_gs(), "Clustering of signatures (not latent factors)", cl$cluster) })
output$fmer_dendro <- renderPlot(fig_dendro())
fig_cluster_means <- reactive({ cl <- fmer_clusters(); mm <- fmer_item_mat()
  df <- do.call(rbind, lapply(seq_len(nrow(cl$means)), function(g) data.frame(t = mm$t, est = cl$means[g, ], group = sprintf("cluster %d (%d items)", g, sum(cl$cluster == g)))))
  dance_fmer_gg_lines(df, values$fmer_items$time, utils::modifyList(fmer_gs(), list(band = "none")), values$fmer_items$time$label, "Mean signature", "Cluster-average signatures") })
output$fmer_cluster_means <- plotly::renderPlotly(fmer_ly(fig_cluster_means()))
fmer_templates <- reactive({
  req(fmer_items_ok()); it <- values$fmer_items; b <- it$base
  mu <- drop(dance_fmer_X(b, dance_fmer_newdata(b)) %*% stats::coef(b$model))
  user <- fmer_parse_pairs(input$fmer_tpl_user)
  wins <- if (isTRUE(input$fmer_tpl_windows)) dance_fmer_parse_windows(input$fmer_windows, it$time) else NULL
  dance_fmer_templates(it$grid, mu, period = input$fmer_tpl_period %||% 24, phase_delta = input$fmer_tpl_delta %||% 0,
                       tau = if (is.finite(input$fmer_tpl_tau %||% NA)) input$fmer_tpl_tau else NULL, windows = wins,
                       user = as.list(user), which = input$fmer_templates %||% character(0))
})
fmer_template_res <- reactive({
  if (!fmer_items_ok()) return(NULL); tm <- fmer_templates(); if (!length(tm)) return(NULL)
  it <- values$fmer_items
  lapply(it$items, function(r) dance_fmer_template_match(r$curve_std$est, it$grid, tm))
})
output$fmer_tpl_table <- DT::renderDT({
  tr <- fmer_template_res(); if (is.null(tr)) return(fmer_dt(NULL))
  fmer_dt(do.call(rbind, lapply(names(tr), function(i) cbind(item = i, tr[[i]]$similarity, projection_r2 = tr[[i]]$r2_projection))))
})
output$fmer_tpl_note <- renderUI({
  tr <- fmer_template_res(); if (is.null(tr)) return(NULL)
  dance_help(if (isTRUE(tr[[1]]$nonorthogonal)) "The selected templates are correlated (|cosine| > .3): projection coefficients are not independent contributions. " else "",
             "Template labels describe shapes, not mechanisms: a match with the amplitude or phase template does not show that an item measures amplitude or phase regulation, or that it measures that construct exclusively.")
})
fig_item_r2 <- reactive({ req(fmer_items_ok()); tab <- values$fmer_items$table
  dance_fmer_gg_bar(data.frame(label = tab$item[order(tab$incremental_r2)], value = sort(tab$incremental_r2)), fmer_gs(), "", "Incremental integrated R-squared", "Incremental explained variance by item", signed = TRUE) })
output$fmer_item_r2_plot <- plotly::renderPlotly(fmer_ly(fig_item_r2()))
fig_item_diff <- reactive({
  req(fmer_items_ok()); it <- values$fmer_items
  sdt <- if (!is.null(it$base$outputs) && !is.null(it$base$outputs$decomposition)) sqrt(it$base$outputs$decomposition$total) else NULL
  df <- do.call(rbind, lapply(it$items, function(r) data.frame(t = it$grid, est = dance_fmer_item_differentiation(r, sdt), group = r$item)))
  dance_fmer_gg_lines(df, it$time, utils::modifyList(fmer_gs(), list(band = "none")), it$time$label,
                      if (is.null(sdt)) "Separation (outcome units)" else "Separation / model-implied SD", "Functional differentiation (exploratory; not IRT discrimination)", ref = NA)
})
output$fmer_item_diff_plot <- plotly::renderPlotly(fmer_ly(fig_item_diff()))

# ---- HYBRID ------------------------------------------------------------------------------------------
fmer_hyb_comp <- reactive({ req(fmer_ok()); f <- values$fmer_fit; req(!is.null(f$hybrid)); dance_fmer_hybrid_components(f) })
fmer_hyb_dep <- reactive({ req(fmer_ok()); f <- values$fmer_fit; req(!is.null(f$hybrid)); dance_fmer_hybrid_departures(f) })
output$fmer_hybrid_note <- renderUI({
  req(fmer_ok()); f <- values$fmer_fit
  if (!is.null(f$two_stage)) return(tags$div(class = "alert alert-warning", sprintf("Two-stage hybrid (%s): exploratory; the first-stage parametric uncertainty is not propagated. The fixed-effect and variance sections describe the second-stage functional model.", f$two_stage)))
  comp <- fmer_hyb_comp(); dep <- fmer_hyb_dep()
  tagList(tags$p(paste(dance_fmer_hybrid_text(f, comp, dep, values$fmer_insample), collapse = " ")),
          if (!is.null(f$hspec$tau_profile)) dance_status(sprintf("Saturation time constant profiled by maximum likelihood on the parametric model with a participant random intercept: %s h, then held fixed.", dance_fmer_fmt(f$hspec$tau))),
          dance_help(sprintf("Orthogonalization: the correction basis keeps %s of its columns after projection off the parametric design (numerical rank check). The correction is what the parametric trajectory cannot represent on these data; it does not make a jointly estimated nonlinear parameter identifiable.",
                             paste(sprintf("%s: %d", names(f$rank), f$rank), collapse = ", "))))
})
output$fmer_harm_table <- DT::renderDT({ comp <- fmer_hyb_comp(); h <- comp$harmonics; if (is.null(h)) return(fmer_dt(NULL))
  f <- values$fmer_fit; h$acrophase_label <- if (isTRUE(f$time$clock)) dance_clock_label(h$acrophase, 24, show_day = FALSE) else sprintf("%.2f h", h$acrophase)
  fmer_dt(h) })
fig_hyb_decomp <- reactive({
  comp <- fmer_hyb_comp(); f <- values$fmer_fit; th <- stats::coef(f$model); sc <- fmer_unit_scale(f)
  X <- dance_fmer_X(f, dance_fmer_newdata(f)); cn <- names(th)
  part <- function(ix) drop(X[, ix, drop = FALSE] %*% th[ix]) * sc
  rows <- list(data.frame(t = f$grid, est = part(c(1, grep("^\\.h_trend", cn))[!grepl("_x_", cn[c(1, grep("^\\.h_trend", cn))])]), group = "midline + trend"))
  for (k in seq_len(f$hybrid$hs$n_harmonics)) {
    ix <- which(cn %in% c(paste0(".h_c", k), paste0(".h_s", k)))
    rows[[length(rows) + 1]] <- data.frame(t = f$grid, est = part(ix), group = sprintf("harmonic %d", k))
  }
  if (length(f$hybrid$index$correction)) rows[[length(rows) + 1]] <- data.frame(t = f$grid, est = part(f$hybrid$index$correction), group = "functional correction")
  rows[[length(rows) + 1]] <- data.frame(t = f$grid, est = comp$bands$combined$est * sc, group = "combined")
  dance_fmer_gg_lines(do.call(rbind, rows), f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label,
                      values$fmer_settings$outcome, "Decomposition of the hybrid trajectory (reference predictor values)", ref = NA)
})
output$fmer_hybrid_decomp <- plotly::renderPlotly(fmer_ly(fig_hyb_decomp()))
fig_hyb_combined <- reactive({
  comp <- fmer_hyb_comp(); f <- values$fmer_fit; d <- f$data
  obs <- stats::aggregate(list(y = d$.y * fmer_unit_scale(f)), list(t = d$.t), mean)
  dance_fmer_gg_lines(rbind(dance_fmer_band_df(comp$bands$parametric, f$grid, "parametric", fmer_unit_scale(f)),
                            dance_fmer_band_df(comp$bands$combined, f$grid, "combined (hybrid)", fmer_unit_scale(f))), f$time, fmer_gs(),
                      f$time$label, values$fmer_settings$outcome, "Parametric and combined trajectories", ref = NA,
                      points = data.frame(t = obs$t, y = obs$y, group = "observed mean"))
})
output$fmer_hybrid_combined <- plotly::renderPlotly(fmer_ly(fig_hyb_combined()))
fig_hyb_corr <- reactive({
  comp <- fmer_hyb_comp(); f <- values$fmer_fit; b <- comp$bands$correction
  validate(need(!is.null(b), "No overall functional correction in this model."))
  dance_fmer_gg_lines(dance_fmer_band_df(b, f$grid, "correction", fmer_unit_scale(f)), f$time, fmer_gs(), f$time$label, "Correction",
                      "Functional correction to the parametric trajectory", intervals = dance_fmer_intervals(f$grid, b$est, b$slo, b$shi))
})
output$fmer_hybrid_correction <- plotly::renderPlotly(fmer_ly(fig_hyb_corr()))
output$fmer_dep_select_ui <- renderUI({ dep <- fmer_hyb_dep(); if (!length(dep)) return(NULL); selectInput("fmer_dep_sel", "Predictor departure", names(dep)) })
fig_hyb_dep <- reactive({
  dep <- fmer_hyb_dep(); req(length(dep)); f <- values$fmer_fit; r <- dep[[input$fmer_dep_sel %||% names(dep)[1]]]
  df <- do.call(rbind, lapply(names(r$bands), function(nm) dance_fmer_band_df(r$bands[[nm]], f$grid, nm, fmer_unit_scale(f))))
  dance_fmer_gg_lines(df, f$time, fmer_gs(), f$time$label, "Coefficient", sprintf("%s: parametric representation and functional departure", input$fmer_dep_sel %||% ""),
                      intervals = r$intervals)
})
output$fmer_hybrid_departure <- plotly::renderPlotly(fmer_ly(fig_hyb_dep()))

# ---- DIAGNOSTICS ---------------------------------------------------------------------------------------
fmer_resid <- reactive({ req(fmer_ok()); f <- values$fmer_fit
  list(cond = dance_fmer_residuals(f, TRUE), pop = dance_fmer_residuals(f, FALSE), fitted = dance_fmer_fitted(f, "response")) })
output$fmer_warnings_ui <- renderUI({ req(fmer_ok()); w <- values$fmer_fit$warnings
  if (!length(w)) return(dance_status("No warnings from the checks or the engine.")); tags$div(class = "alert alert-warning", tags$ul(lapply(w, tags$li))) })
fig_diag_fitted <- reactive({ r <- fmer_resid(); f <- values$fmer_fit; sc <- fmer_unit_scale(f)
  dance_fmer_gg_scatter(data.frame(x = r$fitted$conditional * sc, y = f$data$.y * sc), fmer_gs(), "Fitted (conditional)", "Observed", "Observed vs fitted", identity = TRUE) })
output$fmer_diag_fitted <- plotly::renderPlotly(fmer_ly(fig_diag_fitted()))
fig_diag_resid <- reactive({ r <- fmer_resid()
  df <- rbind(data.frame(x = r$fitted$conditional, y = r$cond$r, group = "conditional"), data.frame(x = r$fitted$population, y = r$pop$r, group = "population"))
  dance_fmer_gg_scatter(df, fmer_gs(), "Fitted", r$cond$type, "Residuals vs fitted", smooth = FALSE, hline = 0) })
output$fmer_diag_resid <- plotly::renderPlotly(fmer_ly(fig_diag_resid()))
fig_diag_qq <- reactive({ r <- fmer_resid(); dance_fmer_gg_dist(r$cond$r, fmer_gs(), "qq", title = sprintf("Q-Q plot (%s)", r$cond$type)) })
output$fmer_diag_qq <- renderPlot(fig_diag_qq())
fig_diag_index <- reactive({ r <- fmer_resid(); f <- values$fmer_fit
  ag <- stats::aggregate(list(m = r$cond$r), list(t = f$data$.t), mean); sdv <- stats::aggregate(list(s = r$cond$r), list(t = f$data$.t), stats::sd)
  df <- data.frame(t = ag$t, est = ag$m, plo = ag$m - sdv$s, phi = ag$m + sdv$s, slo = ag$m - sdv$s, shi = ag$m + sdv$s, group = "mean residual +/- SD")
  dance_fmer_gg_lines(df, f$time, fmer_gs(), f$time$label, "Residual", "Residuals across the index") })
output$fmer_diag_index <- plotly::renderPlotly(fmer_ly(fig_diag_index()))
fig_diag_acf <- reactive({ req(fmer_ok()); a <- dance_fmer_residual_acf(values$fmer_fit, 8)
  dance_fmer_gg_bar(data.frame(label = paste("lag", seq_along(a)), value = a), fmer_gs(), "", "Correlation", "Residual correlation by lag (within curves)", horizontal = FALSE, signed = TRUE) })
output$fmer_diag_acf <- plotly::renderPlotly(fmer_ly(fig_diag_acf()))
fmer_resmat <- reactive({ req(fmer_ok()); dance_fmer_residual_matrix(values$fmer_fit, TRUE) })
fig_diag_rescurves <- reactive({ rm <- fmer_resmat(); validate(need(!is.null(rm), "Residual curves need curves that share their sampling times.")); f <- values$fmer_fit
  n <- min(nrow(rm$M), input$fmer_n_curves %||% 30)
  df <- data.frame(t = rep(rm$t, n), est = as.vector(t(rm$M[seq_len(n), , drop = FALSE])), group = rep(rownames(rm$M)[seq_len(n)], each = length(rm$t)))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none", legend = "none", palette = "grey")), f$time$label, "Residual", "Residual curves (conditional)") })
output$fmer_diag_rescurves <- plotly::renderPlotly(fmer_ly(fig_diag_rescurves()))
fig_diag_rescor <- reactive({ rm <- fmer_resmat(); validate(need(!is.null(rm), "Needs a common grid.")); f <- values$fmer_fit
  R <- suppressWarnings(stats::cor(rm$M, use = "pairwise.complete.obs"))
  dance_fmer_gg_heat(R, rm$t, rm$t, fmer_gs(), TRUE, f$time, f$time, "t", "s", "Residual correlation (conditional)", "r") })
output$fmer_diag_rescor <- plotly::renderPlotly(fmer_ly(fig_diag_rescor()))
fig_diag_prmse <- reactive({ r <- fmer_resid(); f <- values$fmer_fit
  pr <- tapply(r$cond$r^2, f$data$.id, function(z) sqrt(mean(z)))
  dance_fmer_gg_dist(as.numeric(pr), fmer_gs(), "hist", xlab = "Participant RMSE (conditional)", title = "Participant-level fit") })
output$fmer_diag_prmse <- plotly::renderPlotly(fmer_ly(fig_diag_prmse()))
output$fmer_diag_pred_ui <- renderUI({ req(fmer_ok()); selectInput("fmer_diag_pred", "Residuals by predictor", names(values$fmer_fit$code$coding)) })
output$fmer_diag_bypred <- plotly::renderPlotly({
  req(input$fmer_diag_pred); r <- fmer_resid(); f <- values$fmer_fit; x <- f$data[[input$fmer_diag_pred]]
  p <- if (is.numeric(x) && length(unique(x)) > 7) dance_fmer_gg_scatter(data.frame(x = x, y = r$cond$r), fmer_gs(), input$fmer_diag_pred, "Residual", hline = 0)
       else dance_fmer_gg_dist(r$cond$r, fmer_gs(), "box", x, "Residual")
  fmer_ly(p)
})
output$fmer_smooth_table <- DT::renderDT({ req(fmer_ok()); fmer_dt(values$fmer_fit$outputs$smooths) })
output$fmer_concurvity_table <- DT::renderDT({ req(fmer_ok()); fmer_dt(dance_fmer_concurvity(values$fmer_fit)) })
fmer_rebuild_long <- function() fmer_build_long(values$fmer_settings$data)
observeEvent(input$fmer_sens_run, {
  req(fmer_ok()); st <- values$fmer_settings
  values$fmer_sens <- withProgress(message = "Sensitivity refits", value = 0.3, tryCatch(
    dance_fmer_sensitivity(fmer_rebuild_long(), values$fmer_fit, st$predictors, st$interactions, input$fmer_sens_variants),
    error = function(e) data.frame(variant = "error", description = conditionMessage(e))))
})
output$fmer_sens_table <- DT::renderDT(fmer_dt(values$fmer_sens))
observeEvent(input$fmer_infl_run, {
  req(fmer_ok()); st <- values$fmer_settings
  values$fmer_infl <- withProgress(message = "Leave-one-participant-out", value = 0, tryCatch(
    dance_fmer_influence(fmer_rebuild_long(), values$fmer_fit, st$predictors, st$interactions, input$fmer_infl_max %||% 50,
                         progress = function(fr, det) setProgress(fr, detail = det)), error = function(e) NULL))
})
fig_infl <- reactive({ inf <- values$fmer_infl; req(inf)
  dance_fmer_gg_scatter(data.frame(x = as.integer(factor(inf$participant)), y = inf$influence, group = inf$coefficient), fmer_gs(),
                        "Participant", "Mean (change / SE)^2", "Leave-one-participant-out influence (nobody is excluded on it)") })
output$fmer_infl_plot <- plotly::renderPlotly(fmer_ly(fig_infl()))
observeEvent(input$fmer_boot_run, {
  req(fmer_ok()); st <- values$fmer_settings; f <- values$fmer_fit
  cols <- names(f$outputs$coef); req(length(cols))
  sp <- st$spec; sp$n_sim <- 200L
  values$fmer_boot <- withProgress(message = "Participant bootstrap", value = 0, tryCatch(
    dance_fmer_bootstrap(fmer_rebuild_long(), function(db) dance_fmer_fit(db, sp, st$predictors, st$interactions),
                         function(g) lapply(stats::setNames(cols, cols), function(cl) drop(dance_fmer_coef_L(g, cl, t = f$grid) %*% stats::coef(g$model))),
                         B = input$fmer_boot_B %||% 200, seed = st$spec$seed, level = st$spec$conf, progress = function(fr, det) setProgress(fr, detail = det)),
    error = function(e) list(ok = FALSE, message = conditionMessage(e))))
})
output$fmer_boot_note <- renderUI({ b <- values$fmer_boot; if (is.null(b)) return(NULL)
  if (!isTRUE(b$ok)) return(tags$div(class = "alert alert-danger", b$message)); dance_status(sprintf("%d of %d replicates. %s", b$succeeded, b$B, b$note)) })
fig_boot <- reactive({
  b <- values$fmer_boot; req(isTRUE(b$ok)); f <- values$fmer_fit; cl <- input$fmer_coef_sel %||% names(b$curves)[1]; req(b$curves[[cl]])
  bb <- b$curves[[cl]]; cf <- f$outputs$coef[[cl]]
  df <- rbind(dance_fmer_band_df(cf$band, f$grid, "model (coefficient simulation)"),
              data.frame(t = f$grid, est = cf$band$est, plo = bb$plo, phi = bb$phi, slo = cf$band$est - bb$crit * bb$boot_sd,
                         shi = cf$band$est + bb$crit * bb$boot_sd, group = "participant bootstrap"))
  dance_fmer_gg_lines(df, f$time, fmer_gs(), f$time$label, "Coefficient", sprintf("%s: model-based and bootstrap bands", cf$label))
})
output$fmer_boot_plot <- plotly::renderPlotly(fmer_ly(fig_boot()))

# ---- MODEL COMPARISON ------------------------------------------------------------------------------------
fmer_cmp_models <- reactive({
  req(fmer_ok()); st <- values$fmer_settings; sp <- st$spec; sel <- input$fmer_cmp_models %||% character(0)
  this <- if (!is.null(st$hybrid)) dance_fmer_model("hybrid", sp, st$predictors, hs = st$hybrid, label = "this model")
          else dance_fmer_model("fmer", sp, st$predictors, st$interactions, label = "this model")
  out <- list(`this model` = this)
  mk <- function(r) { s2 <- sp; s2$random <- r; s2 }
  if ("fixed_only" %in% sel) out$`fixed effects only` <- dance_fmer_model("fmer", mk(list()), st$predictors, st$interactions)
  if ("scalar_re" %in% sel) out$`scalar random intercept` <- dance_fmer_model("fmer", mk(list(list(factor = ".id", type = "re", label = "participant"))), st$predictors, st$interactions)
  if ("alt_re" %in% sel) {
    a <- input$fmer_cmp_alt_re %||% "pcre"
    r <- switch(a, pcre = list(list(factor = ".id", type = "pcre", label = "participant")), fs = list(list(factor = ".id", type = "fs", label = "participant")),
                re_t = list(list(factor = ".id", type = "re", label = "participant"), list(factor = ".id", type = "re_t", label = "participant")))
    out[[sprintf("alternative random effects (%s)", a)]] <- dance_fmer_model("fmer", mk(r), st$predictors, st$interactions)
  }
  hs0 <- dance_fmer_hybrid_spec(period = input$fmer_cmp_period %||% 24, n_harmonics = input$fmer_cmp_harm %||% 2, correction = FALSE, correction_by = FALSE)
  if ("harmonic" %in% sel) out$`harmonic regression` <- dance_fmer_model("hybrid", mk(list(list(factor = ".id", type = "re", label = "participant"))), st$predictors, hs = hs0)
  if ("mixed_harmonic" %in% sel) {
    r <- c(list(list(factor = ".id", type = "re", label = "participant")),
           lapply(c(rbind(paste0(".h_c", seq_len(hs0$n_harmonics)), paste0(".h_s", seq_len(hs0$n_harmonics)))),
                  function(v) list(factor = ".id", type = "re_slope", var = v, label = "participant")))
    out$`mixed harmonic regression` <- dance_fmer_model("hybrid", mk(r), st$predictors, hs = hs0)
  }
  if ("hybrid" %in% sel && is.null(st$hybrid)) out$hybrid <- dance_fmer_model("hybrid", sp, st$predictors, hs = fmer_hybrid_now())
  out
})
observeEvent(input$fmer_insample_run, {
  req(fmer_ok())
  values$fmer_insample <- withProgress(message = "Maximum-likelihood refits", value = 0.3,
    tryCatch(dance_fmer_compare_insample(fmer_rebuild_long(), fmer_cmp_models(), keep_fits = TRUE), error = function(e) NULL))
})
observeEvent(input$fmer_cv_run, {
  req(fmer_ok())
  sch <- input$fmer_cv_scheme %||% "participant"
  if (sch == "cluster" && is.null(values$fmer_settings$data$cluster) && is.null(values$fmer_settings$data$tbl$cluster)) {
    showNotification("Cluster-level folds need a cluster variable.", type = "error"); return() }
  res <- withProgress(message = "Cross-validation", value = 0, tryCatch(
    dance_fmer_cv(fmer_rebuild_long(), fmer_cmp_models(), sch, input$fmer_cv_k %||% 5, input$fmer_cv_rep %||% 1, input$fmer_cv_seed %||% 1,
                  progress = function(fr, det) setProgress(fr, detail = det)), error = function(e) list(ok = FALSE, message = conditionMessage(e))))
  res$models <- fmer_cmp_models()
  values$fmer_cv <- res
  if (!isTRUE(res$ok)) showNotification(res$message, type = "error", duration = 10)
})
output$fmer_cmp_note <- renderUI({
  cv <- values$fmer_cv; ins <- values$fmer_insample
  tagList(if (!is.null(ins)) dance_status(attr(ins, "note")),
          if (!is.null(cv) && isTRUE(cv$ok)) tags$p(paste(dance_fmer_cv_text(cv), collapse = " ")),
          if (!is.null(cv) && length(cv$failures)) tags$div(class = "alert alert-warning", tags$ul(lapply(utils::head(cv$failures, 5), tags$li))),
          dance_help("Every fold refits everything on its training data (scaling, smoothing parameters, FPC eigenfunctions). New participants are predicted from the fixed effects only; known participants (within-participant or curve holdout) with their random effects from their training observations. ",
                     "The harmonic models are fitted with the same engine and data, using the cosinor tab's harmonic and trend columns; the FoSR-equivalent model is the functional fixed effects without random effects."))
})
output$fmer_insample_table <- DT::renderDT({ ins <- values$fmer_insample; if (is.null(ins)) return(fmer_dt(NULL)); fmer_dt(ins[, setdiff(names(ins), c("family", "rescale"))]) })
output$fmer_cv_table <- DT::renderDT({ cv <- values$fmer_cv; if (is.null(cv) || !isTRUE(cv$ok)) return(fmer_dt(NULL)); fmer_dt(cv$summary) })
output$fmer_cv_paired <- DT::renderDT({ cv <- values$fmer_cv; if (is.null(cv) || !isTRUE(cv$ok)) return(fmer_dt(NULL)); fmer_dt(cv$paired) })
fig_cmp_traj <- reactive({
  ins <- values$fmer_insample; req(ins); fits <- attr(ins, "fits"); req(length(fits)); f <- values$fmer_fit
  df <- do.call(rbind, lapply(names(fits), function(nm) { g <- fits[[nm]]
    b <- dance_fmer_trajectory(g, list(), "mean"); data.frame(t = g$grid, est = b$est, group = nm) }))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label, values$fmer_settings$outcome,
                      "Population trajectories of the competing models (ML fits)", ref = NA)
})
output$fmer_cmp_traj <- plotly::renderPlotly(fmer_ly(fig_cmp_traj()))
fig_cmp_time <- reactive({ cv <- values$fmer_cv; req(isTRUE(cv$ok)); f <- values$fmer_fit
  df <- do.call(rbind, lapply(names(cv$time), function(nm) data.frame(t = cv$time[[nm]]$t, est = cv$time[[nm]]$RMSE, group = nm)))
  dance_fmer_gg_lines(df, f$time, utils::modifyList(fmer_gs(), list(band = "none")), f$time$label, "RMSE (held out)", "Prediction error across the index", ref = NA) })
output$fmer_cmp_time <- plotly::renderPlotly(fmer_ly(fig_cmp_time()))
fig_cmp_part <- reactive({ cv <- values$fmer_cv; req(isTRUE(cv$ok))
  df <- do.call(rbind, lapply(names(cv$participant), function(nm) data.frame(v = cv$participant[[nm]]$RMSE, group = nm)))
  dance_fmer_gg_dist(df$v, fmer_gs(), "box", df$group, "Participant RMSE", "Participant-level prediction error") })
output$fmer_cmp_part <- plotly::renderPlotly(fmer_ly(fig_cmp_part()))
fig_cmp_folds <- reactive({ cv <- values$fmer_cv; req(isTRUE(cv$ok)); fo <- cv$folds
  dance_fmer_gg_scatter(data.frame(x = as.numeric(fo$fold), y = fo$RMSE, group = fo$model), fmer_gs(), "Fold", "RMSE", "Fold performance") })
output$fmer_cmp_folds <- plotly::renderPlotly(fmer_ly(fig_cmp_folds()))
fig_cmp_calib <- reactive({ cv <- values$fmer_cv; req(isTRUE(cv$ok)); pr <- cv$predictions; d <- fmer_rebuild_long()
  pr$y <- d$.y[pr$row]
  ag <- do.call(rbind, lapply(split(pr, pr$model), function(z) { b <- cut(z$pred, unique(stats::quantile(z$pred, seq(0, 1, .1))), include.lowest = TRUE)
    data.frame(x = tapply(z$pred, b, mean), y = tapply(z$y, b, mean), group = z$model[1]) }))
  dance_fmer_gg_scatter(ag, fmer_gs(), "Mean prediction (decile)", "Mean observed", "Calibration (held-out)", identity = TRUE) })
output$fmer_cmp_calib <- plotly::renderPlotly(fmer_ly(fig_cmp_calib()))
fig_cmp_complexity <- reactive({ ins <- values$fmer_insample; req(ins); cv <- values$fmer_cv
  y <- if (isTRUE(cv$ok)) cv$summary$RMSE[match(ins$model, cv$summary$model)] else ins$RMSE_pop
  dance_fmer_gg_scatter(data.frame(x = ins$edf, y = y, group = ins$model), fmer_gs(), "Effective degrees of freedom",
                        if (isTRUE(cv$ok)) "Cross-validated RMSE" else "In-sample RMSE (population)", "Performance vs complexity") })
output$fmer_cmp_complexity <- plotly::renderPlotly(fmer_ly(fig_cmp_complexity()))

# ---- SCIENTIFIC REPORTING -----------------------------------------------------------------------------------
fmer_outputs_all <- reactive({ req(fmer_ok()); o <- values$fmer_fit$outputs; o$contrasts <- fmer_contrast_res()
  w <- fmer_windows(); if (!is.null(w)) o$windows <- dance_fmer_windows(values$fmer_fit, w, o); o })
fmer_report_md <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; st <- values$fmer_settings
  fp <- tryCatch(fmer_fpca(), error = function(e) NULL)
  hyb <- if (!is.null(f$hybrid)) list(components = fmer_hyb_comp(), departures = fmer_hyb_dep(), insample = values$fmer_insample) else NULL
  dance_fmer_report(f, fmer_outputs_all(), input$fmer_report_mode %||% "integrated", st$outcome, st$units,
                    fpca = if (isTRUE(fp$ok)) fp else NULL, items = if (fmer_items_ok()) values$fmer_items else NULL,
                    cv = if (isTRUE(values$fmer_cv$ok)) values$fmer_cv else NULL, hybrid = hyb)
})
output$fmer_report_html <- renderUI({ md <- paste(fmer_report_md(), collapse = "\n")
  withMathJax(tags$div(style = "background:#fff;border:1px solid #e4e1f0;border-radius:8px;padding:12px 16px;max-height:520px;overflow:auto",
                       HTML(commonmark::markdown_html(md)))) })
observe({ updateTextAreaInput(session, "fmer_report_text", value = paste(fmer_report_md(), collapse = "\n")) })
fmer_stamp <- function(ext) sprintf("fmer_%s.%s", format(Sys.time(), "%Y%m%d_%H%M"), ext)
output$fmer_dl_report_md <- downloadHandler(function() fmer_stamp("md"), function(file) writeLines(fmer_report_md(), file, useBytes = TRUE))
# the text download is the EDITED text in the box (as the user left it)
output$fmer_dl_report_txt <- downloadHandler(function() fmer_stamp("txt"), function(file)
  writeLines(input$fmer_report_text %||% paste(fmer_report_md(), collapse = "\n"), file, useBytes = TRUE))
output$fmer_dl_report_html <- downloadHandler(function() fmer_stamp("html"), function(file)
  writeLines(c("<!doctype html><html><head><meta charset='utf-8'><title>FMER report</title></head><body style='font-family:sans-serif;max-width:860px;margin:auto'>",
               commonmark::markdown_html(paste(fmer_report_md(), collapse = "\n")), "</body></html>"), file, useBytes = TRUE))
output$fmer_dl_bib <- downloadHandler(function() fmer_stamp("bib"), function(file) {
  f <- values$fmer_fit; writeLines(dance_fmer_bibtex(dance_fmer_refs_used(f, f$outputs, c("holm1979", "bh1995", "lin1989", "di2009", "ghosal2026"))), file, useBytes = TRUE) })

# ---- METHODOLOGICAL INFORMATION ---------------------------------------------------------------------------------
output$fmer_method_ui <- renderUI(withMathJax(dance_fmer_method_html()))

# ---- EXPORT --------------------------------------------------------------------------------------------------------
fmer_pseudo <- function(df) {
  if (!isTRUE(input$fmer_pseudonymize) || is.null(df)) return(df)
  ids <- levels(values$fmer_fit$data$.id); code <- sprintf("P%04d", seq_along(ids))
  for (nm in intersect(names(df), c("id", "participant", ".id"))) df[[nm]] <- code[match(as.character(df[[nm]]), ids)]
  df
}
fmer_all_tables <- reactive({
  req(fmer_ok()); f <- values$fmer_fit; o <- fmer_outputs_all(); tl <- function(x) dance_fmer_time_label(x, f$time)
  coef_long <- do.call(rbind, lapply(o$coef, function(cf) data.frame(coefficient = cf$label, index = f$grid, index_label = tl(f$grid), cf$band,
                                                                    band_type = sprintf("%g%% simultaneous; pointwise", 100 * f$spec$conf),
                                                                    supported = cf$band$slo > 0 | cf$band$shi < 0)))
  traj <- rbind(data.frame(prediction = "reference", index = f$grid, o$reference), data.frame(prediction = "at means", index = f$grid, o$at_means))
  tabs <- list(specification = dance_fmer_spec_table(f, list(outcome = values$fmer_settings$outcome)), global_tests = o$tests,
               smooth_terms = o$smooths, coefficient_functions = coef_long, population_trajectories = traj,
               r2_by_index = data.frame(index = o$r2$t, population = o$r2$population, conditional = o$r2$conditional))
  if (length(o$contrasts)) {
    tabs$contrasts <- do.call(rbind, lapply(o$contrasts, function(r) data.frame(contrast = r$label, r$effect, p_sup = r$p_sup,
      intervals = if (nrow(r$intervals)) paste(sprintf("%s to %s (%s)", tl(r$intervals$start), tl(r$intervals$end), r$intervals$direction), collapse = "; ") else "none")))
    tabs$contrast_functions <- do.call(rbind, lapply(o$contrasts, function(r) data.frame(contrast = r$label, index = f$grid, r$band, standardized = r$d %||% NA)))
  }
  if (!is.null(o$windows)) tabs$windows <- o$windows
  dec <- o$decomposition
  if (!is.null(dec)) {
    tabs$variance_components <- fmer_var_table()
    tabs$variance_functions <- data.frame(index = dec$t, dec$V, residual = dec$residual, total = dec$total, icc = dec$icc %||% NA, check.names = FALSE)
    for (nm in names(o$re_cov)) if (!is.null(o$re_cov[[nm]]$K)) {
      K <- o$re_cov[[nm]]$K; dimnames(K) <- list(signif(f$grid, 6), signif(f$grid, 6))
      tabs[[paste0("covariance_", dance_fmer_safe(nm))]] <- data.frame(index = f$grid, K, check.names = FALSE)
      R <- dance_fmer_cor(o$re_cov[[nm]]$K); dimnames(R) <- dimnames(K)
      tabs[[paste0("correlation_", dance_fmer_safe(nm))]] <- data.frame(index = f$grid, R, check.names = FALSE)
    }
  }
  fp <- tryCatch(fmer_fpca(), error = function(e) NULL)
  if (isTRUE(fp$ok)) {
    tabs$fpca_eigen <- data.frame(component = seq_along(fp$values), eigenvalue = fp$values, share = fp$share, cumulative = fp$cumulative)
    tabs$fpca_eigenfunctions <- data.frame(index = fp$t, fp$functions)
    if (!is.null(fp$scores)) tabs$fpca_scores <- fmer_pseudo(data.frame(id = rownames(fp$scores), fp$scores))
  }
  if (fmer_items_ok()) {
    it <- values$fmer_items; tabs$item_table <- fmer_item_table(); tabs$item_frequencies <- it$frequencies
    tabs$item_signatures <- do.call(rbind, lapply(it$items, function(r) data.frame(item = r$item, index = it$grid, r$curve_std)))
    mm <- dance_fmer_item_matrix(it, "standardized")
    if (nrow(mm$M) > 1) tabs$item_similarity <- data.frame(item = rownames(mm$M), dance_fmer_similarity(mm$M, mm$t, input$fmer_sim_metric %||% "fcor"), check.names = FALSE)
  }
  if (!is.null(values$fmer_insample)) tabs$comparison_insample <- values$fmer_insample
  if (isTRUE(values$fmer_cv$ok)) { cv <- values$fmer_cv; tabs$cv_summary <- cv$summary; tabs$cv_paired <- cv$paired; tabs$cv_folds <- cv$folds
    d <- fmer_rebuild_long(); tabs$cv_predictions <- fmer_pseudo(data.frame(id = d$.id[cv$predictions$row], index = d$.t[cv$predictions$row],
                                                                              observed = d$.y[cv$predictions$row], cv$predictions[, c("fold", "model", "pred")])) }
  if (!is.null(values$fmer_sens)) tabs$sensitivity <- values$fmer_sens
  if (!is.null(values$fmer_infl)) tabs$influence <- fmer_pseudo(values$fmer_infl)
  re <- tryCatch(fmer_re_dev(), error = function(e) NULL)
  if (!is.null(re$M)) tabs$random_effect_curves <- fmer_pseudo(data.frame(id = rep(rownames(re$M), each = length(f$grid)), index = f$grid, deviation = as.vector(t(re$M))))
  if (!is.null(f$hybrid)) { comp <- fmer_hyb_comp(); if (!is.null(comp$harmonics)) tabs$hybrid_harmonics <- comp$harmonics }
  Filter(function(x) !is.null(x) && NROW(x) > 0, tabs)
})
fmer_figures <- function() {
  figs <- list(raw = fig_raw, mean = fig_mean, coefficient = fig_coef, r2 = fig_r2, trajectories = fig_traj, contrast = fig_contrast,
               standardized = fig_d, individual = fig_individual, deviations = fig_deviation, sd = fig_var, icc = fig_icc, covariance = fig_cov,
               correlation = fig_cor, decomposition = fig_dec, scree = fig_scree, eigenfunctions = fig_eigfun, mean_pm = fig_pm,
               item_heatmap = fig_item_heat, item_signature = fig_item_sig, item_categories = fig_item_cat, item_facets = fig_item_facets,
               item_similarity = fig_sim, item_dendrogram = fig_dendro, item_clusters = fig_cluster_means, item_r2 = fig_item_r2,
               item_differentiation = fig_item_diff, hybrid_decomposition = fig_hyb_decomp, hybrid_combined = fig_hyb_combined,
               hybrid_correction = fig_hyb_corr, hybrid_departure = fig_hyb_dep, diag_fitted = fig_diag_fitted, diag_residuals = fig_diag_resid,
               diag_qq = fig_diag_qq, diag_index = fig_diag_index, diag_acf = fig_diag_acf, diag_residual_curves = fig_diag_rescurves,
               diag_residual_correlation = fig_diag_rescor, diag_participant_rmse = fig_diag_prmse, influence = fig_infl, bootstrap = fig_boot,
               compare_trajectories = fig_cmp_traj, compare_time = fig_cmp_time, compare_participants = fig_cmp_part, compare_folds = fig_cmp_folds,
               compare_calibration = fig_cmp_calib, compare_complexity = fig_cmp_complexity)
  out <- list()
  for (nm in names(figs)) { p <- tryCatch(isolate(figs[[nm]]()), error = function(e) NULL); if (inherits(p, "ggplot")) out[[nm]] <- p }
  out
}
fmer_zip <- function(zipfile, dir) {
  files <- list.files(dir, recursive = TRUE)
  if (requireNamespace("zip", quietly = TRUE)) zip::zipr(zipfile, file.path(dir, files))
  else { old <- setwd(dir); on.exit(setwd(old)); utils::zip(zipfile, files, flags = "-q") }
}
fmer_write_tables <- function(dir, tabs) for (nm in names(tabs)) utils::write.csv(tabs[[nm]], file.path(dir, paste0(nm, ".csv")), row.names = FALSE, na = "")
fmer_write_figures <- function(dir) {
  figs <- fmer_figures(); fmt <- input$fmer_fig_format %||% "png"
  for (nm in names(figs)) tryCatch(dance_fmer_save(figs[[nm]], file.path(dir, paste0(nm, ".", fmt)), fmt, input$fmer_fig_w %||% 7, input$fmer_fig_h %||% 4.5, input$fmer_fig_dpi %||% 300),
                                   error = function(e) NULL)
  length(figs)
}
output$fmer_dl_tables <- downloadHandler(function() fmer_stamp("xlsx"), function(file) {
  tabs <- fmer_all_tables(); names(tabs) <- substr(names(tabs), 1, 31)
  if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(tabs, file)
  else stop("XLSX export needs the writexl package; use the CSV download.") })
output$fmer_dl_csvs <- downloadHandler(function() fmer_stamp("zip"), function(file) {
  d <- tempfile("fmer_csv"); dir.create(d); fmer_write_tables(d, fmer_all_tables()); fmer_zip(file, d) })
output$fmer_dl_figures <- downloadHandler(function() fmer_stamp("zip"), function(file) {
  d <- tempfile("fmer_fig"); dir.create(d); withProgress(message = "Drawing figures", value = 0.5, fmer_write_figures(d)); fmer_zip(file, d) })
output$fmer_dl_script <- downloadHandler(function() fmer_stamp("R"), function(file) writeLines(generate_analysis_code(full = TRUE), file, useBytes = TRUE))
output$fmer_dl_rds <- downloadHandler(function() fmer_stamp("rds"), function(file) {
  f <- values$fmer_fit; if (isTRUE(input$fmer_pseudonymize)) { ids <- levels(f$data$.id); levels(f$data$.id) <- sprintf("P%04d", seq_along(ids)); f$y_raw <- NULL }
  saveRDS(f, file) })
output$fmer_dl_bundle <- downloadHandler(function() fmer_stamp("zip"), function(file) {
  req(fmer_ok()); f <- values$fmer_fit; st <- values$fmer_settings
  d <- tempfile("fmer_bundle"); dir.create(d); for (s in c("tables", "figures")) dir.create(file.path(d, s))
  withProgress(message = "Building the analysis bundle", value = 0.2, {
    fmer_write_tables(file.path(d, "tables"), fmer_all_tables()); incProgress(0.3)
    fmer_write_figures(file.path(d, "figures")); incProgress(0.3)
    writeLines(dance_fmer_report(f, fmer_outputs_all(), "supplementary", st$outcome, st$units,
                                 items = if (fmer_items_ok()) values$fmer_items, cv = if (isTRUE(values$fmer_cv$ok)) values$fmer_cv), file.path(d, "report.md"), useBytes = TRUE)
    writeLines(unlist(dance_fmer_captions(f, st$outcome, st$units)), file.path(d, "figure_captions.txt"), useBytes = TRUE)
    writeLines(sprintf("$$%s$$", dance_fmer_equation(f)), file.path(d, "model_equation.tex"))
    writeLines(dance_fmer_bibliography(dance_fmer_refs_used(f, f$outputs, c("holm1979", "lin1989", "di2009"))), file.path(d, "references.txt"), useBytes = TRUE)
    writeLines(dance_fmer_bibtex(dance_fmer_refs_used(f, f$outputs, c("holm1979", "lin1989", "di2009"))), file.path(d, "references.bib"), useBytes = TRUE)
    utils::write.csv(dance_fmer_spec_table(f, list(outcome = st$outcome)), file.path(d, "model_specification.csv"), row.names = FALSE)
    dd <- data.frame(column = names(f$data), class = vapply(f$data, function(v) class(v)[1], ""),
                     description = vapply(names(f$data), function(n) switch(n, .id = "participant (pseudonymized in exports)", .curve = "curve identifier",
                       .tr = "recorded time", .t = f$time$label, .y = "outcome (after the stated rescaling)", .row = "source row",
                       if (startsWith(n, "x_")) "coded predictor column" else if (startsWith(n, ".pc")) "FPC eigenfunction value" else "predictor as imported"), ""))
    utils::write.csv(dd, file.path(d, "data_dictionary.csv"), row.names = FALSE)
    writeLines(c(sprintf("Data source: %s", st$data$source), sprintf("Functional index: %s", f$time$label),
                 sprintf("Outcome rescaling: %s", f$spec$rescale), sprintf("Seed: %s", f$spec$seed),
                 "Warnings:", paste("-", f$warnings)), file.path(d, "preprocessing_and_warnings.txt"))
    writeLines(capture.output(utils::sessionInfo()), file.path(d, "session_info.txt"))
    writeLines(generate_analysis_code(full = TRUE), file.path(d, "analysis.R"), useBytes = TRUE)
  })
  fmer_zip(file, d)
})
output$fmer_export_note <- renderUI(dance_help(
  "Tables: specification, global tests, smooth terms, coefficient functions with pointwise and simultaneous limits, trajectories, contrasts, windows, variance functions, covariance and correlation matrices, fPCA, items, comparison and cross-validation results (as run). ",
  "Figures: every figure that applies, at the chosen size and resolution. The bundle adds the report, captions, equation, references (text and BibTeX), the data dictionary, warnings, session information and the R script that refits the model."))
