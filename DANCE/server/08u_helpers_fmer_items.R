# ==============================================================================
# server/08u_helpers_fmer_items.R -- FMER: functional criterion-related
# validation of questionnaire items (functional item signatures)
#
# For every item an FMER model gives the coefficient function beta_item(t): how
# the functional outcome differs, at each point of the index, with the item.
# That curve is called the item's FUNCTIONAL ITEM SIGNATURE. It is evidence on
# the item's association with an external functional criterion, not proof of
# construct validity, and the similarity of two signatures is not a latent
# factor.
# ==============================================================================

# Category frequencies of each item at the participant level, with sparse
# categories flagged (fewer than 5 participants or under 5%).
dance_fmer_item_frequencies <- function(d, items) {
  first <- d[!duplicated(d$.id), , drop = FALSE]
  do.call(rbind, lapply(items, function(it) {
    tb <- table(first[[it]], useNA = "no")
    data.frame(item = it, category = names(tb), n = as.integer(tb), share = as.integer(tb) / sum(tb),
               sparse = as.integer(tb) < 5 | as.integer(tb) / sum(tb) < 0.05, stringsAsFactors = FALSE)
  }))
}

# One item's outputs from a fitted model.
dance_fmer_item_extract <- function(fit, item, type, base_r2 = NA_real_, full_r2 = NA_real_) {
  tt <- fit$code$terms[fit$code$terms$predictor == item, , drop = FALSE]
  cc <- fit$code$coding[[item]]
  Ls <- lapply(tt$col, function(cl) dance_fmer_coef_L(fit, cl))
  bands <- dance_fmer_band(fit, Ls, joint = length(Ls) > 1)
  if (type == "numeric") {
    b <- bands[[1]]; sig <- b                     # per unit of the item as coded
    per_sd <- if (identical(cc$scaling, "z")) 1 else cc$raw_sd / cc$scale
    std <- b; std[] <- lapply(b, function(v) v * per_sd)
    contrast_label <- sprintf("per %s of %s", if (identical(cc$scaling, "z")) "SD" else "unit", item)
  } else {
    # highest vs lowest category (treatment coding against the lowest)
    b <- bands[[length(bands)]]; sig <- b; std <- b
    contrast_label <- sprintf("%s: %s vs %s", item, utils::tail(cc$levels, 1), cc$levels[1])
  }
  es <- dance_fmer_effect_sizes(fit$grid, std$est)
  iv <- dance_fmer_intervals(fit$grid, b$est, b$slo, b$shi)
  # category trajectories (population, others at their means)
  cats <- if (type == "numeric") cc$raw_q[c(1, 3, 5)] else cc$levels
  traj <- do.call(rbind, lapply(seq_along(cats), function(i) {
    v <- list(); v[[item]] <- if (type == "numeric") cats[i] else cats[i]
    X <- dance_fmer_X(fit, dance_fmer_newdata(fit, v))
    data.frame(t = fit$grid, category = if (type == "numeric") sprintf("%s = %.3g (%s)", item, cats[i], c("10th pct", "median", "90th pct")[i]) else as.character(cats[i]),
               est = drop(X %*% stats::coef(fit$model)), stringsAsFactors = FALSE)
  }))
  list(item = item, type = type, curve = b, curve_std = std, bands = bands, contrast = contrast_label,
       p_sup = attr(bands[[1]], "p_sup"), statistic = max(vapply(bands, function(z) max(abs(z$est / z$se), na.rm = TRUE), 0)),
       effect = es, intervals = iv, trajectories = traj,
       incremental_r2 = full_r2 - base_r2)
}

# The batch. mode:
#   "separate"   one model per item, each with the same adjustment predictors
#   "adjusted"   one model with every item (mutually adjusted); incremental R2
#                by dropping one item at a time
#   "penalized"  as "adjusted" with double-penalty shrinkage (select = TRUE):
#                exploratory; NOT Bayesian variable selection
dance_fmer_items <- function(d, items, spec, base = list(), item_type = "numeric", mode = "separate",
                             reverse = list(), scaling = "z", progress = NULL) {
  mk <- function(it) list(name = it, type = if (item_type == "numeric") "ordinal_numeric" else "ordinal_categorical",
                          scaling = if (item_type == "numeric") scaling else NULL,
                          reverse = reverse[[it]])
  r2i <- function(f) if (isTRUE(f$ok)) dance_fmer_r2(f)$integrated_population else NA_real_
  base_fit <- if (length(base)) dance_fmer_fit(d, spec, base) else dance_fmer_fit(d, spec, list())
  if (!isTRUE(base_fit$ok)) return(list(ok = FALSE, message = paste("The adjustment model failed:", base_fit$message)))
  base_r2 <- r2i(base_fit)
  out <- list(); notes <- character(0)
  if (mode == "separate") {
    for (i in seq_along(items)) {
      if (!is.null(progress)) progress(i / length(items), items[i])
      f <- dance_fmer_fit(d, spec, c(base, list(mk(items[i]))))
      if (!isTRUE(f$ok)) { notes <- c(notes, sprintf("%s: %s", items[i], f$message)); next }
      out[[items[i]]] <- dance_fmer_item_extract(f, items[i], item_type, base_r2, r2i(f))
      out[[items[i]]]$warnings <- f$warnings
    }
  } else {
    sp <- spec; if (mode == "penalized") sp$select <- TRUE
    full <- dance_fmer_fit(d, sp, c(base, lapply(items, mk)))
    if (!isTRUE(full$ok)) return(list(ok = FALSE, message = full$message, base = base_fit))
    full_r2 <- r2i(full)
    for (i in seq_along(items)) {
      if (!is.null(progress)) progress(i / length(items), items[i])
      drop1 <- dance_fmer_fit(d, sp, c(base, lapply(setdiff(items, items[i]), mk)))
      out[[items[i]]] <- dance_fmer_item_extract(full, items[i], item_type, r2i(drop1), full_r2)
    }
    if (mode == "penalized") {
      st <- summary(full$model, re.test = FALSE)$s.table
      notes <- c(notes, "Penalized mode: smooth terms can be shrunk to zero by the double penalty (edf near 0 = removed). Exploratory; not Bayesian spike-and-slab selection.")
      out$.shrinkage <- data.frame(term = rownames(st), edf = st[, "edf"], stringsAsFactors = FALSE)
    }
    out$.full_warnings <- full$warnings
  }
  items_done <- intersect(items, names(out))
  if (!length(items_done)) return(list(ok = FALSE, message = paste(c("No item model could be fitted.", notes), collapse = " ")))
  tab <- dance_fmer_item_table(out[items_done], spec$adjust %||% "holm", base_fit$time)
  list(ok = TRUE, items = out[items_done], table = tab, base = base_fit, mode = mode, item_type = item_type,
       grid = base_fit$grid, time = base_fit$time, notes = notes, frequencies = dance_fmer_item_frequencies(d, items),
       shrinkage = out$.shrinkage)
}

dance_fmer_item_table <- function(res, adjust = "holm", tinfo = NULL) {
  tab <- do.call(rbind, lapply(res, function(r) {
    iv <- r$intervals
    data.frame(item = r$item, contrast = r$contrast, statistic = r$statistic, p = r$p_sup,
               IAD = r$effect$IAD, IMD = r$effect$IMD, RMSFD = r$effect$RMSFD,
               max_abs = r$effect$max_abs, max_direction = ifelse(r$effect$max_sign > 0, "positive", "negative"),
               max_at = r$effect$max_at, max_at_label = dance_fmer_time_label(r$effect$max_at, tinfo),
               incremental_r2 = r$incremental_r2,
               intervals = if (nrow(iv)) paste(sprintf("%s to %s (%s)", dance_fmer_time_label(iv$start, tinfo),
                                                       dance_fmer_time_label(iv$end, tinfo), iv$direction), collapse = "; ") else "none",
               stringsAsFactors = FALSE)
  }))
  tab$p_adj <- if (identical(adjust, "none")) tab$p else stats::p.adjust(tab$p, adjust)
  tab$adjust <- adjust
  tab
}

# The heatmap matrix: items x grid.
#   scale "original"     coefficient per unit as coded
#         "standardized" per SD of the item (numeric) / highest vs lowest category
#         "shape"        each row divided by its root-mean-square (sign kept):
#                        SHAPE only, magnitudes are no longer comparable
dance_fmer_item_matrix <- function(items_res, scale = "standardized") {
  t <- items_res$grid
  M <- t(vapply(items_res$items, function(r) {
    v <- if (scale == "original") r$curve$est else r$curve_std$est
    if (scale == "shape") { w <- dance_fmer_trap(t); v <- v / sqrt(sum(w * v^2) / sum(w)) }
    v
  }, numeric(length(t))))
  S <- t(vapply(items_res$items, function(r) r$curve$slo > 0 | r$curve$shi < 0, logical(length(t))))
  list(M = M, sig = S, t = t, scale = scale)
}

# Order of the rows.
dance_fmer_item_order <- function(items_res, by = "questionnaire", dims = NULL, user = NULL) {
  nm <- names(items_res$items); tab <- items_res$table
  switch(by,
    questionnaire = nm,
    dimension = if (!is.null(dims)) nm[order(dims[nm] %||% "", match(nm, nm))] else nm,
    effect = tab$item[order(-tab$IAD)],
    peak = tab$item[order(tab$max_at)],
    cluster = { M <- dance_fmer_item_matrix(items_res)$M; if (nrow(M) > 2) nm[stats::hclust(stats::dist(M), "ward.D2")$order] else nm },
    user = c(intersect(user, nm), setdiff(nm, user)),
    nm)
}

# ---- SIMILARITY OF SIGNATURES -----------------------------------------------------
#   euclid  sqrt( (1/T) int (a - b)^2 dt ): magnitude AND offset count
#   fcor    functional (Pearson) correlation after removing each curve's mean:
#           offset and magnitude removed, shape only
#   cosine  int a b / sqrt(int a^2 int b^2): magnitude removed, offset kept
#   shape   the euclid distance between curves centred and scaled to unit RMS
dance_fmer_similarity <- function(M, t, metric = "fcor") {
  w <- dance_fmer_trap(t); W <- sum(w)
  ip <- function(a, b) sum(w * a * b) / W
  cen <- function(a) a - sum(w * a) / W
  n <- nrow(M); S <- matrix(NA_real_, n, n, dimnames = list(rownames(M), rownames(M)))
  for (i in seq_len(n)) for (j in seq_len(n)) {
    a <- M[i, ]; b <- M[j, ]
    S[i, j] <- switch(metric,
      euclid = sqrt(ip(a - b, a - b)),
      fcor = { ac <- cen(a); bc <- cen(b); ip(ac, bc) / sqrt(ip(ac, ac) * ip(bc, bc)) },
      cosine = ip(a, b) / sqrt(ip(a, a) * ip(b, b)),
      shape = { ac <- cen(a); bc <- cen(b); ac <- ac / sqrt(ip(ac, ac)); bc <- bc / sqrt(ip(bc, bc)); sqrt(ip(ac - bc, ac - bc)) })
  }
  S
}

# Hierarchical clustering of signatures (Ward, as the app's clustering tab
# uses), on a distance: euclid / shape directly, 1 - similarity otherwise.
dance_fmer_item_clusters <- function(M, t, metric = "shape", k = 2, method = "ward.D2") {
  S <- dance_fmer_similarity(M, t, metric)
  D <- if (metric %in% c("euclid", "shape")) S else 1 - S
  D[!is.finite(D)] <- max(D[is.finite(D)], 0)
  hc <- stats::hclust(stats::as.dist(D), method = method)
  k <- max(1, min(k, nrow(M)))
  cl <- stats::cutree(hc, k)
  means <- t(vapply(sort(unique(cl)), function(g) colMeans(M[cl == g, , drop = FALSE]), numeric(ncol(M))))
  list(hclust = hc, cluster = cl, means = means, metric = metric, distance = D)
}

# ---- THEORETICAL TEMPLATES ---------------------------------------------------------
# Templates on the grid, built from the reference population trajectory mu(t)
# where they describe changes OF that trajectory:
#   constant        1
#   amplitude       the reference's own periodic component (first harmonic of
#                   period P fitted to mu): a larger rhythm adds this shape
#   phase           a small delay delta changes mu_per(t) by about
#                   -delta mu_per'(t): the template is -mu_per'(t); for a
#                   stated delta, the finite difference mu_per(t - delta) - mu_per(t)
#   harmonic2_cos / harmonic2_sin   the second harmonic
#   linear          progressive change (t - t0)
#   saturating      1 - exp(-(t - t0)/tau)
#   window:<name>   a localized effect: 1 inside the window, 0 outside, with
#                   logistic edges of width `edge`
#   transient       a Gaussian bump at `center` with SD `width`
#   user:<name>     an expression in t (only arithmetic and math functions)
# Every template is scaled to unit root-mean-square. Labels are descriptions
# of shape, NOT claims about physiological amplitude or phase regulation.
dance_fmer_templates <- function(t, mu = NULL, period = 24, phase_delta = 0, tau = NULL,
                                 windows = NULL, transient = NULL, user = NULL, edge = NULL,
                                 which = c("constant", "amplitude", "phase", "harmonic2", "linear", "saturating")) {
  w <- dance_fmer_trap(t); W <- sum(w)
  unit <- function(v) { r <- sqrt(sum(w * v^2) / W); if (is.finite(r) && r > 0) v / r else v }
  om <- 2 * pi / period; t0 <- min(t)
  out <- list()
  if ("constant" %in% which) out$constant <- rep(1, length(t))
  if (any(c("amplitude", "phase") %in% which) && !is.null(mu)) {
    X <- cbind(1, cos(om * t), sin(om * t)); b <- stats::lm.wfit(X, mu, w)$coefficients
    per <- function(tt) b[2] * cos(om * tt) + b[3] * sin(om * tt)
    dper <- function(tt) om * (-b[2] * sin(om * tt) + b[3] * cos(om * tt))
    if ("amplitude" %in% which) out$amplitude <- unit(per(t))
    if ("phase" %in% which) out$phase <- unit(if (is.finite(phase_delta) && phase_delta != 0) per(t - phase_delta) - per(t) else -dper(t))
  }
  if ("harmonic2" %in% which) { out$harmonic2_cos <- unit(cos(2 * om * t)); out$harmonic2_sin <- unit(sin(2 * om * t)) }
  if ("linear" %in% which) out$linear <- unit(t - t0)
  if ("saturating" %in% which) {
    tau <- tau %||% (diff(range(t)) / 3)
    out$saturating <- unit(1 - exp(-(t - t0) / tau))
  }
  e <- edge %||% (diff(range(t)) / 60)
  if (!is.null(windows) && nrow(windows))
    for (i in seq_len(nrow(windows)))
      out[[paste0("window:", windows$name[i])]] <- unit(stats::plogis((t - windows$start[i]) / e) * stats::plogis((windows$end[i] - t) / e))
  if (!is.null(transient)) out$transient <- unit(exp(-0.5 * ((t - transient$center) / transient$width)^2))
  for (nm in names(user %||% list())) {
    v <- dance_fmer_eval_template(user[[nm]], t)
    if (!is.null(v)) out[[paste0("user:", nm)]] <- unit(v)
  }
  out
}

# A user template: an expression in t built only from arithmetic and the
# listed functions; anything else is refused.
dance_fmer_eval_template <- function(text, t) {
  ok_names <- c("t", "pi", "sin", "cos", "tan", "exp", "log", "sqrt", "abs", "pmin", "pmax", "ifelse",
                "+", "-", "*", "/", "^", "(", ">", "<", ">=", "<=", "&", "|", "==")
  ex <- tryCatch(parse(text = text)[[1]], error = function(e) NULL)
  if (is.null(ex) || !all(all.names(ex) %in% ok_names)) return(NULL)
  v <- tryCatch(eval(ex, list(t = t), baseenv()), error = function(e) NULL)
  if (!is.numeric(v)) return(NULL)
  rep_len(v, length(t))
}

# A signature against the templates: cosine and functional correlation with
# each, and a weighted least-squares projection on the selected set, whose
# coefficients are NOT independent contributions when the templates correlate
# (their cosine matrix is returned with it).
dance_fmer_template_match <- function(curve, t, templates, project = names(templates)) {
  w <- dance_fmer_trap(t); W <- sum(w)
  ip <- function(a, b) sum(w * a * b) / W
  cen <- function(a) a - sum(w * a) / W
  sim <- do.call(rbind, lapply(names(templates), function(nm) {
    T <- templates[[nm]]
    fc <- { a <- cen(curve); b <- cen(T); d <- sqrt(ip(a, a) * ip(b, b)); if (d > 0) ip(a, b) / d else NA_real_ }
    data.frame(template = nm, cosine = ip(curve, T) / sqrt(ip(curve, curve) * ip(T, T)), fcor = fc, stringsAsFactors = FALSE)
  }))
  Tm <- do.call(cbind, templates[project])
  fit <- stats::lm.wfit(Tm, curve, w)
  r2 <- 1 - sum(w * fit$residuals^2) / sum(w * curve^2)
  G <- vapply(templates[project], function(a) vapply(templates[project], function(b) ip(a, b) / sqrt(ip(a, a) * ip(b, b)), 0), numeric(length(project)))
  list(similarity = sim, coefficients = stats::setNames(fit$coefficients, project), r2_projection = r2,
       template_cosines = G, nonorthogonal = any(abs(G[upper.tri(G)]) > 0.3))
}

# ---- FUNCTIONAL DIFFERENTIATION -----------------------------------------------------
# How far apart the item's category trajectories are at each point, relative
# to the model-implied SD of the outcome there (Gaussian; otherwise in outcome
# units): the SD across category trajectories (categorical items) or
# |beta(t)| x the item's SD (numeric items). Exploratory; not IRT
# discrimination.
dance_fmer_item_differentiation <- function(r, sd_t = NULL) {
  tr <- r$trajectories
  if (r$type == "numeric") D <- abs(r$curve_std$est) else {
    M <- do.call(cbind, split(tr$est, tr$category)); D <- apply(M, 1, stats::sd)
  }
  if (!is.null(sd_t)) D <- D / sd_t
  D
}
