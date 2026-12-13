# ==============================================================================
# server/08w_helpers_fmer_cv.R -- FMER: model comparison, cross-validation,
# sensitivity, influence and the participant bootstrap
#
# LEAKAGE. Every fold refits from scratch on its training data: predictor
# scaling, contrast coding, smoothing parameters and (for FPC random effects)
# eigenfunctions are all re-estimated there and only then applied to the
# held-out data. Competing models see identical folds.
#
# PREDICTION FOR NEW PARTICIPANTS (participant / cluster / leave-one-out
# folds) uses the population prediction, without the held-out participants'
# random effects. PREDICTION FOR KNOWN PARTICIPANTS (within-participant or
# curve holdout) conditions on their random effects estimated from their
# training observations only.
# ==============================================================================

# Model specifications to compare, all fitted by the same engine.
#   kind "fmer":   spec, predictors, interactions
#   kind "hybrid": spec, predictors, hs
dance_fmer_model <- function(kind = "fmer", spec, predictors = list(), interactions = list(), hs = NULL, label = kind)
  list(kind = kind, spec = spec, predictors = predictors, interactions = interactions, hs = hs, label = label)

dance_fmer_fit_model <- function(d, mod) {
  if (identical(mod$kind, "hybrid")) dance_fmer_hybrid_fit(d, mod$spec, mod$predictors, mod$hs)
  else dance_fmer_fit(d, mod$spec, mod$predictors, mod$interactions)
}

# Predictions for raw rows of the long frame (coded with the FIT's coding).
#   random: TRUE  conditional (known participants; unknown levels get none)
#           FALSE population
#   exclude_factors: random factors whose terms are left out (e.g. ".curve"
#           when whole curves are held out)
dance_fmer_predict_rows <- function(fit, rows, random = FALSE, exclude_factors = character(0), type = "response") {
  nd <- dance_fmer_code(rows, fit$predictors %||% list(), fit$code$interactions, coding = fit$code$coding)$data
  nd$.t <- rows$.t
  for (f in c(".id", ".curve", ".cluster", ".scenario")) if (f %in% names(fit$data)) {
    lv <- levels(fit$data[[f]]); v <- as.character(rows[[f]]); v[!v %in% lv] <- lv[1]
    nd[[f]] <- factor(v, levels = lv)
  }
  if (!is.null(fit$pcre)) for (k in seq_len(fit$pcre$npc)) nd[[paste0(".pc", k)]] <- fit$pcre$fun[[k]](nd$.t)
  if (!is.null(fit$stage1)) {
    off <- stats::predict(fit$stage1$model, newdata = fit$stage1$hybrid$newdata(nd), exclude = dance_fmer_re_labels(fit$stage1))
    nd$.off <- as.numeric(off)
  }
  if (!is.null(fit$hybrid)) nd <- fit$hybrid$newdata(nd)
  labs <- dance_fmer_re_labels(fit)
  m <- fit$model
  ex <- if (!random) labs else {
    fac <- vapply(m$smooth[fit$re_smooths], function(s) dance_fmer_smooth_factor(fit, s), "")
    labs[fac %in% exclude_factors]
  }
  p <- if (length(ex)) stats::predict(m, newdata = if (!is.null(fit$hybrid)) as.list(nd) else nd, type = type, exclude = ex)
       else stats::predict(m, newdata = if (!is.null(fit$hybrid)) as.list(nd) else nd, type = type)
  p <- as.numeric(if (is.matrix(p)) p[, 1] else p)
  if (!is.null(fit$two_stage) && fit$two_stage == "residual") p <- p + nd$.off
  if (isTRUE(random) && any(!as.character(rows$.id) %in% levels(fit$data$.id))) {
    # a participant the fit never saw has no random effect: population prediction
    pp <- dance_fmer_predict_rows(fit, rows, random = FALSE, type = type)
    new <- !as.character(rows$.id) %in% levels(fit$data$.id); p[new] <- pp[new]
  }
  if ((fit$spec$rescale %||% 1) != 1) p <- p * fit$spec$rescale
  p
}

# Predictive metrics. Pooled over observations, and averaged over participants
# (each participant weighs the same), plus time-dependent RMSE and the
# integrated squared error over the index (trapezoid over binned index values).
dance_fmer_metrics <- function(y, yhat, t, id, family = "gaussian", max_bins = 40) {
  e <- y - yhat
  ccc <- { my <- mean(y); mp <- mean(yhat); 2 * stats::cov(y, yhat) / (stats::var(y) + stats::var(yhat) + (my - mp)^2) }
  ut <- sort(unique(t))
  bin <- if (length(ut) <= max_bins) match(t, ut) else as.integer(cut(t, unique(stats::quantile(t, seq(0, 1, length.out = max_bins + 1))), include.lowest = TRUE))
  tb <- as.numeric(tapply(t, bin, mean)); mse_t <- as.numeric(tapply(e^2, bin, mean))
  w <- dance_fmer_trap(tb)
  per_id <- tapply(e^2, id, function(z) sqrt(mean(z)))
  dev <- if (family %in% c("poisson", "binomial", "Gamma")) {
    fam <- switch(family, poisson = stats::poisson(), binomial = stats::binomial(), Gamma = stats::Gamma(link = "log"))
    sum(fam$dev.resids(y, pmax(yhat, 1e-10), rep(1, length(y))))
  } else NA_real_
  list(summary = data.frame(RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)), R2_pred = 1 - sum(e^2) / sum((y - mean(y))^2),
                            r = suppressWarnings(stats::cor(y, yhat)), CCC = ccc, ISE = sum(w * mse_t),
                            RMSE_participant_mean = mean(per_id), deviance = dev, n = length(y)),
       time = data.frame(t = tb, RMSE = sqrt(mse_t), MAE = as.numeric(tapply(abs(e), bin, mean))),
       participant = data.frame(id = names(per_id), RMSE = as.numeric(per_id)))
}

# The folds. Returns a list of logical test masks over the rows of d.
dance_fmer_folds <- function(d, scheme = "participant", k = 5, repeats = 1, seed = 1) {
  dance_with_seed(seed, {
    out <- list()
    for (r in seq_len(repeats)) {
      if (scheme %in% c("participant", "cluster", "lopo")) {
        unit <- if (scheme == "cluster") d$.cluster else d$.id
        lv <- levels(droplevels(factor(unit)))
        kk <- if (scheme == "lopo") length(lv) else min(k, length(lv))
        f <- sample(rep_len(seq_len(kk), length(lv)))
        for (j in seq_len(kk)) out[[length(out) + 1]] <- as.character(unit) %in% lv[f == j]
      } else if (scheme == "curve") {
        lv <- levels(droplevels(d$.curve)); kk <- min(k, length(lv))
        f <- sample(rep_len(seq_len(kk), length(lv)))
        for (j in seq_len(kk)) out[[length(out) + 1]] <- as.character(d$.curve) %in% lv[f == j]
      } else {                                   # within-participant observation folds
        f <- stats::ave(seq_len(nrow(d)), d$.id, FUN = function(i) sample(rep_len(seq_len(k), length(i))))
        for (j in seq_len(k)) out[[length(out) + 1]] <- f == j
      }
    }
    out
  })
}

dance_fmer_cv <- function(d, models, scheme = "participant", k = 5, repeats = 1, seed = 1, progress = NULL) {
  # the same participants for every model: complete on every model's predictors
  tinfo <- attr(d, "fmer_time")
  d <- dance_fmer_complete(d, unique(unlist(lapply(models, function(m) vapply(m$predictors, `[[`, "", "name")))))$data
  attr(d, "fmer_time") <- tinfo
  folds <- dance_fmer_folds(d, scheme, k, repeats, seed)
  known <- scheme %in% c("within", "curve")
  fold_rows <- list(); failures <- character(0)
  allp <- list()      # with repeats, each observation is predicted once per repeat
  for (j in seq_along(folds)) {
    te <- folds[[j]]; tr <- !te
    dtr <- d[tr, , drop = FALSE]; attr(dtr, "fmer_time") <- attr(d, "fmer_time")
    for (mi in seq_along(models)) {
      if (!is.null(progress)) progress((j - 1 + mi / length(models)) / length(folds), sprintf("fold %d, %s", j, names(models)[mi]))
      f <- tryCatch(dance_fmer_fit_model(dtr, models[[mi]]), error = function(e) list(ok = FALSE, message = conditionMessage(e)))
      if (!isTRUE(f$ok)) { failures <- c(failures, sprintf("fold %d, %s: %s", j, names(models)[mi], f$message)); next }
      p <- tryCatch(dance_fmer_predict_rows(f, d[te, , drop = FALSE], random = known,
                                            exclude_factors = if (scheme == "curve") ".curve" else character(0)),
                    error = function(e) { failures <<- c(failures, sprintf("fold %d, %s: %s", j, names(models)[mi], conditionMessage(e))); NULL })
      if (is.null(p)) next
      allp[[length(allp) + 1]] <- data.frame(row = which(te), fold = j, model = names(models)[mi], pred = p)
      m1 <- dance_fmer_metrics(d$.y[te], p, d$.t[te], d$.id[te],
                               models[[mi]]$spec$family %||% "gaussian")
      fold_rows[[length(fold_rows) + 1]] <- cbind(fold = j, model = names(models)[mi], m1$summary)
    }
  }
  if (!length(allp)) return(list(ok = FALSE, message = paste(c("No fold could be fitted.", utils::head(failures, 3)), collapse = " ")))
  pr <- do.call(rbind, allp)
  per_model <- lapply(split(pr, pr$model), function(z) dance_fmer_metrics(d$.y[z$row], z$pred, d$.t[z$row], d$.id[z$row],
                                                                           models[[z$model[1]]]$spec$family %||% "gaussian"))
  summ <- do.call(rbind, lapply(names(per_model), function(nm) cbind(model = nm, per_model[[nm]]$summary)))
  # paired differences in participant-level MSE against the first model
  ref <- names(models)[1]
  pmse <- lapply(split(pr, pr$model), function(z) tapply((d$.y[z$row] - z$pred)^2, d$.id[z$row], mean))
  pdiff <- do.call(rbind, lapply(setdiff(names(pmse), ref), function(nm) {
    ids <- intersect(names(pmse[[nm]]), names(pmse[[ref]])); dd <- pmse[[nm]][ids] - pmse[[ref]][ids]
    dd <- dd[is.finite(dd)]
    se <- stats::sd(dd) / sqrt(length(dd))
    data.frame(model = nm, versus = ref, mean_diff_mse = mean(dd), lo = mean(dd) - stats::qt(.975, length(dd) - 1) * se,
               hi = mean(dd) + stats::qt(.975, length(dd) - 1) * se, n_participants = length(dd))
  }))
  list(ok = TRUE, scheme = scheme, k = k, repeats = repeats, seed = seed, known_participants = known,
       summary = summ, folds = do.call(rbind, fold_rows), time = lapply(per_model, `[[`, "time"),
       participant = lapply(per_model, `[[`, "participant"), paired = pdiff, predictions = pr,
       failures = failures,
       prediction_note = if (known) "Held-out observations of KNOWN participants, predicted with their random effects estimated from their training observations only."
                         else "Held-out participants predicted from the fixed effects only (no random effects of theirs were estimated).")
}

# In-sample comparison by maximum likelihood refits (so models with different
# fixed effects can be compared: REML likelihoods cannot). AIC/BIC are only
# shown for models on the same outcome, data and family.
dance_fmer_compare_insample <- function(d, models, keep_fits = FALSE) {
  fits <- list()
  rows <- lapply(names(models), function(nm) {
    mod <- models[[nm]]; mod$spec$method <- "ML"; mod$spec$discrete <- FALSE
    f <- tryCatch(dance_fmer_fit_model(d, mod), error = function(e) list(ok = FALSE, message = conditionMessage(e)))
    if (!isTRUE(f$ok)) return(data.frame(model = nm, ok = FALSE, note = f$message, logLik = NA, df = NA, AIC = NA, BIC = NA,
                                         deviance = NA, edf = NA, RMSE_pop = NA, RMSE_cond = NA, R2_int_pop = NA, R2_int_cond = NA,
                                         family = mod$spec$family, rescale = mod$spec$rescale %||% 1, stringsAsFactors = FALSE))
    ll <- stats::logLik(f$model); r2 <- dance_fmer_r2(f)
    fits[[nm]] <<- f
    data.frame(model = nm, ok = TRUE, note = "", logLik = as.numeric(ll), df = attr(ll, "df"),
               AIC = stats::AIC(f$model), BIC = -2 * as.numeric(ll) + log(nrow(f$data)) * attr(ll, "df"),
               deviance = stats::deviance(f$model), edf = sum(f$model$edf),
               RMSE_pop = r2$rmse_population, RMSE_cond = r2$rmse_conditional,
               R2_int_pop = r2$integrated_population, R2_int_cond = r2$integrated_conditional,
               family = mod$spec$family, rescale = mod$spec$rescale %||% 1, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  comparable <- length(unique(paste(out$family, out$rescale))) == 1
  if (!comparable) { out$AIC <- NA; out$BIC <- NA; out$note <- paste(out$note, "Information criteria not comparable: different outcome scale or family.") }
  attr(out, "note") <- paste("Maximum-likelihood refits (method = 'ML'). Penalized models: the df are effective degrees of freedom;",
                             "no likelihood-ratio test of variance components is offered (boundary problem).")
  if (keep_fits) attr(out, "fits") <- fits
  out
}

# ---- SENSITIVITY ----------------------------------------------------------------------
# Refit under a variation and compare every linear coefficient function: the
# root-mean-square change over the index, and that change in units of the
# original standard error (averaged over the grid).
dance_fmer_sensitivity <- function(d, fit, predictors, interactions = list(), variants = c("k_half", "k_double", "re_scalar")) {
  base <- lapply(fit$code$terms$col[fit$code$terms$effect %in% c("tv_linear", "const_linear")],
                 function(cl) { b <- dance_fmer_band(fit, dance_fmer_coef_L(fit, cl), n_sim = 200)[[1]]; list(col = cl, b = b) })
  ut <- length(unique(d$.t))
  rows <- list()
  for (v in variants) {
    sp <- fit$spec; dd <- d; note <- ""
    if (v == "k_half") { sp$k_fixed <- max(4, round(sp$k_fixed / 2)); sp$k_mean <- max(4, round(sp$k_mean / 2)); note <- "basis dimensions halved" }
    if (v == "k_double") { sp$k_fixed <- min(ut - 1, sp$k_fixed * 2); sp$k_mean <- min(ut - 1, sp$k_mean * 2); note <- "basis dimensions doubled (capped)" }
    if (v == "re_scalar") { sp$random <- list(list(factor = ".id", type = "re", label = "participant")); note <- "participant random intercept only" }
    if (v == "re_none") { sp$random <- list(); note <- "no random effects" }
    if (v == "complete_curves") {
      per <- tapply(dd$.t, dd$.curve, function(x) length(unique(x)))
      keep <- names(per)[per >= 0.9 * ut]; dd <- dd[as.character(dd$.curve) %in% keep, , drop = FALSE]
      note <- sprintf("curves with at least 90%% of the index values only (%d of %d)", length(keep), length(per))
    }
    if (v == "drop_extreme") {
      r <- dance_fmer_residuals(fit, TRUE)$r; pr <- tapply(r^2, fit$data$.id, function(z) sqrt(mean(z)))
      cut <- stats::quantile(pr, .95); drop <- names(pr)[pr > cut]
      dd <- dd[!as.character(dd$.id) %in% drop, , drop = FALSE]
      note <- sprintf("the %d participants with the largest residual RMSE (top 5%%) left out", length(drop))
    }
    attr(dd, "fmer_time") <- attr(d, "fmer_time")
    f2 <- tryCatch(dance_fmer_fit(dd, sp, predictors, interactions), error = function(e) list(ok = FALSE, message = conditionMessage(e)))
    if (!isTRUE(f2$ok)) { rows[[length(rows) + 1]] <- data.frame(variant = v, description = note, coefficient = NA, rms_change = NA, change_in_se = NA, ok = FALSE); next }
    for (bb in base) {
      if (!bb$col %in% f2$code$terms$col) next
      e2 <- drop(dance_fmer_coef_L(f2, bb$col, t = fit$grid) %*% stats::coef(f2$model))
      dlt <- e2 - bb$b$est; w <- dance_fmer_trap(fit$grid)
      rows[[length(rows) + 1]] <- data.frame(variant = v, description = note, coefficient = bb$col,
                                             rms_change = sqrt(sum(w * dlt^2) / sum(w)),
                                             change_in_se = sum(w * abs(dlt) / bb$b$se) / sum(w), ok = TRUE)
    }
  }
  do.call(rbind, rows)
}

# Leave-one-participant-out influence: for each participant and each linear
# coefficient function, the mean over the index of (change / SE)^2 -- a
# functional analogue of a Cook-type distance. Nobody is excluded on it.
dance_fmer_influence <- function(d, fit, predictors, interactions = list(), max_participants = Inf, progress = NULL) {
  cols <- fit$code$terms$col[fit$code$terms$effect %in% c("tv_linear", "const_linear")]
  if (!length(cols)) return(NULL)
  base <- lapply(cols, function(cl) dance_fmer_band(fit, dance_fmer_coef_L(fit, cl), n_sim = 200)[[1]])
  ids <- levels(droplevels(d$.id))
  if (length(ids) > max_participants) ids <- ids[seq_len(max_participants)]
  w <- dance_fmer_trap(fit$grid)
  out <- lapply(seq_along(ids), function(i) {
    if (!is.null(progress)) progress(i / length(ids), ids[i])
    dd <- d[as.character(d$.id) != ids[i], , drop = FALSE]; attr(dd, "fmer_time") <- attr(d, "fmer_time")
    f2 <- tryCatch(dance_fmer_fit(dd, fit$spec, predictors, interactions), error = function(e) NULL)
    if (is.null(f2) || !isTRUE(f2$ok)) return(NULL)
    data.frame(participant = ids[i], coefficient = cols, influence = vapply(seq_along(cols), function(j) {
      e2 <- drop(dance_fmer_coef_L(f2, cols[j], t = fit$grid) %*% stats::coef(f2$model))
      sum(w * ((e2 - base[[j]]$est) / base[[j]]$se)^2) / sum(w)
    }, 0))
  })
  do.call(rbind, out)
}

# ---- PARTICIPANT BOOTSTRAP --------------------------------------------------------------
# Resample participants with replacement (a participant drawn twice enters as
# two participants), refit, and evaluate `extract(fit)` (a named list of curves
# on the ORIGINAL grid). Pointwise percentile limits and a simultaneous band
# from the bootstrap distribution of the maximum standardized deviation.
dance_fmer_bootstrap <- function(d, fitter, extract, B = 200, seed = 1, level = 0.95, progress = NULL) {
  ids <- levels(droplevels(d$.id))
  draws <- list(); fails <- 0L
  dance_with_seed(seed, {
    for (b in seq_len(B)) {
      if (!is.null(progress)) progress(b / B, sprintf("replicate %d", b))
      pick <- sample(ids, length(ids), replace = TRUE)
      parts <- lapply(seq_along(pick), function(j) {
        z <- d[as.character(d$.id) == pick[j], , drop = FALSE]
        z$.id <- paste0(pick[j], "#", j); z$.curve <- paste0(as.character(z$.curve), "#", j)
        if (".cluster" %in% names(z)) z$.cluster <- as.character(z$.cluster)
        z
      })
      db <- do.call(rbind, parts); db$.id <- factor(db$.id); db$.curve <- factor(db$.curve)
      attr(db, "fmer_time") <- attr(d, "fmer_time")
      f <- tryCatch(fitter(db), error = function(e) NULL)
      if (is.null(f) || !isTRUE(f$ok)) { fails <- fails + 1L; next }
      draws[[length(draws) + 1]] <- extract(f)
    }
  })
  if (length(draws) < 20) return(list(ok = FALSE, message = sprintf("Only %d of %d bootstrap fits succeeded.", length(draws), B)))
  nms <- names(draws[[1]])
  res <- lapply(stats::setNames(nms, nms), function(nm) {
    A <- do.call(rbind, lapply(draws, `[[`, nm))
    a <- (1 - level) / 2
    est <- colMeans(A); sdv <- apply(A, 2, stats::sd)
    M <- apply(abs(sweep(A, 2, est)) / ifelse(sdv > 0, sdv, NA), 1, max, na.rm = TRUE)
    crit <- stats::quantile(M, level, names = FALSE)
    data.frame(boot_mean = est, boot_sd = sdv, plo = apply(A, 2, stats::quantile, a), phi = apply(A, 2, stats::quantile, 1 - a),
               crit = crit)
  })
  list(ok = TRUE, curves = res, B = B, succeeded = length(draws), failed = fails, seed = seed,
       note = "Participant-level nonparametric bootstrap: participants resampled with replacement and the whole model refitted (smoothing parameters re-estimated). Percentile pointwise limits; simultaneous limits from the bootstrap maximum standardized deviation.")
}
