# ==============================================================================
# server/08s_helpers_fmer_fit.R -- FMER: the model, its fit, and inference
#
# ENGINE. Penalized-spline functional additive mixed models fitted with mgcv
# (Wood 2017): bam() by default (fast REML, discretized covariates: Wood, Goude
# & Shaw 2015; Wood et al. 2017), gam() where bam cannot fit the requested
# model (the Gaussian location-scale family). refund::pffr builds the same
# mgcv models through a functional-response formula interface (Scheipl, Staicu
# & Greven 2015); fitting the long-format additive model directly keeps every
# observation at its own time and avoids a dependency. Nothing is fitted by a
# different engine than the one reported.
#
# THE MODEL (identity link shown):
#   y_ij(t) = beta_0(t) + sum_p x_ijp beta_p(t) + sum_q z_ijq b_iq(t) + e_ij(t)
# Every functional coefficient is a penalized spline in t; random functions are
# factor-smooth interactions ("fs"): one penalized spline per level, sharing
# smoothing parameters, which IS a Gaussian random effect with a structured
# covariance (Wood 2017, sec. 7.7) -- not an unrestricted covariance estimator.
#
# EVERY LINEAR FIXED EFFECT is a coded column x (a continuous predictor after
# scaling, a contrast column of a factor, a product for an interaction) and
# enters as
#   x + s(t, by = x, pc = t_ref)          ("decomposed", the default)
# so that beta(t) = gamma + f(t), f(t_ref) = 0: the parametric gamma and the
# smooth f give a test of the CONSTANT part and of the TIME-VARYING part, and
# no constant difference is lost to a centering constraint. The complete
# effect beta(t) is tested by its simultaneous band (sup-t).
# ==============================================================================

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

# What each engine can do, and why not where it cannot. The app disables an
# option that the chosen engine cannot fit; it never switches engines silently.
DANCE_FMER_ENGINE_CAPS <- data.frame(
  capability = c("Irregularly sampled curves", "Functional random effects (factor-smooth)",
                 "Multiple grouping levels (nested)", "Crossed random effects",
                 "Non-Gaussian families (binomial, Poisson, negative binomial, Gamma, beta, ordinal)",
                 "AR(1) residuals (equally spaced)", "Continuous-time residual correlation",
                 "Heteroscedasticity (location-scale)", "Simultaneous confidence bands (coefficient simulation)",
                 "Covariance with smoothing-parameter uncertainty (Vc)", "Random-effect covariance extraction",
                 "Information criteria (ML refit)", "Double-penalty term selection"),
  bam = c("yes", "yes", "yes", "yes", "yes", "yes",
          "no: bam has AR(1) on equally spaced data only", "no: the location-scale family needs gam(); not offered yet in DANCE",
          "yes", "yes", "yes (from the factor-smooth penalties)", "yes", "yes"),
  gam = c("yes", "yes", "yes", "yes", "yes (ocat via gam as well)",
          "no: AR(1) is a bam() feature", "no", "engine: yes (gaulss); DANCE: not offered yet (its scale outputs are not implemented)",
          "yes", "yes", "yes (from the factor-smooth penalties)", "yes", "yes"),
  stringsAsFactors = FALSE)

# Defaults; every field can be set by the caller.
dance_fmer_spec <- function(...) {
  s <- list(family = "gaussian", rescale = 1, boundary = "none", bounds = NULL,
            bs = "tp", cyclic = FALSE, period = 24,
            k_mean = 10, k_fixed = 8, k_re = 5, k_nonlin = 6, k_int = 5,
            decompose = TRUE, random = list(list(factor = ".id", type = "fs", label = "participant")),
            engine = "bam", method = "fREML", discrete = TRUE, ar1 = FALSE, rho = 0,
            select = FALSE, scale_terms = character(0), conf = 0.95, n_sim = 10000L,
            seed = 20251213L, cov = "Vc", adjust = "holm", grid_n = 200L,
            nthreads = max(1L, min(8L, (parallel::detectCores() %||% 2L) - 1L)))
  a <- list(...)
  for (nm in names(a)) s[nm] <- list(a[[nm]])
  s
}

dance_fmer_family <- function(spec) {
  switch(spec$family,
    gaussian = stats::gaussian(), binomial = stats::binomial(), poisson = stats::poisson(),
    nb = mgcv::nb(), Gamma = stats::Gamma(link = "log"), betar = mgcv::betar(link = "logit", eps = 1e-12),
    ocat = mgcv::ocat(R = spec$n_categories %||% 3), gaulss = mgcv::gaulss(),
    stop("Unknown family: ", spec$family))
}

# The time-smooth term text.
dance_fmer_tsm <- function(spec, k, by = NULL, pc = NULL) {
  bs <- if (isTRUE(spec$cyclic)) "cc" else spec$bs
  paste0("s(.t, bs = '", bs, "', k = ", k,
         if (!is.null(by)) paste0(", by = ", by) else "",
         if (!is.null(pc)) paste0(", pc = ", format(pc, digits = 15)) else "", ")")
}

# The model formula, as text (the same text goes into the report and the script).
dance_fmer_formula <- function(spec, terms, t_ref = 0) {
  rhs <- dance_fmer_tsm(spec, spec$k_mean)
  for (i in seq_len(nrow(terms))) {
    col <- terms$col[i]; eff <- terms$effect[i]
    rhs <- c(rhs, switch(eff,
      tv_linear = if (isTRUE(spec$decompose)) c(col, dance_fmer_tsm(spec, spec$k_fixed, by = col, pc = t_ref))
                  else dance_fmer_tsm(spec, spec$k_fixed, by = col),
      const_linear = col,
      nonlin_const = sprintf("s(%s, k = %d)", col, spec$k_nonlin),
      nonlin_tv = c(sprintf("s(%s, k = %d)", col, spec$k_nonlin),
                    sprintf("ti(.t, %s, k = c(%d, %d)%s)", col, spec$k_int, spec$k_nonlin,
                            if (isTRUE(spec$cyclic)) ", bs = c('cc', 'tp')" else ""))))
  }
  xt <- if (isTRUE(spec$cyclic)) "cc" else if (spec$bs %in% c("cr", "tp")) spec$bs else "tp"
  for (r in spec$random %||% list()) {
    f <- r$factor
    rhs <- c(rhs, switch(r$type,
      fs = sprintf("s(.t, %s, bs = 'fs', k = %d, m = 1, xt = list(bs = '%s'))", f, spec$k_re, xt),
      fs_slope = sprintf("s(.t, %s, by = %s, bs = 'fs', k = %d, m = 1, xt = list(bs = '%s'))", f, r$var, spec$k_re, xt),
      re = sprintf("s(%s, bs = 're')", f),
      pcre = paste(sprintf("s(%s, .pc%d, bs = 're')", f, seq_len(r$npc %||% 0)), collapse = " + "),
      re_t = sprintf("s(%s, .t, bs = 're')", f),
      re_slope = sprintf("s(%s, %s, bs = 're')", f, r$var)))
  }
  rhs <- c(rhs, spec$extra_terms %||% character(0))
  paste(".y ~", paste(rhs, collapse = " + "))
}

# The scale formula of a location-scale model (log sd as a function of t and
# the chosen coded columns).
dance_fmer_scale_formula <- function(spec, terms) {
  rhs <- dance_fmer_tsm(spec, max(4, spec$k_fixed - 2))
  for (col in terms$col[terms$predictor %in% spec$scale_terms])
    rhs <- c(rhs, col, dance_fmer_tsm(spec, max(4, spec$k_fixed - 2), by = col, pc = 0))
  paste("~", paste(rhs, collapse = " + "))
}

# Run with a seed and leave the caller's random stream as it was.
dance_with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  } else on.exit(if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# ---- FIT --------------------------------------------------------------------------
# d: the long frame with .t (dance_fmer_time); predictors, interactions: see
# dance_fmer_code. Returns ok = FALSE with the reasons when the design does not
# allow the model; never a partial fit presented as a result.
dance_fmer_fit <- function(d, spec, predictors = list(), interactions = list(), code = NULL) {
  t0 <- proc.time()[["elapsed"]]
  tinfo <- attr(d, "fmer_time")
  # participants with a missing predictor value are left out, and said so
  # (never dropped silently by the engine)
  cc <- dance_fmer_complete(d, vapply(predictors, `[[`, "", "name"))
  d <- cc$data; attr(d, "fmer_time") <- tinfo
  for (f in c(".id", ".curve", ".cluster", ".scenario")) if (f %in% names(d)) d[[f]] <- droplevels(factor(d[[f]]))
  if (is.null(code)) code <- dance_fmer_code(d, predictors, interactions)
  d <- code$data
  attr(d, "fmer_time") <- tinfo
  # outcome transformations: stated, recorded, never silent
  y_raw <- d$.y
  if (is.finite(spec$rescale %||% 1) && (spec$rescale %||% 1) != 1) d$.y <- d$.y / spec$rescale
  if (identical(spec$family, "betar") && identical(spec$boundary, "squeeze")) {
    n <- nrow(d); d$.y <- (d$.y * (n - 1) + 0.5) / n
  }
  for (f in c(".id", ".curve", ".cluster", ".scenario")) if (f %in% names(d)) d[[f]] <- droplevels(factor(d[[f]]))
  chk <- dance_fmer_check(d, spec, code)
  if (identical(spec$family, "gaulss"))
    chk$errors <- c(chk$errors, paste("The Gaussian location-scale model is not available yet: its scale outputs (residual SD functions,",
                                      "scale coefficients, variance ratios) are not implemented, and it is not offered rather than reported partially."))
  if (length(chk$errors))
    return(list(ok = FALSE, message = paste(chk$errors, collapse = " "), errors = chk$errors,
                warnings = chk$warnings, spec = spec, code = code))
  t_ref <- min(d$.t)
  form <- dance_fmer_formula(spec, code$terms, t_ref = t_ref)
  fam <- dance_fmer_family(spec)
  engine <- if (identical(spec$family, "gaulss")) "gam" else spec$engine
  knots <- if (isTRUE(spec$cyclic)) list(.t = c(min(d$.t), min(d$.t) + spec$period)) else NULL
  if (isTRUE(spec$cyclic) && diff(range(d$.t)) > spec$period + 1e-8)
    return(list(ok = FALSE, message = sprintf(paste("A cyclic basis forces the function to join up after one period (%g),",
      "but the data span %.3g. Use a non-cyclic basis, or the hybrid mode for periodic components within a non-cyclic model."),
      spec$period, diff(range(d$.t))), spec = spec, code = code))
  # AR(1): observations ordered by curve and index, a new series at each curve
  if (isTRUE(spec$ar1)) {
    d <- d[order(d$.curve, d$.t), , drop = FALSE]
    d$.ar_start <- !duplicated(d$.curve)
  }
  attr(d, "fmer_time") <- tinfo
  wrn <- character(0)
  # FPC-basis random functions ("pcre", as refund::pffr; Scheipl, Staicu &
  # Greven 2015): eigenfunctions of the residual curves of a fit without
  # random functions, then independent random scores on each. TWO-STEP: the
  # eigenfunctions are estimated first and then held fixed.
  pcre <- NULL
  if (any(vapply(spec$random %||% list(), function(r) identical(r$type, "pcre"), logical(1)))) {
    pcre <- dance_fmer_pcre_basis(d, spec, code)
    if (!isTRUE(pcre$ok)) return(list(ok = FALSE, message = pcre$message, spec = spec, code = code))
    for (k in seq_len(pcre$npc)) d[[paste0(".pc", k)]] <- pcre$fun[[k]](d$.t)
    spec$random <- lapply(spec$random, function(r) { if (identical(r$type, "pcre")) r$npc <- pcre$npc; r })
    form <- dance_fmer_formula(spec, code$terms, t_ref = t_ref)
  }
  fml <- stats::as.formula(form)
  if (identical(spec$family, "gaulss")) fml <- list(fml, stats::as.formula(dance_fmer_scale_formula(spec, code$terms)))
  m <- withCallingHandlers(tryCatch(
    if (engine == "bam") {
      args <- list(formula = fml, data = d, family = fam, method = spec$method,
                   discrete = isTRUE(spec$discrete) && identical(spec$method, "fREML"),
                   select = isTRUE(spec$select), knots = knots, nthreads = spec$nthreads %||% 1L)
      if (isTRUE(spec$ar1)) { args$rho <- spec$rho; args$AR.start <- d$.ar_start }
      do.call(mgcv::bam, args)
    } else {
      mgcv::gam(fml, data = d, family = fam, method = if (spec$method == "fREML") "REML" else spec$method,
                select = isTRUE(spec$select), knots = knots)
    }, error = function(e) e),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (!grepl("repeated 1-d smooths of same variable|openMP not available", msg)) wrn <<- c(wrn, msg)
      invokeRestart("muffleWarning")
    })
  if (inherits(m, "error"))
    return(list(ok = FALSE, message = paste("The model could not be fitted:", conditionMessage(m)),
                spec = spec, code = code, formula = form, warnings = c(chk$warnings, wrn)))
  conv <- if (!is.null(m$converged)) isTRUE(m$converged) else TRUE
  if (!all(is.finite(stats::coef(m))) || !conv)
    return(list(ok = FALSE, message = "The fit did not converge; no result is reported. Simplify the model (fewer terms, smaller bases).",
                spec = spec, code = code, formula = form, warnings = c(chk$warnings, wrn)))
  # which coefficients are random effects
  is_re <- vapply(m$smooth, function(s) inherits(s, c("fs.interaction", "random.effect")), logical(1))
  re_cols <- unlist(lapply(m$smooth[is_re], function(s) s$first.para:s$last.para))
  fixed <- rep(TRUE, length(stats::coef(m))); fixed[re_cols] <- FALSE
  V <- if (identical(spec$cov, "Vc") && !is.null(m$Vc)) m$Vc else m$Vp
  grid <- seq(min(d$.t), max(d$.t), length.out = spec$grid_n %||% 200)
  fit <- list(ok = TRUE, model = m, spec = spec, code = code, formula = form, data = d,
              predictors = predictors, interactions = interactions,
              y_raw = y_raw, time = tinfo, engine = engine, family = fam, grid = grid, t_ref = t_ref,
              fixed = fixed, re_smooths = which(is_re), V = V, pcre = pcre,
              V_label = if (identical(spec$cov, "Vc") && !is.null(m$Vc))
                "Vc: the Bayesian posterior covariance corrected for smoothing-parameter uncertainty"
                else "Vp: the Bayesian posterior covariance, conditional on the smoothing parameters",
              summary = dance_fmer_data_summary(d), warnings = unique(c(chk$warnings, wrn)),
              seconds = proc.time()[["elapsed"]] - t0,
              versions = c(R = as.character(getRversion()), mgcv = as.character(utils::packageVersion("mgcv"))))
  nonest <- names(stats::coef(m))[fixed & diag(V) <= 0]
  if (length(nonest))
    return(list(ok = FALSE, spec = spec, code = code, formula = form, warnings = c(cc$note, chk$warnings, wrn),
                message = sprintf(paste("The data cannot determine part of this model (%s): usually two predictors that coincide,",
                                        "or a category with too few participants. Remove or merge them and fit again."), paste(nonest, collapse = ", "))))
  fit$warnings <- unique(c(cc$note, fit$warnings, dance_fmer_status_warnings(fit)))
  fit$excluded <- cc$excluded
  fit
}

# Numerical status a reader must know about.
dance_fmer_status_warnings <- function(fit) {
  m <- fit$model; w <- character(0)
  r <- m$rank %||% NA; p <- length(stats::coef(m))
  if (is.finite(r) && r < p) w <- c(w, sprintf("The model matrix is rank deficient (rank %d of %d coefficients): some terms are not identifiable from these data.", r, p))
  nonest <- names(stats::coef(m))[fit$fixed & diag(fit$V) <= 0]
  if (length(nonest)) w <- c(w, sprintf("Not estimable from these data (held at zero by the engine): %s. Usually a predictor category that coincides with another one, or with no participants left.",
                                        paste(nonest, collapse = ", ")))
  Vf <- fit$V[fit$fixed, fit$fixed, drop = FALSE]
  ev <- tryCatch(min(eigen(Vf, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA)
  if (is.finite(ev) && ev <= 0) w <- c(w, "The covariance of the fixed effects is not positive definite.")
  sp <- m$sp
  if (length(sp) && any(sp > 1e10))
    w <- c(w, sprintf("Smoothing parameter(s) at the upper bound (%s): those terms are penalized to their simplest form (e.g. a random variance near zero).",
                      paste(names(sp)[sp > 1e10], collapse = ", ")))
  w
}

# ---- PREDICTION ---------------------------------------------------------------------
# New data for the model: the grid, the coded predictor values, and each random
# factor at its first level (their columns are dropped from population
# predictions anyway).
dance_fmer_newdata <- function(fit, values = list(), t = fit$grid, others = "mean", coded = NULL) {
  nd <- data.frame(.t = t)
  cv <- coded %||% dance_fmer_scenario(fit$code, values, others)
  for (nm in names(cv)) nd[[nm]] <- rep(cv[[nm]], length.out = nrow(nd))
  for (f in c(".id", ".curve", ".cluster", ".scenario"))
    if (f %in% names(fit$data)) nd[[f]] <- factor(levels(fit$data[[f]])[1], levels = levels(fit$data[[f]]))
  for (r in fit$spec$random %||% list()) if (!is.null(r$var) && is.null(nd[[r$var]])) nd[[r$var]] <- 0
  if (!is.null(fit$pcre)) for (k in seq_len(fit$pcre$npc)) nd[[paste0(".pc", k)]] <- fit$pcre$fun[[k]](nd$.t)
  if (!is.null(fit$hybrid)) nd <- fit$hybrid$newdata(nd)
  nd
}

# Linear-predictor matrix for new data; random-effect columns zeroed unless
# `random` (population vs conditional).
dance_fmer_X <- function(fit, nd, random = FALSE) {
  X <- if (!is.null(fit$hybrid)) fit$hybrid$lpmatrix(fit, nd) else
    stats::predict(fit$model, newdata = nd, type = "lpmatrix")
  if (is.list(X) && !is.matrix(X)) X <- X[[1]]
  if (!random) X[, !fit$fixed] <- 0
  X
}

# A coefficient function: the change in the linear predictor for a one-unit
# change of a coded column, all else held. Exact for every linear term.
dance_fmer_coef_L <- function(fit, col, t = fit$grid) {
  base <- dance_fmer_scenario(fit$code, list(), "reference")
  base[] <- lapply(base, function(v) 0)
  one <- base; one[[col]] <- 1
  dance_fmer_X(fit, dance_fmer_newdata(fit, t = t, coded = one)) -
    dance_fmer_X(fit, dance_fmer_newdata(fit, t = t, coded = base))
}

# ---- SIMULTANEOUS INFERENCE ----------------------------------------------------------
# For each L (grid x coefficients): estimate L theta, its SE from V, pointwise
# limits, and the simultaneous band from the maximum standardized deviation of
# simulated coefficient draws (Ruppert, Wand & Carroll 2003; Marra & Wood 2012):
#   theta* ~ N(0, V);  M = max_t |L(t) theta*| / SE(t);  c = quantile(M, level)
# `joint` uses one maximum across all the Ls (a family of functions). The
# sup-t p-value is P(M >= max_t |est/SE|): a test that the function is zero on
# the whole grid. Coverage is for the finite evaluation grid; the covariance is
# the approximate Bayesian one (fit$V_label says whether it includes
# smoothing-parameter uncertainty).
# `inv` transforms to the response scale (simulation-based then).
dance_fmer_band <- function(fit, Ls, level = fit$spec$conf %||% 0.95, n_sim = fit$spec$n_sim %||% 10000,
                            seed = fit$spec$seed %||% 1, joint = FALSE, ref = 0, inv = NULL) {
  if (is.matrix(Ls)) Ls <- list(Ls)
  theta <- stats::coef(fit$model)
  used <- which(Reduce(`|`, lapply(Ls, function(L) colSums(abs(L)) > 0)))
  if (!length(used)) used <- 1L
  Vs <- fit$V[used, used, drop = FALSE]
  draws <- dance_with_seed(seed, dance_fmer_rmvn(n_sim, Vs))
  if (!is.matrix(draws)) draws <- matrix(draws, ncol = length(used))
  z <- stats::qnorm(1 - (1 - level) / 2)
  res <- lapply(Ls, function(L) {
    Lu <- L[, used, drop = FALSE]; eta <- drop(Lu %*% theta[used])
    sim <- Lu %*% t(draws)                       # grid x n_sim deviations
    if (is.null(inv)) {
      se <- sqrt(pmax(rowSums((Lu %*% Vs) * Lu), 0))
      list(est = eta, se = se, sim = sim / ifelse(se > 0, se, NA), dev = NULL)
    } else {
      est <- inv(eta); simr <- inv(eta + sim)
      se <- apply(simr, 1, stats::sd)
      list(est = est, se = se, sim = (simr - est) / ifelse(se > 0, se, NA))
    }
  })
  mx <- function(r) apply(abs(r$sim), 2, max, na.rm = TRUE)
  if (joint) {
    M <- do.call(pmax, lapply(res, mx)); crit_all <- stats::quantile(M, level, names = FALSE)
  }
  lapply(res, function(r) {
    Mi <- if (joint) M else mx(r)
    crit <- if (joint) crit_all else stats::quantile(Mi, level, names = FALSE)
    obs <- max(abs((r$est - (if (is.null(inv)) ref else ref)) / r$se), na.rm = TRUE)
    data.frame(est = r$est, se = r$se, plo = r$est - z * r$se, phi = r$est + z * r$se,
               slo = r$est - crit * r$se, shi = r$est + crit * r$se) -> out
    attr(out, "crit") <- crit; attr(out, "p_sup") <- mean(Mi >= obs); attr(out, "n_sim") <- n_sim
    attr(out, "joint") <- joint
    out
  })
}

# ---- FUNCTIONAL EFFECT SIZES ---------------------------------------------------------
# Trapezoid weights that respect the spacing of the grid.
dance_fmer_trap <- function(t) {
  n <- length(t); if (n < 2) return(1)
  dt <- diff(t); w <- numeric(n)
  w[1] <- dt[1] / 2; w[n] <- dt[n - 1] / 2
  if (n > 2) w[2:(n - 1)] <- (dt[1:(n - 2)] + dt[2:(n - 1)]) / 2
  w
}

# IMD, IAD, RMSFD and the maximum |difference| of a difference curve, over the
# whole grid or a window. All averages are integrals divided by the domain
# length (not means of grid values).
dance_fmer_effect_sizes <- function(t, est, window = NULL) {
  if (!is.null(window)) { k <- t >= window[1] & t <= window[2]; t <- t[k]; est <- est[k] }
  if (length(t) < 2) return(NULL)
  w <- dance_fmer_trap(t); T <- sum(w); i <- which.max(abs(est))
  data.frame(IMD = sum(w * est) / T, IAD = sum(w * abs(est)) / T, RMSFD = sqrt(sum(w * est^2) / T),
             max_abs = abs(est[i]), max_sign = sign(est[i]), max_at = t[i])
}

# Regions where the band excludes `ref`, with linearly interpolated boundaries.
dance_fmer_intervals <- function(t, est, lo, hi, ref = 0) {
  above <- lo > ref; below <- hi < ref
  out <- list()
  for (dir in c("above", "below")) {
    s <- if (dir == "above") above else below
    s[is.na(s)] <- FALSE
    if (!any(s)) next
    r <- rle(s); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    for (j in which(r$values)) {
      a <- starts[j]; b <- ends[j]
      g <- if (dir == "above") lo - ref else ref - hi        # > 0 inside
      cross <- function(i1, i2) t[i1] + (t[i2] - t[i1]) * (0 - g[i1]) / (g[i2] - g[i1])
      ta <- if (a > 1) cross(a - 1, a) else t[a]
      tb <- if (b < length(t)) cross(b, b + 1) else t[b]
      k <- a:b
      out[[length(out) + 1]] <- data.frame(start = ta, end = tb, direction = if (dir == "above") "positive" else "negative",
                                           width = tb - ta, mean_est = mean(est[k]),
                                           max_est = est[k][which.max(abs(est[k]))])
    }
  }
  if (!length(out)) return(data.frame(start = numeric(0), end = numeric(0), direction = character(0),
                                      width = numeric(0), mean_est = numeric(0), max_est = numeric(0)))
  o <- do.call(rbind, out); o[order(o$start), , drop = FALSE]
}

# Equivalence (descriptive): where the (1 - 2 alpha) simultaneous band lies
# inside [-margin, margin]. Not a calibrated functional equivalence test.
dance_fmer_equivalence <- function(fit, L, margin, alpha = 0.05) {
  b <- dance_fmer_band(fit, L, level = 1 - 2 * alpha)[[1]]
  inside <- b$slo > -margin & b$shi < margin
  list(band = b, inside = inside, intervals = dance_fmer_intervals(fit$grid, b$est,
       ifelse(inside, 1, -1), ifelse(inside, 1, -1), ref = 0), level = 1 - 2 * alpha, margin = margin)
}

# ---- GLOBAL TESTS -----------------------------------------------------------------------
# One row per test, for every predictor:
#   constant part      the parametric gamma (Wald t; F for several columns)
#   time-varying part  the smooth f(t) with f(t_ref) = 0 (Wood 2013 test)
#   complete effect    beta(t) = 0 at every grid point: sup-t from the
#                      simultaneous band (joint over a factor's columns)
#   nonlinear terms    s(x) and ti(t, x) (Wood 2013 tests)
dance_fmer_tests <- function(fit, adjust = fit$spec$adjust %||% "holm") {
  m <- fit$model; sm <- summary(m, re.test = FALSE); st <- sm$s.table; pt <- sm$p.table
  # known-scale families (Poisson, binomial) report chi-square and z, not F and t
  scol <- if ("F" %in% colnames(st)) "F" else "Chi.sq"
  stest <- if (scol == "F") "Wood F" else "Wood chi-square"; ptest <- if (grepl("z", colnames(pt)[3])) "Wald z" else "Wald t"
  tt <- fit$code$terms; rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
  for (pred in unique(tt$predictor)) {
    sub <- tt[tt$predictor == pred, , drop = FALSE]
    lin <- sub[sub$effect %in% c("tv_linear", "const_linear"), , drop = FALSE]
    if (nrow(lin)) {
      cols <- lin$col[lin$col %in% rownames(pt)]
      if (length(cols) == 1) {
        add(predictor = pred, component = "constant part", test = ptest, statistic = pt[cols, 3],
            edf = 1, ref_df = NA_real_, p = pt[cols, 4])
      } else if (length(cols) > 1) {
        ix <- match(cols, names(stats::coef(m)))         # V may carry no dimnames
        b <- stats::coef(m)[ix]; Vb <- fit$V[ix, ix]
        # generalized inverse on the estimable directions (a coefficient the
        # data cannot determine has zero variance and is left out of the df)
        e <- eigen(Vb, symmetric = TRUE); keep <- e$values > 1e-10 * max(e$values)
        x2 <- sum((drop(crossprod(e$vectors[, keep, drop = FALSE], b)))^2 / e$values[keep])
        add(predictor = pred, component = "constant part", test = "Wald chi-square", statistic = x2,
            edf = sum(keep), ref_df = NA_real_, p = stats::pchisq(x2, sum(keep), lower.tail = FALSE))
      }
      for (j in seq_len(nrow(lin))) if (lin$effect[j] == "tv_linear") {
        lab <- paste0("s(.t):", lin$col[j])
        if (lab %in% rownames(st))
          add(predictor = pred, component = if (nrow(lin) > 1) paste("time-varying part,", lin$level[j] %||% lin$label[j]) else "time-varying part",
              test = stest, statistic = st[lab, scol], edf = st[lab, "edf"], ref_df = st[lab, "Ref.df"], p = st[lab, "p-value"])
      }
      Ls <- lapply(lin$col, function(cl) dance_fmer_coef_L(fit, cl))
      b <- dance_fmer_band(fit, Ls, joint = length(Ls) > 1)
      add(predictor = pred, component = "complete effect", test = if (length(Ls) > 1) "joint sup-t" else "sup-t",
          statistic = max(vapply(b, function(z) max(abs(z$est / z$se), na.rm = TRUE), 0)),
          edf = NA_real_, ref_df = NA_real_, p = attr(b[[1]], "p_sup"))
    }
    nl <- sub[sub$effect %in% c("nonlin_const", "nonlin_tv"), , drop = FALSE]
    for (j in seq_len(nrow(nl))) {
      for (lab in c(paste0("s(", nl$col[j], ")"), paste0("ti(.t,", nl$col[j], ")")))
        if (lab %in% rownames(st))
          add(predictor = pred, component = if (startsWith(lab, "ti")) "nonlinear x time (time-varying)" else "nonlinear, time-constant",
              test = stest, statistic = st[lab, scol], edf = st[lab, "edf"], ref_df = st[lab, "Ref.df"], p = st[lab, "p-value"])
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  # multiplicity across predictors, within each kind of test
  out$p_adj <- NA_real_
  for (cmp in unique(out$component)) {
    k <- out$component == cmp
    out$p_adj[k] <- if (identical(adjust, "none")) out$p[k] else stats::p.adjust(out$p[k], adjust)
  }
  out$adjust <- adjust
  out
}

# The smooth terms that are not predictors: the mean function and the random
# effects, with their edf.
dance_fmer_smooth_table <- function(fit) {
  m <- fit$model; st <- summary(m, re.test = FALSE)$s.table
  sp <- m$sp
  out <- do.call(rbind, lapply(seq_along(m$smooth), function(i) {
    s <- m$smooth[[i]]
    lab <- s$label
    sps <- if (!is.null(s$first.sp) && length(sp)) sp[s$first.sp:s$last.sp] else NA
    data.frame(term = lab,
               kind = if (inherits(s, "fs.interaction")) "random function" else if (inherits(s, "random.effect")) "random effect"
                      else "smooth", basis = class(s)[1], k = s$bs.dim,
               edf = if (lab %in% rownames(st)) st[lab, "edf"] else NA_real_,
               smoothing = paste(signif(sps, 3), collapse = ", "), stringsAsFactors = FALSE)
  }))
  kc <- tryCatch(mgcv::k.check(m, subsample = 5000, n.rep = 200), error = function(e) NULL)
  out$k_index <- NA_real_; out$k_p <- NA_real_
  if (!is.null(kc)) {
    i <- match(out$term, rownames(kc)); ok <- !is.na(i)
    out$k_index[ok] <- kc[i[ok], "k-index"]; out$k_p[ok] <- kc[i[ok], "p-value"]
  }
  out
}

# Concurvity of the fixed smooths (worst case, mgcv::concurvity).
dance_fmer_concurvity <- function(fit) {
  cc <- tryCatch(mgcv::concurvity(fit$model, full = TRUE), error = function(e) NULL)
  if (is.null(cc)) return(NULL)
  data.frame(term = colnames(cc), worst = cc["worst", ], observed = cc["observed", ], estimate = cc["estimate", ],
             stringsAsFactors = FALSE)
}

# ---- FITTED VALUES AND EXPLAINED VARIANCE ----------------------------------------------
dance_fmer_re_labels <- function(fit) vapply(fit$model$smooth[fit$re_smooths], function(s) s$label, "")

# Population (fixed effects only) and conditional predictions at the data.
dance_fmer_fitted <- function(fit, type = "link") {
  m <- fit$model
  pop <- if (length(fit$re_smooths)) stats::predict(m, newdata = fit$data, type = type, exclude = dance_fmer_re_labels(fit))
         else stats::predict(m, newdata = fit$data, type = type)
  cond <- stats::predict(m, newdata = fit$data, type = type)
  if (is.matrix(pop)) pop <- pop[, 1]; if (is.matrix(cond)) cond <- cond[, 1]
  list(population = as.numeric(pop), conditional = as.numeric(cond))
}

# R^2(t) and the integrated R^2 = 1 - int SSE / int SST (NOT a mean of the
# local values), for the population and the conditional predictions, on the
# model's response scale. Index values are binned when there are many.
dance_fmer_r2 <- function(fit, max_bins = 60) {
  f <- dance_fmer_fitted(fit, "response"); y <- fit$data$.y; t <- fit$data$.t
  ut <- sort(unique(t))
  bin <- if (length(ut) <= max_bins) match(t, ut) else
    as.integer(cut(t, unique(stats::quantile(t, seq(0, 1, length.out = max_bins + 1))), include.lowest = TRUE))
  tb <- tapply(t, bin, mean)
  one <- function(yhat) {
    sse <- tapply((y - yhat)^2, bin, sum); sst <- tapply((y - stats::ave(y, bin))^2, bin, sum)
    w <- dance_fmer_trap(as.numeric(tb))
    list(t = as.numeric(tb), r2 = 1 - as.numeric(sse / sst),
         integrated = 1 - sum(w * sse) / sum(w * sst))
  }
  p <- one(f$population); c <- one(f$conditional)
  list(t = p$t, population = p$r2, conditional = c$r2,
       integrated_population = p$integrated, integrated_conditional = c$integrated,
       rmse_population = sqrt(mean((y - f$population)^2)), rmse_conditional = sqrt(mean((y - f$conditional)^2)),
       mae_population = mean(abs(y - f$population)), mae_conditional = mean(abs(y - f$conditional)))
}

# ---- RESIDUALS ------------------------------------------------------------------------
# Gaussian: response residuals. Otherwise randomized quantile residuals (Dunn &
# Smyth 1996) for the families whose CDF is available here, else deviance
# residuals; the type is returned with them.
dance_fmer_residuals <- function(fit, conditional = TRUE, seed = fit$spec$seed %||% 1) {
  m <- fit$model; y <- fit$data$.y
  mu <- if (conditional) dance_fmer_fitted(fit, "response")$conditional else dance_fmer_fitted(fit, "response")$population
  fam <- fit$spec$family
  if (fam == "gaussian") return(list(r = y - mu, type = "response residuals (observed minus fitted)"))
  if (fam %in% c("poisson", "binomial", "nb", "Gamma", "betar")) {
    r <- dance_with_seed(seed, {
      u <- switch(fam,
        poisson = { a <- stats::ppois(y - 1, mu); b <- stats::ppois(y, mu); stats::runif(length(y), a, b) },
        binomial = { a <- stats::pbinom(y - 1, 1, mu); b <- stats::pbinom(y, 1, mu); stats::runif(length(y), a, b) },
        nb = { th <- m$family$getTheta(TRUE); a <- stats::pnbinom(y - 1, size = th, mu = mu); b <- stats::pnbinom(y, size = th, mu = mu); stats::runif(length(y), a, b) },
        Gamma = { sh <- 1 / m$sig2; stats::pgamma(y, shape = sh, rate = sh / mu) },
        betar = { ph <- m$family$getTheta(TRUE); stats::pbeta(y, mu * ph, (1 - mu) * ph) })
      stats::qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
    })
    return(list(r = r, type = "randomized quantile residuals (Dunn & Smyth 1996)"))
  }
  list(r = stats::residuals(m, type = "deviance"), type = "deviance residuals")
}

# Residual curves on the recorded index values, as a curves x times matrix,
# when the curves share their sampling times (NULL otherwise).
dance_fmer_residual_matrix <- function(fit, conditional = TRUE) {
  if (!isTRUE(fit$summary$common_grid) && fit$summary$n_unique_t > 200) return(NULL)
  r <- dance_fmer_residuals(fit, conditional)$r
  ut <- sort(unique(fit$data$.t))
  M <- matrix(NA_real_, nlevels(fit$data$.curve), length(ut), dimnames = list(levels(fit$data$.curve), NULL))
  M[cbind(as.integer(fit$data$.curve), match(fit$data$.t, ut))] <- r
  list(M = M, t = ut)
}

# Lag correlation of the residuals within curves (lags in index steps; the
# curve boundaries are respected).
dance_fmer_residual_acf <- function(fit, max_lag = 10) {
  r <- dance_fmer_residuals(fit, TRUE)$r
  o <- order(fit$data$.curve, fit$data$.t); r <- r[o]; cu <- fit$data$.curve[o]
  r <- r - mean(r)
  vapply(seq_len(max_lag), function(L) {
    same <- c(cu[-(1:L)] == cu[seq_len(length(cu) - L)])
    sum(r[-(1:L)][same] * r[seq_len(length(r) - L)][same]) / sum(r^2) * length(r) / sum(same)
  }, 0)
}

# The eigenfunctions for FPC-basis random functions: a fit with the same fixed
# effects and no random effects, its residual curves averaged within each level
# of the grouping factor, their covariance on the shared index values, and the
# leading eigenfunctions (enough for `pcre_var` of the variance, at most
# `pcre_max`), interpolated linearly between index values.
dance_fmer_pcre_basis <- function(d, spec, code) {
  r1 <- Filter(function(r) identical(r$type, "pcre"), spec$random)[[1]]
  sp0 <- spec; sp0$random <- list(); sp0$family <- "gaussian"
  f0 <- tryCatch(mgcv::bam(stats::as.formula(dance_fmer_formula(sp0, code$terms, t_ref = min(d$.t))),
                           data = d, method = "fREML", discrete = TRUE), error = function(e) e)
  if (inherits(f0, "error")) return(list(ok = FALSE, message = paste("The first step of the FPC random effects failed:", conditionMessage(f0))))
  ut <- sort(unique(d$.t))
  if (length(ut) > 200) return(list(ok = FALSE, message = "FPC-basis random functions need curves on shared index values (at most 200)."))
  g <- factor(d[[r1$factor]])
  res <- stats::residuals(f0, type = "response")
  M <- tapply(res, list(g, factor(d$.t, levels = ut)), mean)
  if (mean(is.finite(M)) < 0.8)
    return(list(ok = FALSE, message = "FPC-basis random functions need curves observed at mostly the same index values (80% coverage or more)."))
  K <- stats::cov(M, use = "pairwise.complete.obs")
  e <- dance_fmer_eigen(K, ut, n_comp = spec$pcre_max %||% 6)
  hit <- which(e$cumulative >= (spec$pcre_var %||% 0.95))
  npc <- min(if (length(hit)) hit[1] else length(e$values), length(e$values))
  fun <- lapply(seq_len(npc), function(k) { ph <- e$functions[, k]; force(ph); function(t) stats::approx(ut, ph, xout = t, rule = 2)$y })
  list(ok = TRUE, npc = npc, eigen = e, fun = fun, t = ut, share = e$share[seq_len(npc)])
}

# The number of coefficients a specification implies, and a warning when the
# fit will be slow (penalized least squares cost grows with the cube of it).
dance_fmer_complexity <- function(d, spec, n_terms = 0) {
  p <- spec$k_mean + n_terms * (spec$k_fixed + 1)
  for (r in spec$random %||% list()) {
    nl <- if (r$factor %in% names(d)) nlevels(droplevels(factor(d[[r$factor]]))) else 0
    p <- p + nl * switch(r$type, fs = spec$k_re, fs_slope = spec$k_re, pcre = spec$pcre_max %||% 6, 1)
  }
  list(coefficients = p,
       warning = if (p > 2500) sprintf(paste("About %d coefficients: the fit may take several minutes (its cost grows with the cube of this number).",
                                             "A smaller random-function basis, FPC random effects with fewer components, or a scalar random intercept is faster."), round(p)) else NULL)
}

# Normal draws with covariance V, valid also when V is only positive
# semi-definite (a coefficient with zero variance gets zero draws).
dance_fmer_rmvn <- function(n, V) {
  e <- eigen(V, symmetric = TRUE)
  R <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = length(e$values))
  matrix(stats::rnorm(n * ncol(V)), n) %*% t(R)
}

# Complete cases on the predictors: blank cells are missing; participants with
# a missing predictor value are left out, with a note saying how many.
dance_fmer_complete <- function(d, names) {
  names <- intersect(names, names(d))
  if (!length(names)) return(list(data = d, note = NULL, excluded = character(0)))
  miss <- rep(FALSE, nrow(d))
  for (nm in names) {
    v <- d[[nm]]
    if (is.character(v) || is.factor(v)) {
      blank <- !is.na(v) & !nzchar(trimws(as.character(v)))
      if (any(blank)) { v[blank] <- NA; d[[nm]] <- if (is.factor(v)) droplevels(v) else v }
    }
    miss <- miss | is.na(d[[nm]])
  }
  if (!any(miss)) return(list(data = d, note = NULL, excluded = character(0)))
  bad <- unique(as.character(d$.id[miss]))
  out <- d[!as.character(d$.id) %in% bad, , drop = FALSE]
  by_var <- vapply(names, function(nm) length(unique(as.character(d$.id[is.na(d[[nm]])]))), 0)
  list(data = out, excluded = bad,
       note = sprintf("%d participant(s) left out for a missing predictor value (%s); %d analysed.",
                      length(bad), paste(sprintf("%s: %d", names[by_var > 0], by_var[by_var > 0]), collapse = ", "),
                      length(unique(as.character(out$.id)))))
}
