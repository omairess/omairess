# ==============================================================================
# server/08v_helpers_fmer_hybrid.R -- HYBRID PARAMETRIC-FUNCTIONAL REGRESSION
#
#   y_i(t) = H(t; theta) + sum_p x_ip [ H_p(t; theta_p) + f_p(t) ] + f_0(t) + b_i(t) + e_i(t)
#
# H is the app's own parametric trajectory (server/08d_helpers_traj.R,
# dance_traj_basis: intercept, the non-periodic trend -- linear, log or
# saturating 1 - exp(-(t - t0)/tau) with tau held fixed -- and the Fourier
# pairs c_h = cos(2 pi h (t - t0)/P), s_h = sin(...)), so amplitudes and
# acrophases mean what they mean on the cosinor tab. H_p are predictor-specific
# parametric differences (x times every parametric column).
#
# IDENTIFIABILITY. The functional corrections f_0 and f_p must not reproduce
# what the parametric part can. Their spline basis B is projected off the
# parametric design P (with observation weights W):
#   B_perp = [I - P (P'WP)^- P'W] B,
# then reduced to its numerically non-null directions (an eigen rank check),
# and the spline penalty is carried into that subspace. A correction is
# therefore what the parametric trajectory CANNOT represent on these data.
# With tau fixed this is exact; nothing here makes a jointly estimated
# nonlinear tau identifiable -- tau is either held at a stated value or
# profiled by maximum likelihood and then held (its uncertainty is not
# propagated).
#
# STRATEGIES:
#   joint     parametric and functional parts in one penalized fit (default)
#   offset    two-stage: the parametric fit's population prediction is an
#             offset for an FMER fit (exploratory; stage-1 uncertainty not
#             propagated unless bootstrapped)
#   residual  two-stage: FMER on the residuals of the parametric fit (same caveat)
# ==============================================================================

dance_fmer_hybrid_spec <- function(...) {
  s <- list(period = 24, n_harmonics = 1, trend = "none", tau = NULL, tau_grid = NULL, t0 = NULL,
            by_predictor = TRUE, correction = TRUE, correction_by = TRUE, k_corr = 12,
            strategy = "joint")
  a <- list(...); for (nm in names(a)) s[nm] <- list(a[[nm]]); s
}

# Parametric columns on any t (and predictor-specific products).
dance_fmer_hybrid_par <- function(t, hs, coded = list()) {
  b <- dance_traj_basis(data.frame(t = t), period = hs$period, n_harmonics = hs$n_harmonics,
                        trend = hs$trend, t0 = hs$t0, tau = hs$tau)
  P <- as.matrix(b$data[, b$basis_terms, drop = FALSE])
  colnames(P) <- paste0(".h_", b$basis_terms)
  out <- P
  if (isTRUE(hs$by_predictor)) for (nm in names(coded)) {
    Px <- P * coded[[nm]]; colnames(Px) <- paste0(colnames(P), "_", nm); out <- cbind(out, Px)
  }
  out
}

dance_fmer_hybrid_fit <- function(d, spec, predictors = list(), hs = dance_fmer_hybrid_spec()) {
  tinfo <- attr(d, "fmer_time")
  hs$.predictors <- predictors
  cc <- dance_fmer_complete(d, vapply(predictors, `[[`, "", "name"))
  d <- cc$data; attr(d, "fmer_time") <- tinfo
  for (f in c(".id", ".curve", ".cluster", ".scenario")) if (f %in% names(d)) d[[f]] <- droplevels(factor(d[[f]]))
  code <- dance_fmer_code(d, predictors)
  dd <- code$data; attr(dd, "fmer_time") <- tinfo
  for (f in c(".id", ".curve", ".cluster", ".scenario")) if (f %in% names(dd)) dd[[f]] <- droplevels(factor(dd[[f]]))
  chk <- dance_fmer_check(dd, spec, code)
  if (length(chk$errors)) return(list(ok = FALSE, message = paste(chk$errors, collapse = " ")))
  if (is.null(hs$t0)) hs$t0 <- min(dd$.t)
  lin_cols <- code$terms$col[code$terms$effect %in% c("tv_linear", "const_linear")]
  if (any(!code$terms$effect %in% c("tv_linear", "const_linear")))
    return(list(ok = FALSE, message = "The hybrid model takes linear predictor effects (and factors); nonlinear predictor effects are available in the FMER mode."))
  if (hs$trend == "exp_sat" && is.null(hs$tau)) {
    if (is.null(hs$tau_grid)) hs$tau_grid <- exp(seq(log(diff(range(dd$.t)) / 20), log(diff(range(dd$.t)) * 2), length.out = 15))
    # profiled by maximum likelihood on the PARAMETRIC model with a participant
    # random intercept: no functional correction and no random functions,
    # either of which absorbs the trend and leaves an erratic profile
    sp_prof <- spec; sp_prof$random <- list(list(factor = ".id", type = "re", label = "participant"))
    prof <- vapply(hs$tau_grid, function(tau) {
      h2 <- hs; h2$tau <- tau; h2$correction <- FALSE; h2$correction_by <- FALSE
      f <- tryCatch(dance_fmer_hybrid_fit_one(dd, sp_prof, code, h2, lin_cols, method = "ML"), error = function(e) NULL)
      if (is.null(f) || !isTRUE(f$ok)) NA_real_ else as.numeric(stats::logLik(f$model))
    }, 0)
    if (!any(is.finite(prof))) return(list(ok = FALSE, message = "No saturation time constant could be fitted."))
    hs$tau <- hs$tau_grid[which.max(prof)]
    hs$tau_profile <- data.frame(tau = hs$tau_grid, logLik = prof)
    at_edge <- which.max(prof) %in% c(1, length(prof))
  }
  if (hs$strategy == "joint") {
    fit <- dance_fmer_hybrid_fit_one(dd, spec, code, hs, lin_cols)
  } else {
    # two-stage: the parametric fit first
    h0 <- hs; h0$correction <- FALSE; h0$correction_by <- FALSE
    p1 <- dance_fmer_hybrid_fit_one(dd, spec, code, h0, lin_cols)
    if (!isTRUE(p1$ok)) return(p1)
    pop <- stats::predict(p1$model, newdata = p1$data, exclude = dance_fmer_re_labels(p1))
    d2 <- d; d2$.off <- as.numeric(pop)
    if (hs$strategy == "residual") { d2$.y <- d2$.y - d2$.off }
    sp2 <- spec; if (hs$strategy == "offset") sp2$extra_terms <- c(spec$extra_terms, "offset(.off)")
    attr(d2, "fmer_time") <- tinfo
    fit <- dance_fmer_fit(d2, sp2, predictors)
    if (!isTRUE(fit$ok)) return(fit)
    fit$stage1 <- p1
    fit$two_stage <- hs$strategy
  }
  if (!isTRUE(fit$ok)) return(fit)
  fit$hspec <- hs
  fit$warnings <- unique(c(cc$note, fit$warnings)); fit$excluded <- cc$excluded
  if (exists("at_edge") && isTRUE(at_edge)) fit$warnings <- c(fit$warnings, "The profiled saturation time constant is at the edge of its grid: the trend is not determined by these data.")
  fit
}

# One joint fit with tau fixed.
dance_fmer_hybrid_fit_one <- function(dd, spec, code, hs, lin_cols, method = NULL) {
  coded <- lapply(stats::setNames(lin_cols, lin_cols), function(cl) dd[[cl]])
  P <- dance_fmer_hybrid_par(dd$.t, hs, coded)
  Pfull <- cbind(1, P, if (length(lin_cols)) as.matrix(dd[, lin_cols, drop = FALSE]))
  bs <- if (spec$bs %in% c("tp", "cr", "ps")) spec$bs else "tp"
  sm <- mgcv::smoothCon(mgcv::s(.t, k = hs$k_corr, bs = bs), data = dd, absorb.cons = FALSE)[[1]]
  orth <- function(B, Pm) {
    C <- qr.solve(Pm, B)                                   # (P'P)^- P'B, least squares
    Bp <- B - Pm %*% C
    e <- eigen(crossprod(Bp), symmetric = TRUE)
    keep <- e$values > 1e-9 * e$values[1]
    list(C = C, Z = e$vectors[, keep, drop = FALSE], rank = sum(keep), k = ncol(B))
  }
  mats <- list(); pen <- list(); trans <- list()
  if (isTRUE(hs$correction)) {
    o <- orth(sm$X, Pfull); trans$corr <- o
    mats$Bcorr <- (sm$X - Pfull %*% o$C) %*% o$Z
    pen$Bcorr <- list(t(o$Z) %*% sm$S[[1]] %*% o$Z)
  }
  if (isTRUE(hs$correction_by)) for (cl in lin_cols) {
    Bx <- sm$X * dd[[cl]]
    o <- orth(Bx, Pfull); trans[[cl]] <- o
    nm <- paste0("Bx_", cl)
    mats[[nm]] <- (Bx - Pfull %*% o$C) %*% o$Z
    pen[[nm]] <- list(t(o$Z) %*% sm$S[[1]] %*% o$Z)
  }
  dat <- as.list(dd)
  for (nm in colnames(P)) dat[[nm]] <- P[, nm]
  for (nm in names(mats)) dat[[nm]] <- mats[[nm]]
  re_terms <- dance_fmer_formula(utils::modifyList(spec, list(k_mean = 3)), code$terms[0, ], 0)
  re_terms <- sub("^\\.y ~ s\\(\\.t[^)]*\\)( \\+ )?", "", re_terms)
  rhs <- c(colnames(P), lin_cols, names(mats), if (nzchar(re_terms)) re_terms)
  form <- paste(".y ~", paste(rhs, collapse = " + "))
  wrn <- character(0)
  m <- withCallingHandlers(tryCatch(
    mgcv::bam(stats::as.formula(form), data = dat, family = dance_fmer_family(spec),
              method = method %||% (if (spec$method == "fREML") "fREML" else spec$method),
              paraPen = if (length(pen)) pen else NULL, nthreads = spec$nthreads %||% 1L),
    error = function(e) e), warning = function(w) { if (!grepl("openMP not available|repeated 1-d smooths", conditionMessage(w))) wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (inherits(m, "error")) return(list(ok = FALSE, message = paste("The hybrid model could not be fitted:", conditionMessage(m))))
  is_re <- vapply(m$smooth, function(s) inherits(s, c("fs.interaction", "random.effect")), logical(1))
  re_cols <- unlist(lapply(m$smooth[is_re], function(s) s$first.para:s$last.para))
  fixed <- rep(TRUE, length(stats::coef(m))); fixed[re_cols] <- FALSE
  cn <- names(stats::coef(m))
  idx <- function(prefix) which(startsWith(cn, prefix))
  hyb <- list(sm = sm, trans = trans, hs = hs, lin_cols = lin_cols, par_names = colnames(P))
  hyb$newdata <- function(nd) {
    coded <- lapply(stats::setNames(lin_cols, lin_cols), function(cl) nd[[cl]] %||% rep(0, nrow(nd)))
    Pn <- dance_fmer_hybrid_par(nd$.t, hs, coded)
    Pf <- cbind(1, Pn, if (length(lin_cols)) do.call(cbind, coded))
    for (nm in colnames(Pn)) nd[[nm]] <- Pn[, nm]
    Bn <- mgcv::PredictMat(sm, nd)
    if (!is.null(trans$corr)) nd$Bcorr <- I((Bn - Pf %*% trans$corr$C) %*% trans$corr$Z)
    for (cl in lin_cols) if (!is.null(trans[[cl]])) {
      Bx <- Bn * coded[[cl]]
      nd[[paste0("Bx_", cl)]] <- I((Bx - Pf %*% trans[[cl]]$C) %*% trans[[cl]]$Z)
    }
    nd
  }
  hyb$lpmatrix <- function(fit, nd) stats::predict(fit$model, newdata = as.list(nd), type = "lpmatrix")
  hyb$index <- list(parametric = c(1L, idx(".h_")[!grepl("_x_", cn[idx(".h_")])]), correction = idx("Bcorr"))
  for (cl in lin_cols) {
    hyb$index[[paste0("par_", cl)]] <- c(which(cn == cl), idx(paste0(".h_"))[endsWith(cn[idx(".h_")], paste0("_", cl))])
    hyb$index[[paste0("corr_", cl)]] <- idx(paste0("Bx_", cl))
  }
  hyb$index$parametric <- setdiff(hyb$index$parametric, unlist(hyb$index[startsWith(names(hyb$index), "par_")]))
  data <- dd; for (nm in colnames(P)) data[[nm]] <- P[, nm]
  for (nm in names(mats)) data[[nm]] <- I(mats[[nm]])
  attr(data, "fmer_time") <- attr(dd, "fmer_time")
  fit <- list(ok = TRUE, model = m, spec = spec, code = code, formula = form, data = data, time = attr(dd, "fmer_time"),
              predictors = hs$.predictors %||% list(), interactions = list(),
              engine = "bam", family = dance_fmer_family(spec), grid = seq(min(dd$.t), max(dd$.t), length.out = spec$grid_n %||% 200),
              t_ref = min(dd$.t), fixed = fixed, re_smooths = which(is_re),
              V = if (identical(spec$cov, "Vc") && !is.null(m$Vc)) m$Vc else m$Vp,
              V_label = if (identical(spec$cov, "Vc") && !is.null(m$Vc)) "Vc: the Bayesian posterior covariance corrected for smoothing-parameter uncertainty"
                        else "Vp: the Bayesian posterior covariance, conditional on the smoothing parameters",
              summary = dance_fmer_data_summary(dd), warnings = unique(c(dance_fmer_check(dd, spec, code)$warnings, wrn)),
              hybrid = hyb, rank = vapply(trans, function(o) o$rank, 0), versions = c(R = as.character(getRversion()),
              mgcv = as.character(utils::packageVersion("mgcv"))))
  fit
}

# Curves of the hybrid fit at the reference (all predictors at their reference
# / mean): the parametric trajectory, the correction, their sum; for each
# predictor column its parametric and functional departure.
dance_fmer_hybrid_components <- function(fit, values = list()) {
  h <- fit$hybrid; th <- stats::coef(fit$model)
  X <- dance_fmer_X(fit, dance_fmer_newdata(fit, values))
  part <- function(ix) { Lx <- X * 0; Lx[, ix] <- X[, ix]; Lx }
  out <- list(parametric = part(h$index$parametric), correction = if (length(h$index$correction)) part(h$index$correction) else NULL,
              combined = X)
  bands <- dance_fmer_band(fit, Filter(Negate(is.null), out))
  names(bands) <- names(Filter(Negate(is.null), out))
  # harmonic parameters at the reference, in the app's convention
  cn <- names(th); harm <- NULL
  for (k in seq_len(fit$hybrid$hs$n_harmonics)) {
    bc <- th[paste0(".h_c", k)]; bsn <- th[paste0(".h_s", k)]
    if (is.na(bc) || is.na(bsn)) next
    phi <- atan2(bsn, bc)
    clock0 <- (fit$time$clock_origin %||% NA)
    ac <- dance_acrophase_clock(phi, period = fit$hybrid$hs$period, harmonic = k,
                                clock_origin = if (is.finite(clock0)) clock0 + fit$hybrid$hs$t0 else fit$hybrid$hs$t0)
    harm <- rbind(harm, data.frame(harmonic = k, amplitude = sqrt(bc^2 + bsn^2), acrophase_rad = phi,
                                   acrophase = ac$hours, clock = isTRUE(fit$time$clock)))
  }
  list(bands = bands, harmonics = harm)
}

# Each predictor's departure from the parametric model: the functional part of
# its coefficient function (the x * B_perp term), with its simultaneous band
# and the regions where it is supported.
dance_fmer_hybrid_departures <- function(fit) {
  h <- fit$hybrid
  lapply(stats::setNames(h$lin_cols, h$lin_cols), function(cl) {
    L <- dance_fmer_coef_L(fit, cl)
    Lp <- L * 0; Lp[, h$index[[paste0("par_", cl)]]] <- L[, h$index[[paste0("par_", cl)]]]
    Lc <- L * 0; ic <- h$index[[paste0("corr_", cl)]]
    if (length(ic)) Lc[, ic] <- L[, ic]
    b <- dance_fmer_band(fit, if (length(ic)) list(total = L, parametric = Lp, departure = Lc) else list(total = L, parametric = Lp))
    names(b) <- if (length(ic)) c("total", "parametric", "departure") else c("total", "parametric")
    list(bands = b, intervals = if (length(ic)) dance_fmer_intervals(fit$grid, b$departure$est, b$departure$slo, b$departure$shi) else NULL)
  })
}
