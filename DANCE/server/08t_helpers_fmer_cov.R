# ==============================================================================
# server/08t_helpers_fmer_cov.R -- FMER: functional variance and covariance,
# variance decomposition, functional ICC, residual functional PCA
#
# MODEL-IMPLIED COVARIANCE of a random function (the primary output). A
# factor-smooth term gives each level coefficients u_i ~ N(0, G) with
#   G = phi (sum_j lambda_j S_j)^-1
# (phi the scale, lambda_j its smoothing parameters, S_j its penalties for one
# level; Wood 2017, sec. 5.8 and 7.7), so
#   K(s, t) = B(s)' G B(t),   V(t) = K(t, t),   R(s, t) = K / sqrt(K(s,s) K(t,t))
# with B the term's basis for one level. This is NOT the covariance of the
# estimated (shrunken) individual curves, which is reported separately and
# labelled empirical. A scalar random intercept (bs = "re") contributes a
# constant sigma^2; a random slope in t contributes sigma_s^2 s t.
#
# The components of an mgcv model are independent by construction, so for a
# Gaussian model the conditional variance decomposes additively:
#   V_total(t) = sum_q V_q(t) + sigma_e^2,    P_q(t) = V_q(t) / V_total(t)
# For other families the random-effect covariances are on the LINK scale and
# no residual share or ICC is reported (no single defensible definition).
# ==============================================================================

# Every random component of the fit, with its model-implied covariance on the grid.
dance_fmer_re_cov <- function(fit, t = fit$grid) {
  m <- fit$model; out <- list()
  phi <- if (fit$spec$family %in% c("gaussian")) m$sig2 else 1
  for (i in fit$re_smooths) {
    s <- m$smooth[[i]]
    sp <- m$sp[s$first.sp:s$last.sp]
    if (inherits(s, "fs.interaction")) {
      k <- s$bs.dim / length(s$flev) * 1
      kb <- length(s$first.para:s$last.para) / length(s$flev)
      P <- Reduce(`+`, Map(function(S, l) l * S[seq_len(kb), seq_len(kb), drop = FALSE], s$S, sp))
      G <- phi * solve(P)
      nd <- data.frame(.t = t); nd[[s$fterm]] <- factor(s$flev[1], levels = s$flev)
      if (!is.null(s$by) && s$by != "NA") nd[[s$by]] <- 1
      B <- mgcv::PredictMat(s, nd)[, seq_len(kb), drop = FALSE]
      K <- B %*% G %*% t(B)
      fl <- dance_fmer_factor_label(s$fterm, fit$spec)
      lab <- if (!is.null(s$by) && s$by != "NA") sprintf("%s random slope function for %s (per unit)", fl, s$by) else sprintf("%s random function", fl)
      out[[s$label]] <- list(label = s$label, factor = s$fterm, kind = "functional", K = K, G = G, B = B,
                             by = if (!is.null(s$by) && s$by != "NA") s$by else NULL, describe = lab)
    } else if (inherits(s, "random.effect")) {
      # the prior variance phi / (lambda * c), with c the (rescaled) identity
      # penalty mgcv stores for the term
      v <- phi / (sp[1] * mean(diag(s$S[[1]])))
      fac <- dance_fmer_smooth_factor(fit, s)
      terms <- c(fac, setdiff(s$term, fac))         # the grouping factor first
      if (length(terms) == 1) {
        K <- matrix(v, length(t), length(t))
        out[[s$label]] <- list(label = s$label, factor = terms[1], kind = "scalar intercept", K = K, sd = sqrt(v),
                               describe = sprintf("%s random intercept", dance_fmer_factor_label(terms[1], fit$spec)))
      } else if (grepl("^\\.pc[0-9]+$", terms[2])) {
        ph <- fit$pcre$fun[[as.integer(sub(".pc", "", terms[2], fixed = TRUE))]](t)
        out[[s$label]] <- list(label = s$label, factor = terms[1], kind = "FPC random score", K = v * outer(ph, ph),
                               sd = sqrt(v), describe = sprintf("%s random score on eigenfunction %s", dance_fmer_factor_label(terms[1], fit$spec), sub(".pc", "", terms[2], fixed = TRUE)))
      } else if (".t" %in% terms) {
        K <- v * outer(t, t)
        out[[s$label]] <- list(label = s$label, factor = terms[1], kind = "random slope in t", K = K, sd = sqrt(v),
                               describe = sprintf("%s random slope in the index", dance_fmer_factor_label(terms[1], fit$spec)))
      } else {
        out[[s$label]] <- list(label = s$label, factor = terms[1], kind = "random slope", K = NULL, sd = sqrt(v),
                               describe = sprintf("%s random slope for %s (variance depends on %s; not a function of t)",
                                                  dance_fmer_factor_label(terms[1], fit$spec), terms[2], terms[2]))
      }
    }
  }
  out
}

# Correlation from covariance, masked where a variance is effectively zero.
dance_fmer_cor <- function(K, tol = 1e-10) {
  v <- diag(K); ok <- v > tol * max(v, tol)
  R <- K / sqrt(outer(v, v)); R[!ok, ] <- NA; R[, !ok] <- NA
  R
}

# Empirical covariance of the estimated (shrunken) curves of one component: a
# DESCRIPTION of the predicted deviations, smaller than the model-implied one.
dance_fmer_re_empirical <- function(fit, label, t = fit$grid) {
  m <- fit$model; i <- which(vapply(m$smooth, function(s) s$label, "") == label)
  s <- m$smooth[[i]]
  if (!inherits(s, "fs.interaction")) return(NULL)
  kb <- length(s$first.para:s$last.para) / length(s$flev)
  nd <- data.frame(.t = t); nd[[s$fterm]] <- factor(s$flev[1], levels = s$flev)
  if (!is.null(s$by) && s$by != "NA") nd[[s$by]] <- 1
  B <- mgcv::PredictMat(s, nd)[, seq_len(kb), drop = FALSE]
  U <- matrix(stats::coef(m)[s$first.para:s$last.para], ncol = kb, byrow = TRUE)
  curves <- U %*% t(B)                               # levels x grid
  rownames(curves) <- s$flev
  list(curves = curves, K = stats::cov(curves))
}

# Variance decomposition over the grid. `icc_of`: the factor whose share is the
# functional ICC (default: the participant factor).
dance_fmer_decomposition <- function(fit, t = fit$grid, icc_of = ".id") {
  rc <- dance_fmer_re_cov(fit, t)
  comps <- Filter(function(z) !is.null(z$K) && is.null(z$by), rc)
  gauss <- identical(fit$spec$family, "gaussian")
  Vq <- vapply(comps, function(z) diag(z$K), numeric(length(t)))
  if (!is.matrix(Vq)) Vq <- matrix(Vq, nrow = length(t))
  colnames(Vq) <- vapply(comps, function(z) z$describe, "")
  # several components on one factor (fs + re) add up to that factor's variance
  fac <- vapply(comps, function(z) z$factor, "")
  ve <- if (gauss) fit$model$sig2 else NA_real_
  Vtot <- rowSums(Vq) + (if (gauss) ve else 0)
  w <- dance_fmer_trap(t)
  out <- list(t = t, V = Vq, factor = fac, residual = ve, total = Vtot, gaussian = gauss,
              scale = if (gauss) "response (Gaussian, identity link)" else "link (latent) scale; no residual share is defined",
              P = if (gauss) cbind(Vq, residual = ve) / Vtot else NULL,
              integrated = c(colSums(Vq * w), residual = if (gauss) ve * sum(w) else NA) / sum(w))
  out$integrated_share <- if (gauss) out$integrated / sum(out$integrated) else NULL
  if (gauss && icc_of %in% fac) {
    num <- rowSums(Vq[, fac == icc_of, drop = FALSE])
    out$icc <- num / Vtot
    out$icc_integrated <- sum(w * num) / sum(w * Vtot)   # ratio of integrals
    out$icc_mean <- sum(w * out$icc) / sum(w)            # average of the ratio
    out$icc_of <- icc_of
    out$icc_label <- dance_fmer_factor_label(icc_of, fit$spec)
    out$icc_definition <- sprintf("ICC(t) = V_%s(t) / [sum of all random-component variances(t) + residual variance], on the response scale", out$icc_label)
  }
  out
}

# Summaries over user windows (or exploratory ones): mean of each variance
# component, integrated share (ratio of integrals) and mean ICC (average of
# the ratio), clearly separated.
dance_fmer_window_variance <- function(dec, windows) {
  do.call(rbind, lapply(seq_len(nrow(windows)), function(i) {
    k <- dec$t >= windows$start[i] & dec$t <= windows$end[i]
    if (sum(k) < 2) return(NULL)
    w <- dance_fmer_trap(dec$t[k])
    Vk <- dec$V[k, , drop = FALSE]
    tot <- dec$total[k]
    data.frame(window = windows$name[i], start = windows$start[i], end = windows$end[i],
               component = c(colnames(Vk), if (dec$gaussian) "residual"),
               mean_variance = c(colSums(Vk * w) / sum(w), if (dec$gaussian) dec$residual),
               share_of_integrated = if (dec$gaussian) c(colSums(Vk * w), dec$residual * sum(w)) / sum(w * tot) else NA_real_,
               mean_icc = if (!is.null(dec$icc)) sum(w * dec$icc[k]) / sum(w) else NA_real_,
               stringsAsFactors = FALSE)
  }))
}

# ---- RESIDUAL FUNCTIONAL PCA ---------------------------------------------------------
# Eigendecomposition of a covariance surface on a grid with quadrature weights
# W (so the eigenfunctions are orthonormal in L2 over the domain):
#   W^1/2 K W^1/2 = U Lambda U',   phi_k = W^-1/2 u_k
# Signs are arbitrary; each eigenfunction is flipped so that its integral is
# non-negative (a convention, stated).
dance_fmer_eigen <- function(K, t, n_comp = 5) {
  w <- dance_fmer_trap(t); sw <- sqrt(w)
  K[!is.finite(K)] <- 0
  e <- eigen(sw * t(sw * K), symmetric = TRUE)
  lam <- pmax(e$values, 0)
  phi <- e$vectors / sw
  for (j in seq_len(ncol(phi))) if (sum(w * phi[, j]) < 0) phi[, j] <- -phi[, j]
  n_comp <- min(n_comp, sum(lam > 1e-10 * max(lam)))
  list(values = lam[seq_len(n_comp)], share = lam[seq_len(n_comp)] / sum(lam),
       cumulative = cumsum(lam)[seq_len(n_comp)] / sum(lam), functions = phi[, seq_len(n_comp), drop = FALSE],
       t = t, total = sum(lam))
}

# The three targets, never treated as the same thing:
#   "model"        the model-implied covariance of one random function (from G)
#   "fixed_resid"  curves minus the population (fixed-effect) prediction
#   "cond_resid"   curves minus the conditional prediction (what remains)
#   "unconditional" the observed curves around their mean (for comparison)
# The last three need curves that share their sampling times.
dance_fmer_fpca <- function(fit, target = "model", component = NULL, n_comp = 5) {
  if (target == "model") {
    rc <- dance_fmer_re_cov(fit)
    fs <- Filter(function(z) z$kind %in% c("functional", "FPC random score") && is.null(z$by), rc)
    if (!length(fs)) return(list(ok = FALSE, message = "The model has no random function to decompose."))
    facs <- unique(vapply(fs, function(z) z$factor, ""))
    fac <- if (!is.null(component) && component %in% facs) component else facs[1]
    zz <- Filter(function(z) identical(z$factor, fac), fs)
    K <- Reduce(`+`, lapply(zz, function(z) z$K))
    e <- dance_fmer_eigen(K, fit$grid, n_comp)
    w <- dance_fmer_trap(fit$grid)
    emp <- dance_fmer_re_curves(fit, fac)
    scores <- if (!is.null(emp)) emp %*% (w * e$functions) else NULL
    return(c(list(ok = TRUE, target = target, component = fac, describe = sprintf("%s random functions", dance_fmer_factor_label(fac, fit$spec)), scores = scores,
                  score_note = "Scores are projections of the PREDICTED (shrunken) deviation curves; they understate the spread and carry no estimation uncertainty."), e))
  }
  if (target == "unconditional") {
    rm <- dance_fmer_curve_matrix(fit, fit$data$.y)
  } else {
    r <- dance_fmer_residuals(fit, conditional = target == "cond_resid")$r
    rm <- dance_fmer_curve_matrix(fit, r)
  }
  if (is.null(rm)) return(list(ok = FALSE, message = "These curves do not share their sampling times; this target needs a common grid."))
  M <- rm$M; t <- rm$t
  Mc <- sweep(M, 2, colMeans(M, na.rm = TRUE))
  K <- stats::cov(Mc, use = "pairwise.complete.obs")
  e <- dance_fmer_eigen(K, t, n_comp)
  w <- dance_fmer_trap(t)
  Mi <- Mc; Mi[is.na(Mi)] <- 0                      # missing points contribute nothing to a score
  scores <- Mi %*% (w * e$functions)
  c(list(ok = TRUE, target = target, scores = scores, mean = colMeans(M, na.rm = TRUE),
         score_note = "Scores are computed from the observed curves; missing points contribute nothing to a curve's score."), e)
}

# Values on the recorded index as a curves x times matrix (NULL without a
# shared grid of at most 200 values).
dance_fmer_curve_matrix <- function(fit, v) {
  ut <- sort(unique(fit$data$.t))
  if (length(ut) > 200) return(NULL)
  per_curve <- tapply(fit$data$.t, fit$data$.curve, function(x) length(unique(x)))
  if (stats::median(per_curve) < 0.8 * length(ut)) return(NULL)
  M <- matrix(NA_real_, nlevels(fit$data$.curve), length(ut), dimnames = list(levels(fit$data$.curve), NULL))
  M[cbind(as.integer(fit$data$.curve), match(fit$data$.t, ut))] <- v
  list(M = M, t = ut)
}

# Associations of component scores with participant-level predictors
# (exploratory; the scores are estimates).
dance_fmer_score_assoc <- function(fit, scores, predictors) {
  ids <- rownames(scores)
  first <- fit$data[!duplicated(fit$data[[if (all(ids %in% levels(fit$data$.curve))) ".curve" else ".id"]]), , drop = FALSE]
  key <- if (all(ids %in% levels(fit$data$.curve))) as.character(first$.curve) else as.character(first$.id)
  do.call(rbind, lapply(predictors, function(p) do.call(rbind, lapply(seq_len(ncol(scores)), function(k) {
    x <- first[[p]][match(ids, key)]; s <- scores[, k]
    if (is.numeric(x) && length(unique(stats::na.omit(x))) > 7) {
      ct <- suppressWarnings(stats::cor.test(s, x))
      data.frame(component = k, predictor = p, test = "Pearson r", statistic = unname(ct$estimate), p = ct$p.value)
    } else {
      a <- tryCatch(stats::oneway.test(s ~ factor(x)), error = function(e) NULL)
      data.frame(component = k, predictor = p, test = "Welch F", statistic = if (is.null(a)) NA else unname(a$statistic),
                 p = if (is.null(a)) NA else a$p.value)
    }
  }))))
}

# The predicted (shrunken) random deviation curves of one grouping factor,
# summed over its components: levels x grid. Predictions with and without the
# factor's terms, on the link scale, at each level.
dance_fmer_re_curves <- function(fit, factor, t = fit$grid, levels = NULL) {
  m <- fit$model
  labs <- vapply(m$smooth[fit$re_smooths], function(s) s$label, "")
  mine <- labs[vapply(m$smooth[fit$re_smooths], function(s) identical(dance_fmer_smooth_factor(fit, s), factor), logical(1))]
  if (!length(mine)) return(NULL)
  lv <- levels %||% levels(fit$data[[factor]])
  nd0 <- dance_fmer_newdata(fit, t = t)
  out <- t(vapply(lv, function(l) {
    nd <- nd0; nd[[factor]] <- factor(l, levels = levels(fit$data[[factor]]))
    X <- dance_fmer_X(fit, nd, random = TRUE)
    keep <- unlist(lapply(m$smooth[fit$re_smooths][labs %in% mine], function(s) s$first.para:s$last.para))
    drop(X[, keep, drop = FALSE] %*% stats::coef(m)[keep])
  }, numeric(length(t))))
  if (length(t) == 1) out <- t(out)
  rownames(out) <- lv
  out
}

# The grouping factor of a random-effect smooth (mgcv may reorder its variables).
dance_fmer_smooth_factor <- function(fit, s) {
  if (!is.null(s$fterm)) return(s$fterm)
  f <- s$term[vapply(s$term, function(v) is.factor(fit$data[[v]]), logical(1))]
  if (length(f)) f[1] else s$term[1]
}
