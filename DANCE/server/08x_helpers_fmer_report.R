# ==============================================================================
# server/08x_helpers_fmer_report.R -- FMER: the standard outputs of a fit, and
# the text that reports them
#
# dance_fmer_outputs() computes, once, everything the tab shows and the report
# describes, so the app, the report and the exported script read the same
# numbers. Every sentence below is built from those numbers; nothing is
# written that the fit did not produce, and absent results are said to be
# absent.
# ==============================================================================

# ---- contrasts and trajectories ------------------------------------------------
# Population prediction at a covariate specification (values: predictor ->
# raw value; others at their mean / reference level).
dance_fmer_trajectory <- function(fit, values = list(), others = "mean", scale = "response") {
  L <- dance_fmer_X(fit, dance_fmer_newdata(fit, values, others = others))
  inv <- if (scale == "response" && !identical(fit$family$link, "identity")) fit$family$linkinv else NULL
  b <- dance_fmer_band(fit, L, inv = inv)[[1]]
  if ((fit$spec$rescale %||% 1) != 1) b[] <- lapply(b, function(v) v * fit$spec$rescale)
  b
}

# Delta(t) = mu_A(t) - mu_B(t), on the response scale by transforming the full
# predictions (never the coefficients), with simultaneous band, effect sizes
# and the supported intervals.
dance_fmer_contrast <- function(fit, A, B, label = NULL, scale = "response", others = "mean", ref = 0) {
  XA <- dance_fmer_X(fit, dance_fmer_newdata(fit, A, others = others))
  XB <- dance_fmer_X(fit, dance_fmer_newdata(fit, B, others = others))
  identity <- identical(fit$family$link, "identity") || scale == "link"
  if (identity) {
    b <- dance_fmer_band(fit, XA - XB)[[1]]
  } else {
    th <- stats::coef(fit$model); used <- which(colSums(abs(XA) + abs(XB)) > 0)
    dr <- dance_with_seed(fit$spec$seed, sweep(dance_fmer_rmvn(fit$spec$n_sim, fit$V[used, used, drop = FALSE]), 2, th[used], "+"))
    inv <- fit$family$linkinv
    est <- inv(drop(XA[, used] %*% th[used])) - inv(drop(XB[, used] %*% th[used]))
    S <- inv(XA[, used] %*% t(dr)) - inv(XB[, used] %*% t(dr))
    se <- apply(S, 1, stats::sd); M <- apply(abs(S - est) / se, 2, max)
    crit <- stats::quantile(M, fit$spec$conf, names = FALSE); z <- stats::qnorm(1 - (1 - fit$spec$conf) / 2)
    b <- data.frame(est = est, se = se, plo = est - z * se, phi = est + z * se, slo = est - crit * se, shi = est + crit * se)
    attr(b, "crit") <- crit; attr(b, "p_sup") <- mean(M >= max(abs(est / se)))
  }
  if ((fit$spec$rescale %||% 1) != 1) { a <- attributes(b); b[] <- lapply(b, function(v) v * fit$spec$rescale); attributes(b) <- a }
  list(label = label %||% "A minus B", A = A, B = B, band = b, scale = if (identity) "outcome (link) units" else "response scale",
       effect = dance_fmer_effect_sizes(fit$grid, b$est),
       intervals = dance_fmer_intervals(fit$grid, b$est, b$slo, b$shi, ref), p_sup = attr(b, "p_sup"))
}

# The model-implied SD used to standardize a contrast:
#   "residual"     sigma_e (constant)
#   "conditional"  sqrt(sum of random-function variances(t) + sigma_e^2):
#                  the spread of outcomes for a given covariate set
#   "marginal"     the conditional variance plus the variance of the fixed-
#                  effect predictions across the participants (linear terms)
dance_fmer_sd_ref <- function(fit, type = "conditional", dec = NULL) {
  if (!identical(fit$spec$family, "gaussian")) return(NULL)
  dec <- dec %||% dance_fmer_decomposition(fit)
  if (type == "residual") return(rep(sqrt(fit$model$sig2), length(fit$grid)))
  if (type == "conditional") return(sqrt(dec$total))
  lin <- fit$code$terms$col[fit$code$terms$effect %in% c("tv_linear", "const_linear")]
  if (!length(lin) || any(!fit$code$terms$effect %in% c("tv_linear", "const_linear"))) return(NULL)
  Bt <- vapply(lin, function(cl) drop(dance_fmer_coef_L(fit, cl) %*% stats::coef(fit$model)), numeric(length(fit$grid)))
  if (!is.matrix(Bt)) Bt <- matrix(Bt, ncol = length(lin))
  C <- stats::cov(as.matrix(fit$data[!duplicated(fit$data$.id), lin, drop = FALSE]))
  sqrt(dec$total + rowSums((Bt %*% C) * Bt))
}

# Covariate-standardized (marginal) population trajectory: the average over the
# participants' own covariate values. Exact through the coded means for an
# identity link with linear terms; otherwise the average of the predictions.
dance_fmer_marginal <- function(fit, chunk = 50) {
  linear <- all(fit$code$terms$effect %in% c("tv_linear", "const_linear"))
  first <- fit$data[!duplicated(fit$data$.id), , drop = FALSE]
  cols <- fit$code$terms$col
  if (identical(fit$family$link, "identity") && linear) {
    means <- lapply(stats::setNames(cols, cols), function(cl) mean(first[[cl]]))
    L <- dance_fmer_X(fit, dance_fmer_newdata(fit, t = fit$grid, coded = means))
    b <- dance_fmer_band(fit, L)[[1]]
    if ((fit$spec$rescale %||% 1) != 1) b[] <- lapply(b, function(v) v * fit$spec$rescale)
    return(list(band = b, method = "exact: the prediction at the participants' mean coded predictor values (linear terms, identity link)"))
  }
  th <- stats::coef(fit$model); acc <- numeric(length(fit$grid)); n <- 0
  for (i in seq(1, nrow(first), by = chunk)) {
    rows <- first[i:min(nrow(first), i + chunk - 1), , drop = FALSE]
    for (r in seq_len(nrow(rows))) {
      cv <- lapply(stats::setNames(cols, cols), function(cl) rows[[cl]][r])
      eta <- drop(dance_fmer_X(fit, dance_fmer_newdata(fit, t = fit$grid, coded = cv)) %*% th)
      acc <- acc + fit$family$linkinv(eta); n <- n + 1
    }
  }
  list(band = data.frame(est = acc / n * (fit$spec$rescale %||% 1)),
       method = "the average of the participants' population predictions on the response scale (no band)")
}

# Everything the tab and the report use. contrasts: list of list(label, A, B).
dance_fmer_outputs <- function(fit, contrasts = list(), windows = NULL, sd_type = "conditional") {
  o <- list(tests = dance_fmer_tests(fit), smooths = dance_fmer_smooth_table(fit), r2 = dance_fmer_r2(fit))
  lin <- fit$code$terms[fit$code$terms$effect %in% c("tv_linear", "const_linear"), , drop = FALSE]
  o$coef <- lapply(stats::setNames(seq_len(nrow(lin)), lin$col), function(i) {
    b <- dance_fmer_band(fit, dance_fmer_coef_L(fit, lin$col[i]))[[1]]
    list(col = lin$col[i], label = lin$label[i], band = b, effect = dance_fmer_effect_sizes(fit$grid, b$est),
         intervals = dance_fmer_intervals(fit$grid, b$est, b$slo, b$shi))
  })
  o$reference <- dance_fmer_trajectory(fit, list(), others = "reference")
  o$at_means <- dance_fmer_trajectory(fit, list(), others = "mean")
  o$marginal <- dance_fmer_marginal(fit)
  if (length(fit$re_smooths)) {
    o$decomposition <- dance_fmer_decomposition(fit)
    o$re_cov <- lapply(dance_fmer_re_cov(fit), function(z) z[c("label", "factor", "kind", "describe", "K", "sd")])
  }
  o$contrasts <- lapply(contrasts, function(cn) {
    r <- dance_fmer_contrast(fit, cn$A, cn$B, cn$label)
    sdr <- dance_fmer_sd_ref(fit, sd_type, o$decomposition)
    if (!is.null(sdr)) { r$d <- r$band$est / sdr; r$d_type <- sd_type }
    r
  })
  if (!is.null(windows) && nrow(windows)) o$windows <- dance_fmer_windows(fit, windows, o)
  o
}

# Window summaries: mean predicted outcome, each contrast's mean, IAD, RMSFD,
# variance components (mean, share of the integrated) and ICC (mean of the
# ratio), and the in-sample RMSE in the window.
dance_fmer_windows <- function(fit, windows, o) {
  t <- fit$grid
  rows <- lapply(seq_len(nrow(windows)), function(i) {
    k <- t >= windows$start[i] & t <= windows$end[i]
    if (sum(k) < 2) return(NULL)
    w <- dance_fmer_trap(t[k])
    inw <- fit$data$.t >= windows$start[i] & fit$data$.t <= windows$end[i]
    f <- dance_fmer_fitted(fit, "response")
    base <- data.frame(window = windows$name[i], start = windows$start[i], end = windows$end[i],
                       source = windows$source[i] %||% "user-defined",
                       mean_predicted = sum(w * o$at_means$est[k]) / sum(w),
                       rmse_conditional = sqrt(mean((fit$data$.y[inw] - f$conditional[inw] * (fit$spec$rescale %||% 1))^2)),
                       mean_icc = if (!is.null(o$decomposition$icc)) sum(w * o$decomposition$icc[k]) / sum(w) else NA_real_,
                       icc_ratio_of_integrals = if (!is.null(o$decomposition$icc)) {
                         num <- rowSums(o$decomposition$V[k, o$decomposition$factor == o$decomposition$icc_of, drop = FALSE])
                         sum(w * num) / sum(w * o$decomposition$total[k]) } else NA_real_,
                       stringsAsFactors = FALSE)
    for (cn in o$contrasts) {
      es <- dance_fmer_effect_sizes(t, cn$band$est, c(windows$start[i], windows$end[i]))
      base[[paste0("IMD: ", cn$label)]] <- es$IMD; base[[paste0("IAD: ", cn$label)]] <- es$IAD
      base[[paste0("RMSFD: ", cn$label)]] <- es$RMSFD
    }
    base
  })
  do.call(rbind, rows)
}

# ---- numbers in text -------------------------------------------------------------------
dance_fmer_fmt <- function(x, digits = 2) ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "NA")
dance_fmer_fmt_p <- function(p) ifelse(!is.finite(p), "p not available",
                                ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", formatC(p, format = "f", digits = 3)))))
dance_fmer_list <- function(x) if (length(x) <= 1) paste(x, collapse = "") else
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])

# ---- the model in symbols ----------------------------------------------------------------
dance_fmer_equation <- function(fit) {
  lin <- fit$code$terms
  fx <- if (nrow(lin)) paste(vapply(seq_len(nrow(lin)), function(i) switch(lin$effect[i],
    tv_linear = sprintf("x_{i,\\mathrm{%s}}\\,\\beta_{%d}(t)", gsub("_", "\\\\_", lin$col[i]), i),
    const_linear = sprintf("x_{i,\\mathrm{%s}}\\,\\beta_{%d}", gsub("_", "\\\\_", lin$col[i]), i),
    nonlin_const = sprintf("f_{%d}(x_{i,\\mathrm{%s}})", i, gsub("_", "\\\\_", lin$col[i])),
    nonlin_tv = sprintf("f_{%d}(t, x_{i,\\mathrm{%s}})", i, gsub("_", "\\\\_", lin$col[i]))), ""), collapse = " + ") else ""
  re <- vapply(fit$spec$random %||% list(), function(r) switch(r$type,
    fs = sprintf("b^{(%s)}(t)", gsub("^\\.", "", r$factor)),
    pcre = sprintf("\\sum_k \\xi^{(%s)}_k \\phi_k(t)", gsub("^\\.", "", r$factor)),
    re = sprintf("b^{(%s)}_0", gsub("^\\.", "", r$factor)),
    re_t = sprintf("b^{(%s)}_1 t", gsub("^\\.", "", r$factor)),
    re_slope = sprintf("b^{(%s)}_{z} z", gsub("^\\.", "", r$factor)),
    fs_slope = sprintf("z\\, b^{(%s)}_{z}(t)", gsub("^\\.", "", r$factor))), "")
  lhs <- if (identical(fit$family$link, "identity")) "y_{ij}(t)" else sprintf("g\\{\\mathrm{E}[y_{ij}(t)]\\}", fit$family$link)
  hyb <- if (!is.null(fit$hybrid)) "H(t;\\theta) + \\sum_p x_{ip} H_p(t;\\theta_p) + f_0^{\\perp}(t) + \\sum_p x_{ip} f_p^{\\perp}(t)" else "\\beta_0(t)"
  rhs <- paste(c(hyb, if (nzchar(fx) && is.null(fit$hybrid)) fx, re), collapse = " + ")
  paste0(lhs, " = ", rhs, if (identical(fit$family$link, "identity")) " + \\varepsilon_{ij}(t)" else "")
}

# ---- references (verified against Crossref, December 2026) ---------------------------------
DANCE_FMER_REFERENCES <- data.frame(
  key = c("scheipl2015", "scheipl2016", "wood2017", "wood2015", "wood2017b", "wood2016", "wood2013", "marra2012", "ruppert2003", "ramsay2005", "kokoszka2017", "di2009", "ghosal2026", "lin1989", "dunn1996", "smithson2006", "holm1979", "bh1995"),
  cite = c("Scheipl, Staicu, & Greven, 2015",
           "Scheipl, Gertheiss, & Greven, 2016",
           "Wood, 2017",
           "Wood, Goude, & Shaw, 2015",
           "Wood, Li, Shaddick, & Augustin, 2017",
           "Wood, Pya, & Säfken, 2016",
           "Wood, 2013",
           "Marra & Wood, 2012",
           "Ruppert, Wand, & Carroll, 2003",
           "Ramsay & Silverman, 2005",
           "Kokoszka & Reimherr, 2017",
           "Di, Crainiceanu, Caffo, & Punjabi, 2009",
           "Ghosal, Matabuena, & Saha, 2026",
           "Lin, 1989",
           "Dunn & Smyth, 1996",
           "Smithson & Verkuilen, 2006",
           "Holm, 1979",
           "Benjamini & Hochberg, 1995"),
  doi = c("10.1080/10618600.2014.901914", "10.1214/16-EJS1145", "", "10.1111/rssc.12068", "10.1080/01621459.2016.1195744", "10.1080/01621459.2016.1180986", "10.1093/biomet/ass048", "10.1111/j.1467-9469.2011.00760.x", "", "", "", "10.1214/08-AOAS206", "10.1002/sim.70694", "10.2307/2532051", "10.1080/10618600.1996.10474708", "10.1037/1082-989X.11.1.54", "", "10.1111/j.2517-6161.1995.tb02031.x"),
  apa = c("Scheipl, F., Staicu, A.-M., & Greven, S. (2015). Functional additive mixed models. Journal of Computational and Graphical Statistics, 24(2), 477-501. https://doi.org/10.1080/10618600.2014.901914",
          "Scheipl, F., Gertheiss, J., & Greven, S. (2016). Generalized functional additive mixed models. Electronic Journal of Statistics, 10(1), 1455-1492. https://doi.org/10.1214/16-EJS1145",
          "Wood, S. N. (2017). Generalized additive models: An introduction with R (2nd ed.). Chapman and Hall/CRC.",
          "Wood, S. N., Goude, Y., & Shaw, S. (2015). Generalized additive models for large data sets. Journal of the Royal Statistical Society: Series C, 64(1), 139-155. https://doi.org/10.1111/rssc.12068",
          "Wood, S. N., Li, Z., Shaddick, G., & Augustin, N. H. (2017). Generalized additive models for gigadata: Modeling the U.K. black smoke network daily data. Journal of the American Statistical Association, 112(519), 1199-1210. https://doi.org/10.1080/01621459.2016.1195744",
          "Wood, S. N., Pya, N., & Säfken, B. (2016). Smoothing parameter and model selection for general smooth models. Journal of the American Statistical Association, 111(516), 1548-1563. https://doi.org/10.1080/01621459.2016.1180986",
          "Wood, S. N. (2013). On p-values for smooth components of an extended generalized additive model. Biometrika, 100(1), 221-228. https://doi.org/10.1093/biomet/ass048",
          "Marra, G., & Wood, S. N. (2012). Coverage properties of confidence intervals for generalized additive model components. Scandinavian Journal of Statistics, 39(1), 53-74. https://doi.org/10.1111/j.1467-9469.2011.00760.x",
          "Ruppert, D., Wand, M. P., & Carroll, R. J. (2003). Semiparametric regression. Cambridge University Press.",
          "Ramsay, J. O., & Silverman, B. W. (2005). Functional data analysis (2nd ed.). Springer.",
          "Kokoszka, P., & Reimherr, M. (2017). Introduction to functional data analysis. Chapman and Hall/CRC.",
          "Di, C.-Z., Crainiceanu, C. M., Caffo, B. S., & Punjabi, N. M. (2009). Multilevel functional principal component analysis. The Annals of Applied Statistics, 3(1), 458-488. https://doi.org/10.1214/08-AOAS206",
          "Ghosal, R., Matabuena, M., & Saha, E. (2026). Variable selection for fixed and random effects in multilevel functional mixed effects models. Statistics in Medicine, 45, e70694. https://doi.org/10.1002/sim.70694",
          "Lin, L. I.-K. (1989). A concordance correlation coefficient to evaluate reproducibility. Biometrics, 45(1), 255-268. https://doi.org/10.2307/2532051",
          "Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals. Journal of Computational and Graphical Statistics, 5(3), 236-244. https://doi.org/10.1080/10618600.1996.10474708",
          "Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer? Maximum-likelihood regression with beta-distributed dependent variables. Psychological Methods, 11(1), 54-71. https://doi.org/10.1037/1082-989X.11.1.54",
          "Holm, S. (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics, 6(2), 65-70.",
          "Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. Journal of the Royal Statistical Society: Series B, 57(1), 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"),
  stringsAsFactors = FALSE)

# The references a particular analysis used.
dance_fmer_refs_used <- function(fit, o = NULL, extra = character(0)) {
  k <- c("wood2017", "scheipl2015", "wood2013", "marra2012", "ruppert2003", "ramsay2005")
  if (identical(fit$engine, "bam")) k <- c(k, "wood2015", if (isTRUE(fit$spec$discrete)) "wood2017b")
  if (!is.null(fit$model$Vc) && identical(fit$spec$cov, "Vc")) k <- c(k, "wood2016")
  if (!identical(fit$spec$family, "gaussian")) k <- c(k, "scheipl2016", if (fit$spec$family %in% c("poisson", "binomial", "nb", "Gamma", "betar")) "dunn1996")
  if (identical(fit$spec$boundary, "squeeze")) k <- c(k, "smithson2006")
  if (fit$spec$adjust %in% c("holm")) k <- c(k, "holm1979")
  if (fit$spec$adjust %in% c("BH", "fdr")) k <- c(k, "bh1995")
  if (!is.null(o$decomposition)) k <- c(k, "di2009", "kokoszka2017")
  unique(c(k, extra))
}

dance_fmer_bibliography <- function(keys) {
  refs <- DANCE_FMER_REFERENCES[DANCE_FMER_REFERENCES$key %in% keys, , drop = FALSE]
  pk <- tryCatch(format(utils::citation("mgcv")[1], style = "text"), error = function(e) NULL)
  c(sort(refs$apa), if (!is.null(pk)) paste("Package citation:", pk),
    sprintf("R Core Team (%s). R: A language and environment for statistical computing. R Foundation for Statistical Computing.",
            format(Sys.Date(), "%Y")))
}

# ---- METHODS ---------------------------------------------------------------------------------
dance_fmer_methods_text <- function(fit, o = NULL, outcome = "the outcome", units = "") {
  s <- fit$summary; sp <- fit$spec; tt <- fit$code$terms
  preds <- unique(tt$predictor)
  basis <- c(tp = "thin-plate regression splines", ps = "penalized B-splines (P-splines)", cr = "cubic regression splines")[[sp$bs]]
  if (isTRUE(sp$cyclic)) basis <- sprintf("cyclic cubic regression splines (period %g)", sp$period)
  re_txt <- vapply(sp$random %||% list(), function(r) switch(r$type,
    fs = sprintf("a functional random intercept for each %s (a factor-smooth interaction: one penalized spline per %s, maximum basis dimension %d, sharing smoothing parameters; its covariance is structured by the spline penalty, not unrestricted)", r$label %||% r$factor, r$label %||% r$factor, sp$k_re),
    pcre = sprintf("functional random effects for each %s on %d eigenfunctions of the residual curves (estimated in a first step and then held fixed; Scheipl, Staicu, & Greven, 2015)", r$label %||% r$factor, fit$pcre$npc %||% NA),
    re = sprintf("a scalar random intercept for each %s", r$label %||% r$factor),
    re_t = sprintf("a scalar random slope in the functional index for each %s", r$label %||% r$factor),
    re_slope = sprintf("a scalar random slope for %s across %s", r$var, r$label %||% r$factor),
    fs_slope = sprintf("a functional random slope for %s across %s", r$var, r$label %||% r$factor)), "")
  coding <- vapply(names(fit$code$coding), function(nm) {
    cc <- fit$code$coding[[nm]]
    if (cc$type %in% c("continuous", "ordinal_numeric")) sprintf("%s (%s%s)", nm,
      c(none = "uncentred", center = "mean-centred", z = "z-standardized", custom = "user-scaled")[[cc$scaling]],
      if (cc$level == "participant" && cc$scaling %in% c("center", "z")) " over participants" else "")
    else sprintf("%s (%s coding, reference %s)", nm, cc$contrast, cc$ref)
  }, "")
  fam <- switch(sp$family, gaussian = "a Gaussian response with identity link", binomial = "a binomial response with logit link",
                poisson = "a Poisson response with log link", nb = "a negative binomial response with log link",
                Gamma = "a Gamma response with log link", betar = "a beta response with logit link",
                ocat = "an ordered categorical response", gaulss = "a Gaussian location-scale model (mean and log standard deviation)")
  p1 <- sprintf(paste0("Functional mixed-effects regression (functional additive mixed model; Scheipl, Staicu, & Greven, 2015) was used to model %s",
                       " as a function of the functional index (%s)%s. The data comprised %d observations of %d curves from %d participants",
                       " (median %g observations per curve, %d distinct index values); observations were analysed at their recorded index values",
                       " without prior smoothing%s.%s"),
                outcome, tolower(fit$time$label %||% "t"), if (length(preds)) paste0(" and ", dance_fmer_list(preds)) else "",
                s$n_obs, s$n_curves, s$n_participants, s$obs_per_curve[2], s$n_unique_t,
                if (!isTRUE(s$equally_spaced)) "; the index values were unequally spaced and were used as such" else "",
                if (length(fit$excluded)) sprintf(" %d participant(s) with a missing predictor value were excluded (complete-case analysis; no imputation).", length(fit$excluded)) else "")
  p2 <- sprintf(paste0("The population-average trajectory%s were represented with %s (maximum basis dimensions %d for the mean function and %d for each",
                       " coefficient function; the effective degrees of freedom are estimated and are smaller). %s%s"),
                if (nrow(tt)) " and the time-varying coefficient functions" else "", basis, sp$k_mean, sp$k_fixed,
                if (any(tt$effect == "tv_linear") && isTRUE(sp$decompose))
                  sprintf("Each linear predictor effect was parameterized as a constant part plus a smooth time-varying part constrained to zero at the start of the domain, so that the constant and the time-varying components can be tested separately. ")
                else "",
                if (length(coding)) sprintf("Predictors: %s.", dance_fmer_list(coding)) else "")
  p3 <- sprintf("Interindividual variability was modelled with %s. The model assumed %s%s%s.",
                if (length(re_txt)) dance_fmer_list(re_txt) else "no random effects (curves from one participant treated as independent)",
                fam, if ((sp$rescale %||% 1) != 1) sprintf("; the outcome was divided by %g before fitting", sp$rescale) else "",
                if (isTRUE(sp$ar1)) sprintf("; residuals within a curve followed an AR(1) process with rho = %.2f", sp$rho) else "; residuals were independent given the random effects")
  p4 <- sprintf(paste0("Model and smoothing parameters were estimated with mgcv::%s (%s%s; Wood, 2017%s). Smooth components were tested with the",
                       " Wood (2013) tests; complete functional effects were tested against zero over the whole domain by the maximum standardized",
                       " deviation of %d simulated coefficient draws, which also gave %g%% simultaneous confidence bands (Ruppert, Wand, & Carroll, 2003;",
                       " Marra & Wood, 2012). The coefficient covariance was %s; coverage refers to the %d-point evaluation grid. Multiplicity across",
                       " predictors was handled with the %s procedure%s, separately from the simultaneous inference across the functional domain."),
                fit$engine, if (fit$engine == "bam" && sp$method == "fREML") "fast restricted maximum likelihood" else sp$method,
                if (isTRUE(sp$discrete) && fit$engine == "bam") ", with discretized covariates" else "",
                if (fit$engine == "bam") "; Wood, Goude, & Shaw, 2015" else "",
                sp$n_sim, 100 * sp$conf, sub("^[A-Za-z]+: ", "", fit$V_label), length(fit$grid),
                c(holm = "Holm (1979)", BH = "Benjamini-Hochberg (1995) false-discovery-rate", bonferroni = "Bonferroni", none = "no adjustment")[[sp$adjust]],
                if (sp$adjust == "none") " (none)" else "")
  p5 <- if (!is.null(o$decomposition)) sprintf(paste0("Model-implied random-effect covariance functions were derived from the estimated random-effect",
                       " covariance of each component, K(s,t) = B(s)'GB(t), not from the covariance of the predicted individual curves; the conditional",
                       " variance was decomposed over the domain into its components%s."),
                       if (!is.null(o$decomposition$icc)) sprintf(" and the functional intraclass correlation was defined as %s", o$decomposition$icc_definition) else "") else NULL
  p6 <- "Functional effect sizes were the integrated mean difference, integrated absolute difference and root-mean-square functional difference (integrals over the domain by the trapezoid rule, divided by its length) and the maximum absolute difference with its location."
  c(p1, p2, p3, p4, p5, p6, sprintf("Software: R %s, mgcv %s.", fit$versions[["R"]], fit$versions[["mgcv"]]))
}

# ---- RESULTS -------------------------------------------------------------------------------
dance_fmer_results_text <- function(fit, o, outcome = "the outcome", units = "") {
  out <- character(0); tl <- function(x) dance_fmer_time_label(x, fit$time)
  u <- if (nzchar(units)) paste0(" ", units) else ""
  tst <- o$tests
  for (pred in unique(fit$code$terms$predictor)) {
    if (is.null(tst)) break
    r <- tst[tst$predictor == pred, , drop = FALSE]
    ce <- r[r$component == "complete effect", , drop = FALSE]
    tv <- r[startsWith(r$component, "time-varying"), , drop = FALSE]
    adj <- setdiff(unique(fit$code$terms$predictor), pred)
    if (nrow(ce)) {
      sig <- ce$p_adj[1] < (1 - fit$spec$conf)
      out <- c(out, sprintf("%s%s %s associated with the functional trajectory of %s (simultaneous sup-t = %s, %s%s).",
        if (length(adj)) sprintf("After adjustment for %s, ", dance_fmer_list(adj)) else "", pred,
        if (sig) "was" else "was not detectably", outcome, dance_fmer_fmt(ce$statistic[1]), dance_fmer_fmt_p(ce$p[1]),
        if (ce$adjust[1] != "none") sprintf(", %s-adjusted %s", c(holm = "Holm", BH = "Benjamini-Hochberg", bonferroni = "Bonferroni")[[ce$adjust[1]]], dance_fmer_fmt_p(ce$p_adj[1])) else ""))
      if (!sig) out <- c(out, "This is not evidence that the trajectories are the same; the band shows which differences remain compatible with the data.")
    }
    if (nrow(tv)) {
      tv_sig <- any(tv$p < (1 - fit$spec$conf))
      out <- c(out, sprintf("The test of the time-varying part of this effect %s (%s); %s",
        if (tv_sig) "indicated that it changed across the domain" else "did not indicate that it changed across the domain",
        paste(sprintf("F = %s, edf = %s, %s", dance_fmer_fmt(tv$statistic), dance_fmer_fmt(tv$edf), dance_fmer_fmt_p(tv$p)), collapse = "; "),
        if (tv_sig) "the effect was temporally heterogeneous." else "a constant shift is compatible with the data."))
    }
    for (cf in Filter(function(z) fit$code$terms$predictor[match(z$col, fit$code$terms$col)] == pred, o$coef)) {
      iv <- cf$intervals; es <- cf$effect
      cc <- fit$code$coding[[pred]]
      unit_txt <- if (!is.null(cc) && cc$type %in% c("continuous", "ordinal_numeric"))
        sprintf("A %s increase in %s", if (identical(cc$scaling, "z")) "one-standard-deviation" else "one-unit", pred) else cf$label
      if (nrow(iv)) {
        out <- c(out, sprintf("%s: the %g%% simultaneous band excluded zero %s. The largest estimated difference was %s%s at %s.",
          unit_txt, 100 * fit$spec$conf,
          dance_fmer_list(sprintf("from %s to %s (%s)", tl(iv$start), tl(iv$end), ifelse(iv$direction == "positive", "higher", "lower"))),
          dance_fmer_fmt(es$max_sign * es$max_abs), u, tl(es$max_at)))
      } else {
        out <- c(out, sprintf("%s: the estimated coefficient function did not differ significantly from zero at any evaluated index value under the %g%% simultaneous band (largest estimate %s%s at %s).",
          unit_txt, 100 * fit$spec$conf, dance_fmer_fmt(es$max_sign * es$max_abs), u, tl(es$max_at)))
      }
    }
  }
  for (cn in o$contrasts) {
    iv <- cn$intervals; es <- cn$effect
    if (nrow(iv)) out <- c(out, sprintf(paste0("Functional contrast %s: the %g%% simultaneous band excluded zero %s. Integrated mean difference %s%s,",
                                               " integrated absolute difference %s%s, RMS functional difference %s%s; maximum %s%s at %s."),
      cn$label, 100 * fit$spec$conf, dance_fmer_list(sprintf("from %s to %s (%s)", tl(iv$start), tl(iv$end), ifelse(iv$direction == "positive", "A higher", "A lower"))),
      dance_fmer_fmt(es$IMD), u, dance_fmer_fmt(es$IAD), u, dance_fmer_fmt(es$RMSFD), u, dance_fmer_fmt(es$max_sign * es$max_abs), u, tl(es$max_at)))
    else out <- c(out, sprintf("Functional contrast %s: the estimated contrast did not differ significantly from zero at any evaluated region under the selected simultaneous inference procedure (integrated absolute difference %s%s).",
      cn$label, dance_fmer_fmt(es$IAD), u))
  }
  r2 <- o$r2
  out <- c(out, sprintf(paste0("The fixed effects explained %s of the within-index variance (integrated R-squared = 1 - integral SSE / integral SST, population predictions);",
                               " with the random effects the integrated R-squared was %s (in sample)."),
                        dance_fmer_fmt(r2$integrated_population), dance_fmer_fmt(r2$integrated_conditional)))
  dec <- o$decomposition
  if (!is.null(dec)) {
    for (j in seq_len(ncol(dec$V))) {
      v <- dec$V[, j]
      if (max(v) < 1e-8 * max(dec$total)) { out <- c(out, sprintf("The variance of the %s was estimated as negligible.", colnames(dec$V)[j])); next }
      out <- c(out, sprintf("After accounting for the fixed effects, the model-implied variance of the %s was greatest at %s and lowest at %s (SD %s to %s%s).",
        colnames(dec$V)[j], tl(fit$grid[which.max(v)]), tl(fit$grid[which.min(v)]), dance_fmer_fmt(sqrt(min(v))), dance_fmer_fmt(sqrt(max(v))), u))
    }
    if (!is.null(dec$icc))
      out <- c(out, sprintf(paste0("The proportion of conditional variance attributable to %s differences ranged from %s%% to %s%% across the domain",
                                   " (ratio of integrated variances %s%%; average of the time-varying ratio %s%%). This is a model-implied variance share,",
                                   " not test-retest reliability unless the design contains repeated administrations."),
        dec$icc_label, dance_fmer_fmt(100 * min(dec$icc), 1), dance_fmer_fmt(100 * max(dec$icc), 1),
        dance_fmer_fmt(100 * dec$icc_integrated, 1), dance_fmer_fmt(100 * dec$icc_mean, 1)))
  }
  out
}

# Extra sections, each only when its analysis was run.
dance_fmer_fpca_text <- function(fp, fit) {
  if (is.null(fp) || !isTRUE(fp$ok)) return(character(0))
  tgt <- c(model = "the model-implied covariance of the random functions", fixed_resid = "the residual curves after the fixed effects",
           cond_resid = "the residual curves after the conditional prediction", unconditional = "the observed curves (unconditional)")[[fp$target]]
  # the smallest number of components reaching 90%; when the computed ones do
  # not reach it, all of them, and the text says that 90% was not reached
  hit <- which(fp$cumulative >= 0.9)
  n <- if (length(hit)) max(1, hit[1]) else length(fp$cumulative)
  sprintf(paste0("Eigendecomposition of %s %s %d component%s accounting for %s%% of the functional variance (first: %s%%).",
                 " Component labels are descriptive; eigenfunction signs are arbitrary, and data-driven components are not physiological mechanisms."),
          tgt, if (length(hit)) "identified" else "did not reach 90% of the variance within the", n, if (n > 1) "s" else "",
          dance_fmer_fmt(100 * fp$cumulative[n], 1), dance_fmer_fmt(100 * fp$share[1], 1))
}

dance_fmer_items_text <- function(it, fit = it$base, templates = NULL) {
  if (is.null(it) || !isTRUE(it$ok)) return(character(0))
  tab <- it$table; tl <- function(x) dance_fmer_time_label(x, it$time)
  sig <- tab[tab$p_adj < .05, , drop = FALSE]
  out <- sprintf(paste0("Functional criterion-related analyses (%s models, %d items, %s adjustment) found %d item%s whose functional item signature differed from zero",
                        " under the simultaneous band%s."),
                 c(separate = "separate", adjusted = "mutually adjusted", penalized = "penalized multivariable")[[it$mode]], nrow(tab),
                 tab$adjust[1], nrow(sig), if (nrow(sig) == 1) "" else "s",
                 if (nrow(sig)) paste0(": ", paste(sprintf("%s (%s; largest effect at %s, %s; integrated absolute effect %s)", sig$item,
                   dance_fmer_fmt_p(sig$p_adj), sig$max_at_label, sig$max_direction, dance_fmer_fmt(sig$IAD)), collapse = "; ")) else "")
  if (!nrow(sig)) out <- c(out, "Non-significant signatures are not evidence that an item is unrelated to the outcome.")
  c(out, "Functional item signatures describe associations with an external functional criterion; they are not on their own evidence of construct validity, and clusters of signatures are not latent factors.")
}

dance_fmer_cv_text <- function(cv) {
  if (is.null(cv) || !isTRUE(cv$ok)) return(character(0))
  s <- cv$summary
  sch <- c(participant = sprintf("participant-level %d-fold", cv$k), cluster = sprintf("cluster-level %d-fold", cv$k), lopo = "leave-one-participant-out",
           within = sprintf("within-participant %d-fold", cv$k), curve = sprintf("curve-level %d-fold", cv$k))[[cv$scheme]]
  txt <- sprintf("Under %s cross-validation%s, %s. %s",
                 sch, if (cv$repeats > 1) sprintf(" (%d repeats)", cv$repeats) else "",
                 dance_fmer_list(sprintf("%s had RMSE %s (predictive R-squared %s)", s$model, dance_fmer_fmt(s$RMSE, 3), dance_fmer_fmt(s$R2_pred, 3))),
                 cv$prediction_note)
  if (!is.null(cv$paired) && nrow(cv$paired)) txt <- c(txt, paste(sprintf(
    "Relative to %s, the participant-level mean squared error of %s differed by %s (95%% CI %s to %s)%s.",
    cv$paired$versus, cv$paired$model, dance_fmer_fmt(cv$paired$mean_diff_mse, 3), dance_fmer_fmt(cv$paired$lo, 3), dance_fmer_fmt(cv$paired$hi, 3),
    ifelse(cv$paired$lo > 0 | cv$paired$hi < 0, "", "; the comparison is inconclusive")), collapse = " "))
  txt
}

dance_fmer_hybrid_text <- function(fit, comp = NULL, dep = NULL, insample = NULL, cv = NULL) {
  if (is.null(fit$hybrid) && is.null(fit$two_stage)) return(character(0))
  hs <- fit$hspec; tl <- function(x) dance_fmer_time_label(x, fit$time)
  out <- sprintf("The hybrid model combined the parametric trajectory (%d harmonic%s of period %g h%s) with %s.",
                 hs$n_harmonics, if (hs$n_harmonics > 1) "s" else "", hs$period,
                 if (hs$trend != "none") sprintf(", %s trend%s", hs$trend, if (!is.null(hs$tau)) sprintf(" with time constant %s h%s", dance_fmer_fmt(hs$tau), if (!is.null(hs$tau_profile)) " profiled by maximum likelihood and then held fixed" else " held fixed") else "") else "",
                 if (identical(hs$strategy, "joint")) "functional corrections orthogonalized against every parametric column, estimated jointly"
                 else sprintf("a functional model estimated in a second stage (%s); this two-stage estimate is exploratory and does not carry the first-stage uncertainty", hs$strategy))
  if (!is.null(insample) && all(c("parametric", "hybrid") %in% insample$model)) {
    a <- insample[insample$model == "parametric", ]; b <- insample[insample$model == "hybrid", ]
    out <- c(out, sprintf("In sample (maximum-likelihood refits), the hybrid model had AIC %s against %s for the parametric model; improved in-sample fit does not by itself show improved generalization.",
                          dance_fmer_fmt(b$AIC, 1), dance_fmer_fmt(a$AIC, 1)))
  }
  if (!is.null(comp$bands$correction)) {
    b <- comp$bands$correction; iv <- dance_fmer_intervals(fit$grid, b$est, b$slo, b$shi)
    out <- c(out, if (nrow(iv)) sprintf("The additional functional component identified systematic departures from the parametric trajectory %s.",
                                       dance_fmer_list(sprintf("from %s to %s", tl(iv$start), tl(iv$end))))
                  else "The additional functional component did not depart significantly from zero anywhere under the simultaneous band.")
  }
  for (nm in names(dep)) if (!is.null(dep[[nm]]$intervals) && nrow(dep[[nm]]$intervals))
    out <- c(out, sprintf("The effect of %s departed from its parametric representation %s.", nm,
                          dance_fmer_list(sprintf("from %s to %s", tl(dep[[nm]]$intervals$start), tl(dep[[nm]]$intervals$end)))))
  c(out, "Departures from the parametric model describe where it fits these data less well; they are not on their own evidence against the theory behind it.")
}

# ---- LIMITATIONS (only those that apply) ------------------------------------------------------
dance_fmer_limitations <- function(fit, o = NULL, items = NULL, cv = NULL) {
  s <- fit$summary; L <- character(0)
  if (s$obs_per_curve[2] < 10) L <- c(L, sprintf("Curves had few observations (median %g), which limits how much curve-specific shape the random functions can capture.", s$obs_per_curve[2]))
  if (s$n_participants < 30) L <- c(L, sprintf("With %d participants, the random-effect variances and the functional covariance are imprecise.", s$n_participants))
  cov_min <- min(s$coverage$share)
  if (cov_min < 0.8) L <- c(L, sprintf("Coverage of the domain was uneven (as few as %d%% of curves observed at some index values); estimates there rest on fewer curves.", round(100 * cov_min)))
  if (any(grepl("few|fewer", fit$warnings))) L <- c(L, "Some predictor categories or grouping levels were sparse (see the warnings).")
  L <- c(L, sprintf("Inference is approximate: the bands use the %s and are simultaneous over a %d-point grid.", sub(":.*", "", fit$V_label), length(fit$grid)))
  if (identical(fit$V_label, NULL) || grepl("^Vp", fit$V_label)) L <- c(L, "Smoothing-parameter uncertainty is not included in the bands.")
  if (any(vapply(fit$spec$random %||% list(), function(r) r$type == "fs", logical(1))))
    L <- c(L, "Factor-smooth random functions impose a spline-structured covariance; the model-implied variance can be inflated near the ends of the domain.")
  if (!is.null(fit$pcre)) L <- c(L, "The eigenfunctions of the FPC random effects were estimated in a first step and treated as fixed.")
  if (!is.null(o$decomposition) && s$curves_per_participant[3] <= 1) L <- c(L, "Each participant contributed one curve, so participant-level variability cannot be separated from day- or scenario-specific variability.")
  if (!is.null(fit$spec$bounds)) {
    f <- dance_fmer_fitted(fit, "response")$conditional * (fit$spec$rescale %||% 1)
    if (any(f < fit$spec$bounds[1] | f > fit$spec$bounds[2])) L <- c(L, "The Gaussian model predicts values outside the outcome's possible range at some points (not clipped).")
  }
  if (!is.null(fit$two_stage)) L <- c(L, "The two-stage hybrid estimate does not propagate the uncertainty of the parametric first stage.")
  if (!is.null(items) && isTRUE(items$ok)) {
    L <- c(L, sprintf("The item analyses are %d tests on the same data; signatures and their similarity are exploratory.", nrow(items$table)))
    if (any(items$frequencies$sparse)) L <- c(L, "Some item response categories were sparse.")
  }
  if (is.null(cv)) L <- c(L, "No out-of-sample validation was run; the explained variance is in-sample.")
  L <- c(L, "Statistical models of the functional trajectory do not identify its generating mechanisms.")
  unique(L)
}

# ---- FIGURE CAPTIONS ---------------------------------------------------------------------------
dance_fmer_captions <- function(fit, outcome = "the outcome", units = "") {
  lvl <- 100 * fit$spec$conf; ax <- tolower(fit$time$label %||% "the functional index")
  u <- if (nzchar(units)) sprintf(" (%s)", units) else ""
  band <- sprintf("shaded: %g%% simultaneous confidence band over the evaluation grid (coefficient simulation, %s); thin lines: pointwise %g%% limits", lvl, sub(":.*", "", fit$V_label), lvl)
  list(
    coefficient = sprintf("Estimated coefficient function of a predictor: the expected difference in %s%s per unit of the coded predictor across %s, holding the other predictors fixed; %s. Regions where the band excludes zero are marked.", outcome, u, ax, band),
    trajectories = sprintf("Population-level predicted trajectories of %s%s across %s (fixed effects only; individual random effects not included), at the stated predictor values with the others at their mean or reference; %s.", outcome, u, ax, band),
    contrast = sprintf("Functional contrast: the difference between two predicted population trajectories of %s%s across %s, in outcome units; %s. A band that includes zero is not evidence of equivalence.", outcome, u, ax, band),
    individual = sprintf("Conditional (subject-specific) predicted trajectories of %s: the population trajectory plus each participant's estimated random deviation. These are shrunken model predictions, not observed trajectories.", outcome),
    variance = sprintf("Model-implied variance of each random component across %s (squared outcome units), derived from the estimated random-effect covariance, not from the predicted individual curves.", ax),
    covariance = sprintf("Model-implied covariance (squared outcome units) and correlation (-1 to 1) of the random functions between pairs of index values; correlations are masked where the variance is near zero."),
    decomposition = sprintf("Decomposition of the conditional variance of %s across %s into the random components and the residual (stacked), with the functional ICC (share of the participant component).", outcome, ax),
    fpca = "Eigenfunctions of the chosen covariance target, with the mean function plus and minus a multiple of each component (sign arbitrary).",
    heatmap = sprintf("Functional item signatures: estimated coefficient function of each item (rows) across %s (columns); colour diverges at zero; marked cells: the %g%% simultaneous band excludes zero.", ax, lvl),
    diagnostics = "Residual diagnostics of the fitted model (residual type stated on each panel).")
}

# ---- THE REPORT --------------------------------------------------------------------------------
dance_fmer_report <- function(fit, o, mode = "integrated", outcome = "the outcome", units = "",
                              fpca = NULL, items = NULL, cv = NULL, hybrid = NULL) {
  M <- dance_fmer_methods_text(fit, o, outcome, units)
  R <- c(dance_fmer_results_text(fit, o, outcome, units), dance_fmer_fpca_text(fpca, fit), dance_fmer_items_text(items),
         dance_fmer_cv_text(cv), if (!is.null(hybrid)) dance_fmer_hybrid_text(fit, hybrid$components, hybrid$departures, hybrid$insample, cv))
  Lm <- dance_fmer_limitations(fit, o, items, cv)
  refs <- dance_fmer_bibliography(dance_fmer_refs_used(fit, o, c(if (!is.null(items)) "holm1979", if (!is.null(cv)) "lin1989",
                                                              if (!is.null(fpca) && identical(fpca$target, "model")) "di2009", if (isTRUE(fit$spec$select)) "ghosal2026")))
  cap <- dance_fmer_captions(fit, outcome, units)
  sec <- function(h, x) c(paste("##", h), "", paste(x, collapse = "\n\n"), "")
  switch(mode,
    concise = c(R[1:min(4, length(R))]),
    methods = sec("Methods", M),
    results = sec("Results", R),
    integrated = c(sec("Methods", M), sec("Results", R)),
    interpretation = c(sec("Results", R), sec("Interpretation", c(
      "Coefficient functions are differences in the expected trajectory associated with a predictor, conditional on the other predictors; they are associations, not effects of an intervention.",
      "Random-effect variance and covariance describe how participants' trajectories differ beyond the predictors, under the model's covariance structure.",
      "Regions where a band excludes zero are supported by the simultaneous inference; their boundaries are estimates, not change points."))),
    captions = sec("Figure captions", sprintf("**%s.** %s", names(cap), unlist(cap))),
    limitations = sec("Limitations", Lm),
    supplementary = c(sec("Methods", M), sec("Model", c(sprintf("Formula: `%s`", fit$formula), sprintf("Equation: $%s$", dance_fmer_equation(fit)))),
                      sec("Results", R), sec("Limitations", Lm), sec("Figure captions", sprintf("**%s.** %s", names(cap), unlist(cap))),
                      sec("References", refs)),
    c(sec("Methods", M), sec("Results", R), sec("Limitations", Lm), sec("References", refs)))
}

# BibTeX for the references used (and the mgcv package citation).
DANCE_FMER_BIBTEX <- c(
  scheipl2015 = "@article{scheipl2015, author = {Scheipl, Fabian and Staicu, Ana-Maria and Greven, Sonja}, title = {Functional Additive Mixed Models}, journal = {Journal of Computational and Graphical Statistics}, volume = {24}, number = {2}, pages = {477--501}, year = {2015}, doi = {10.1080/10618600.2014.901914}}",
  scheipl2016 = "@article{scheipl2016, author = {Scheipl, Fabian and Gertheiss, Jan and Greven, Sonja}, title = {Generalized functional additive mixed models}, journal = {Electronic Journal of Statistics}, volume = {10}, number = {1}, pages = {1455--1492}, year = {2016}, doi = {10.1214/16-EJS1145}}",
  wood2017 = "@book{wood2017, author = {Wood, Simon N.}, title = {Generalized Additive Models: An Introduction with R}, edition = {2}, publisher = {Chapman and Hall/CRC}, year = {2017}}",
  wood2015 = "@article{wood2015, author = {Wood, Simon N. and Goude, Yannig and Shaw, Simon}, title = {Generalized additive models for large data sets}, journal = {Journal of the Royal Statistical Society: Series C}, volume = {64}, number = {1}, pages = {139--155}, year = {2015}, doi = {10.1111/rssc.12068}}",
  wood2017b = "@article{wood2017b, author = {Wood, Simon N. and Li, Zheyuan and Shaddick, Gavin and Augustin, Nicole H.}, title = {Generalized Additive Models for Gigadata: Modeling the {U.K.} Black Smoke Network Daily Data}, journal = {Journal of the American Statistical Association}, volume = {112}, number = {519}, pages = {1199--1210}, year = {2017}, doi = {10.1080/01621459.2016.1195744}}",
  wood2016 = "@article{wood2016, author = {Wood, Simon N. and Pya, Natalya and S{\\\"a}fken, Benjamin}, title = {Smoothing Parameter and Model Selection for General Smooth Models}, journal = {Journal of the American Statistical Association}, volume = {111}, number = {516}, pages = {1548--1563}, year = {2016}, doi = {10.1080/01621459.2016.1180986}}",
  wood2013 = "@article{wood2013, author = {Wood, Simon N.}, title = {On p-values for smooth components of an extended generalized additive model}, journal = {Biometrika}, volume = {100}, number = {1}, pages = {221--228}, year = {2013}, doi = {10.1093/biomet/ass048}}",
  marra2012 = "@article{marra2012, author = {Marra, Giampiero and Wood, Simon N.}, title = {Coverage Properties of Confidence Intervals for Generalized Additive Model Components}, journal = {Scandinavian Journal of Statistics}, volume = {39}, number = {1}, pages = {53--74}, year = {2012}, doi = {10.1111/j.1467-9469.2011.00760.x}}",
  ruppert2003 = "@book{ruppert2003, author = {Ruppert, David and Wand, Matt P. and Carroll, Raymond J.}, title = {Semiparametric Regression}, publisher = {Cambridge University Press}, year = {2003}}",
  ramsay2005 = "@book{ramsay2005, author = {Ramsay, James O. and Silverman, Bernard W.}, title = {Functional Data Analysis}, edition = {2}, publisher = {Springer}, year = {2005}}",
  kokoszka2017 = "@book{kokoszka2017, author = {Kokoszka, Piotr and Reimherr, Matthew}, title = {Introduction to Functional Data Analysis}, publisher = {Chapman and Hall/CRC}, year = {2017}}",
  di2009 = "@article{di2009, author = {Di, Chong-Zhi and Crainiceanu, Ciprian M. and Caffo, Brian S. and Punjabi, Naresh M.}, title = {Multilevel functional principal component analysis}, journal = {The Annals of Applied Statistics}, volume = {3}, number = {1}, pages = {458--488}, year = {2009}, doi = {10.1214/08-AOAS206}}",
  ghosal2026 = "@article{ghosal2026, author = {Ghosal, Rahul and Matabuena, Marcos and Saha, Enakshi}, title = {Variable Selection for Fixed and Random Effects in Multilevel Functional Mixed Effects Models}, journal = {Statistics in Medicine}, volume = {45}, pages = {e70694}, year = {2026}, doi = {10.1002/sim.70694}}",
  lin1989 = "@article{lin1989, author = {Lin, Lawrence I-Kuei}, title = {A concordance correlation coefficient to evaluate reproducibility}, journal = {Biometrics}, volume = {45}, number = {1}, pages = {255--268}, year = {1989}, doi = {10.2307/2532051}}",
  dunn1996 = "@article{dunn1996, author = {Dunn, Peter K. and Smyth, Gordon K.}, title = {Randomized Quantile Residuals}, journal = {Journal of Computational and Graphical Statistics}, volume = {5}, number = {3}, pages = {236--244}, year = {1996}, doi = {10.1080/10618600.1996.10474708}}",
  smithson2006 = "@article{smithson2006, author = {Smithson, Michael and Verkuilen, Jay}, title = {A better lemon squeezer? Maximum-likelihood regression with beta-distributed dependent variables}, journal = {Psychological Methods}, volume = {11}, number = {1}, pages = {54--71}, year = {2006}, doi = {10.1037/1082-989X.11.1.54}}",
  holm1979 = "@article{holm1979, author = {Holm, Sture}, title = {A simple sequentially rejective multiple test procedure}, journal = {Scandinavian Journal of Statistics}, volume = {6}, number = {2}, pages = {65--70}, year = {1979}}",
  bh1995 = "@article{bh1995, author = {Benjamini, Yoav and Hochberg, Yosef}, title = {Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing}, journal = {Journal of the Royal Statistical Society: Series B}, volume = {57}, number = {1}, pages = {289--300}, year = {1995}, doi = {10.1111/j.2517-6161.1995.tb02031.x}}")

dance_fmer_bibtex <- function(keys) {
  pk <- tryCatch(paste(utils::toBibtex(utils::citation("mgcv")[1]), collapse = "\n"), error = function(e) NULL)
  c(unname(DANCE_FMER_BIBTEX[intersect(keys, names(DANCE_FMER_BIBTEX))]), pk)
}

# The model specification table (what was fitted, in words).
dance_fmer_spec_table <- function(fit, extra = list()) {
  sp <- fit$spec; s <- fit$summary; tt <- fit$code$terms
  re <- vapply(sp$random %||% list(), function(r) sprintf("%s (%s)", dance_fmer_factor_label(r$factor, sp), r$type), "")
  coding <- vapply(names(fit$code$coding), function(nm) { cc <- fit$code$coding[[nm]]
    if (cc$type %in% c("continuous", "ordinal_numeric")) sprintf("%s: %s, scaling %s (centre %.4g, scale %.4g)", nm, cc$type, cc$scaling, cc$center, cc$scale)
    else sprintf("%s: %s, %s coding, reference %s", nm, cc$type, cc$contrast, cc$ref) }, "")
  rows <- c(
    "Model type" = if (!is.null(fit$hybrid)) "Hybrid parametric-functional regression (joint)" else if (!is.null(fit$two_stage)) sprintf("Hybrid, two-stage (%s)", fit$two_stage) else "Functional mixed-effects regression",
    "Estimation engine" = sprintf("mgcv::%s", fit$engine),
    "Outcome" = extra$outcome %||% "y",
    "Functional index" = fit$time$label %||% "",
    "Distribution and link" = sprintf("%s, %s link", fit$family$family, fit$family$link),
    "Participants / curves / observations" = sprintf("%d / %d / %d%s", s$n_participants, s$n_curves, s$n_obs,
                                                     if (length(fit$excluded)) sprintf(" (%d excluded for a missing predictor value)", length(fit$excluded)) else ""),
    "Functional domain" = sprintf("%s to %s (%d distinct index values%s)", dance_fmer_time_label(s$domain[1], fit$time), dance_fmer_time_label(s$domain[2], fit$time),
                                  s$n_unique_t, if (isTRUE(s$equally_spaced)) ", equally spaced" else ", unequally spaced"),
    "Fixed-effect terms" = if (nrow(tt)) paste(sprintf("%s [%s]", tt$label, tt$effect), collapse = "; ") else "mean function only",
    "Random-effect terms" = if (length(re)) paste(re, collapse = "; ") else "none",
    "Basis" = sprintf("%s%s; k = %d (mean), %d (effects), %d (random), %d (nonlinear)", sp$bs, if (isTRUE(sp$cyclic)) sprintf(", cyclic (period %g)", sp$period) else "",
                      sp$k_mean, sp$k_fixed, sp$k_re, sp$k_nonlin),
    "Estimation method" = sprintf("%s%s%s", sp$method, if (isTRUE(sp$discrete) && fit$engine == "bam") ", discretized covariates" else "", if (isTRUE(sp$select)) ", double-penalty selection" else ""),
    "Residual covariance" = if (isTRUE(sp$ar1)) sprintf("AR(1) within curves, rho = %.2f", sp$rho) else "independent given the random effects",
    "Missing data" = "observations analysed as recorded; missing observations are absent rows (no imputation); curves need not be complete",
    "Scaling and contrast coding" = if (length(coding)) paste(coding, collapse = "; ") else "none",
    "Outcome transformation" = paste(c(if ((sp$rescale %||% 1) != 1) sprintf("divided by %g", sp$rescale), if (identical(sp$boundary, "squeeze")) "Smithson-Verkuilen transformation"), collapse = "; ") %||% "",
    "Confidence bands" = sprintf("%g%% simultaneous (coefficient simulation, %d draws, seed %s) and pointwise; covariance %s", 100 * sp$conf, sp$n_sim, sp$seed, sub(":.*", "", fit$V_label)),
    "Multiplicity" = sprintf("%s across predictors (per kind of test)", sp$adjust),
    "Formula" = fit$formula,
    "Software" = sprintf("R %s, mgcv %s", fit$versions[["R"]], fit$versions[["mgcv"]]))
  rows[["Outcome transformation"]] <- if (nzchar(rows[["Outcome transformation"]])) rows[["Outcome transformation"]] else "none"
  data.frame(Item = names(rows), Value = unname(rows), stringsAsFactors = FALSE)
}

# Windows from text: "name: start - end", one per line. Clock times (HH:MM)
# are converted to the index; a window ending before it starts runs past
# midnight.
dance_fmer_parse_windows <- function(text, info, source = "user-defined") {
  lines <- trimws(strsplit(text %||% "", "\n")[[1]]); lines <- lines[nzchar(lines)]
  if (!length(lines)) return(NULL)
  rows <- lapply(seq_along(lines), function(i) {
    # an optional name (with a letter, no colon) before the first colon, then
    # "start - end" (numbers or clock times)
    nm <- sprintf("window %d", i); rest <- lines[i]
    mn <- regmatches(rest, regexec("^([^:]*[A-Za-z][^:]*):\\s*(.*)$", rest, perl = TRUE))[[1]]
    if (length(mn) == 3) { nm <- trimws(mn[2]); rest <- mn[3] }
    mt <- regmatches(rest, regexec("^\\s*([0-9.:h]+)\\s*-\\s*([0-9.:h]+)\\s*$", rest, perl = TRUE))[[1]]
    if (length(mt) != 3) return(NULL)
    m <- c(lines[i], nm, mt[2], mt[3])
    a <- dance_fmer_parse_time(m[3]); b <- dance_fmer_parse_time(m[4])
    clock_txt <- grepl(":", m[3]) || grepl(":", m[4])
    if (clock_txt && isTRUE(info$clock) && is.finite(info$clock_origin %||% NA)) {
      lo <- info$domain[1]
      a <- a - info$clock_origin; while (a < lo - 1e-9) a <- a + 24
      b <- b - info$clock_origin; while (b < a) b <- b + 24
    }
    if (!is.finite(a) || !is.finite(b) || b <= a) return(NULL)
    data.frame(name = trimws(m[2]), start = a, end = b, source = source, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out) || !nrow(out)) NULL else out
}

# Population trajectories with ONE predictor set and the others averaged over
# the participants (identity link, linear terms: exact through the coded means).
dance_fmer_trajectory_marginal <- function(fit, values) {
  if (!identical(fit$family$link, "identity") || any(!fit$code$terms$effect %in% c("tv_linear", "const_linear"))) return(NULL)
  first <- fit$data[!duplicated(fit$data$.id), , drop = FALSE]
  cols <- fit$code$terms$col
  cv <- lapply(stats::setNames(cols, cols), function(cl) mean(first[[cl]]))
  set <- dance_fmer_scenario(fit$code, values, "mean")
  for (nm in names(values)) {
    mine <- fit$code$terms$col[fit$code$terms$predictor == nm]
    for (cl in mine) cv[[cl]] <- set[[cl]]
  }
  for (cl in fit$code$terms$col[fit$code$terms$kind == "interaction"])
    if (any(vapply(names(values), function(nm) grepl(dance_fmer_safe(nm), cl, fixed = TRUE), logical(1)))) cv[[cl]] <- set[[cl]]
  b <- dance_fmer_band(fit, dance_fmer_X(fit, dance_fmer_newdata(fit, t = fit$grid, coded = cv)))[[1]]
  if ((fit$spec$rescale %||% 1) != 1) b[] <- lapply(b, function(v) v * fit$spec$rescale)
  b
}


# The report's Markdown as HTML. "<" and ">" in category or predictor names
# ("<50y", "<high dose") are shown as written, never read as HTML tags (the
# report text itself uses no HTML).
dance_fmer_md_html <- function(md) {
  md <- gsub("<", "&lt;", paste(md, collapse = "\n"), fixed = TRUE)
  md <- gsub(">", "&gt;", md, fixed = TRUE)
  commonmark::markdown_html(md)
}
