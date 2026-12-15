# ==============================================================================
# tests/testthat/test-fmer.R -- the FMER helpers against known answers
# (server/08r-08y). The simulation validation of estimators (coverage, bias,
# false-positive rates over repeated runs) is separate; these pin the
# arithmetic and the rules.
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
app_dir <- if (dir.exists("server")) "." else if (dir.exists("../../server")) "../.." else "DANCE"
`%||%` <- function(a, b) if (is.null(a)) b else a
e <- new.env()
for (f in c("03_helpers_clock", "08_helpers_cosinor", "08d_helpers_traj", "02b_helpers_palette", "08r_helpers_fmer_data",
            "08s_helpers_fmer_fit", "08t_helpers_fmer_cov", "08u_helpers_fmer_items", "08v_helpers_fmer_hybrid",
            "08w_helpers_fmer_cv", "08x_helpers_fmer_report"))
  sys.source(file.path(app_dir, "server", paste0(f, ".R")), envir = e)

sim <- function(n = 40, times = 0:23, seed = 1, group_eff = function(t) 0, sd_id = 3) {
  set.seed(seed)
  g <- rep(c("a", "b"), length.out = n); x <- rnorm(n)
  Y <- t(sapply(seq_len(n), function(i) 10 + 5 * cos(2 * pi * times / 24) + (g[i] == "b") * group_eff(times) +
                 rnorm(1, 0, sd_id) + rnorm(length(times), 0, 1)))
  d <- e$dance_fmer_long_wide(Y, times, sprintf("P%02d", seq_len(n)), data.frame(g = g, x = x))
  e$dance_fmer_time(d, "index")
}

test_that("functional effect sizes are integrals over the domain, not means of grid values", {
  t <- c(seq(0, pi, length.out = 300), seq(pi, 2 * pi, length.out = 30)[-1])   # uneven spacing
  es <- e$dance_fmer_effect_sizes(t, sin(t))
  expect_equal(es$IMD, 0, tolerance = 2e-3)
  expect_equal(es$IAD, 2 / pi, tolerance = 2e-3)
  expect_equal(es$RMSFD, sqrt(0.5), tolerance = 2e-3)
  expect_equal(es$max_at, pi / 2, tolerance = 0.02)
  w <- e$dance_fmer_trap(c(0, 1, 3, 6)); expect_equal(sum(w * c(0, 1, 3, 6)), 18)          # exact for a line
})

test_that("supported intervals are interpolated where the band crosses the reference", {
  t <- 0:10; est <- t - 5
  iv <- e$dance_fmer_intervals(t, est, est - 1, est + 1)
  expect_equal(nrow(iv), 2)
  expect_equal(iv$end[iv$direction == "negative"], 4); expect_equal(iv$start[iv$direction == "positive"], 6)
  expect_equal(iv$max_est[iv$direction == "positive"], 5)
})

test_that("participant-level predictors are scaled over participants, not observations", {
  d <- sim(); d <- d[!(d$.id == "P01" & d$.t > 0), ]               # P01 keeps one observation
  code <- e$dance_fmer_code(d, list(list(name = "x", type = "continuous", scaling = "z")))
  per_id <- tapply(d$x, d$.id, `[`, 1)
  expect_equal(code$coding$x$center, mean(per_id)); expect_equal(code$coding$x$scale, sd(per_id))
  expect_identical(code$coding$x$level, "participant")
})

test_that("models the design cannot identify are refused with the reason", {
  d <- sim(n = 20)
  r1 <- e$dance_fmer_fit(d, e$dance_fmer_spec(random = list(list(factor = ".id", type = "fs"), list(factor = ".curve", type = "fs"))))
  expect_false(r1$ok); expect_match(r1$message, "one curve")
  r2 <- e$dance_fmer_fit(d, e$dance_fmer_spec(family = "binomial")); expect_false(r2$ok); expect_match(r2$message, "binomial")
  d3 <- d; d3$.y <- pmin(pmax((d3$.y - min(d3$.y)) / diff(range(d3$.y)), 0), 1)
  r3 <- e$dance_fmer_fit(d3, e$dance_fmer_spec(family = "betar")); expect_false(r3$ok); expect_match(r3$message, "exactly 0 or 1")
  r4 <- e$dance_fmer_fit(d, e$dance_fmer_spec(random = list(list(factor = ".id", type = "re_slope", var = "x_x"))),
                         list(list(name = "x", type = "continuous")))
  expect_false(r4$ok); expect_match(r4$message, "within participant|random slope")
  d5 <- d[!(d$.t %in% c(3, 4, 5)), ]; attr(d5, "fmer_time") <- attr(d, "fmer_time")
  r5 <- e$dance_fmer_fit(d5, e$dance_fmer_spec(ar1 = TRUE, rho = .3)); expect_false(r5$ok); expect_match(r5$message, "equally spaced")
})

test_that("the model-implied random-function covariance uses the prior the fit used", {
  d <- sim(n = 50)
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(k_re = 5, n_sim = 200, discrete = FALSE))
  m <- f$model; s <- m$smooth[[f$re_smooths]]; kb <- 5; j <- s$first.para:(s$first.para + kb - 1)
  X <- predict(m, type = "lpmatrix")
  prior_prec <- (solve(m$Vp) * m$sig2 - crossprod(X))[j, j]
  rc <- e$dance_fmer_re_cov(f)[[1]]
  expect_equal(unname(solve(rc$G) * m$sig2), unname(prior_prec), tolerance = 1e-6)
  # a scalar random intercept: the variance mgcv reports
  f2 <- e$dance_fmer_fit(d, e$dance_fmer_spec(random = list(list(factor = ".id", type = "re")), n_sim = 200))
  v <- e$dance_fmer_re_cov(f2)[[1]]$sd^2
  m2 <- f2$model; s2 <- m2$smooth[[f2$re_smooths]]; j2 <- s2$first.para
  X2 <- predict(m2, type = "lpmatrix")
  prec2 <- (solve(m2$Vp) * m2$sig2 - crossprod(X2))[j2, j2] / m2$sig2      # prior precision of one level
  expect_equal(unname(v), unname(1 / prec2), tolerance = 1e-5)
  dec <- e$dance_fmer_decomposition(f2)
  expect_equal(unname(dec$icc), rep(unname(v / (v + f2$model$sig2)), length(f2$grid)))
})

test_that("bands: SE from L V L', simultaneous wider than pointwise, joint wider than single", {
  d <- sim(group_eff = function(t) 2 * sin(2 * pi * t / 24))
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(n_sim = 3000), list(list(name = "g", type = "categorical")))
  L <- e$dance_fmer_coef_L(f, "x_g_b")
  b <- e$dance_fmer_band(f, L)[[1]]
  expect_equal(unname(b$se), unname(sqrt(rowSums((L %*% f$V) * L))), tolerance = 1e-8)
  expect_gt(attr(b, "crit"), qnorm(.975))
  bj <- e$dance_fmer_band(f, list(L, e$dance_fmer_X(f, e$dance_fmer_newdata(f))), joint = TRUE)
  expect_gte(attr(bj[[1]], "crit"), attr(b, "crit") - 0.05)
  # the contrast of the two groups is the coefficient function
  cn <- e$dance_fmer_contrast(f, list(g = "b"), list(g = "a"))
  expect_equal(cn$band$est, b$est, tolerance = 1e-8)
})

test_that("the hybrid correction is orthogonal to every parametric column", {
  d <- sim()
  h <- e$dance_fmer_hybrid_fit(d, e$dance_fmer_spec(n_sim = 200), list(list(name = "g", type = "categorical")),
                               e$dance_fmer_hybrid_spec(n_harmonics = 2, trend = "linear"))
  expect_true(h$ok)
  P <- cbind(1, as.matrix(h$data[, grep("^\\.h_", names(h$data))]), h$data$x_g_b)
  B <- unclass(h$data$Bcorr)
  expect_lt(max(abs(crossprod(P, B))) / max(abs(B)), 1e-6)
})

test_that("cross-validation folds refit the coding on training data only", {
  d <- sim(n = 30)
  folds <- e$dance_fmer_folds(d, "participant", k = 3, seed = 2)
  expect_equal(length(folds), 3); expect_true(all(Reduce(`+`, folds) == 1))
  tr <- d[!folds[[1]], ]; attr(tr, "fmer_time") <- attr(d, "fmer_time")
  f <- e$dance_fmer_fit(tr, e$dance_fmer_spec(n_sim = 200), list(list(name = "x", type = "continuous", scaling = "z")))
  expect_equal(f$code$coding$x$center, mean(tapply(tr$x, droplevels(tr$.id), `[`, 1)))
  # held-out participants get the population prediction
  p_new <- e$dance_fmer_predict_rows(f, d[folds[[1]], ], random = TRUE)
  p_pop <- e$dance_fmer_predict_rows(f, d[folds[[1]], ], random = FALSE)
  expect_equal(p_new, p_pop)
})

test_that("predictive metrics follow their formulas", {
  y <- c(1, 2, 3, 4, 5); m <- e$dance_fmer_metrics(y, y, 1:5, letters[1:5])$summary
  expect_equal(m$RMSE, 0); expect_equal(m$CCC, 1); expect_equal(m$R2_pred, 1)
  m2 <- e$dance_fmer_metrics(y, y + 1, 1:5, letters[1:5])$summary
  expect_equal(m2$CCC, 2 * var(y) / (2 * var(y) + 1)); expect_equal(m2$R2_pred, 1 - 5 / 10)
})

test_that("signature similarity measures behave as defined", {
  t <- seq(0, 24, length.out = 100); a <- sin(2 * pi * t / 24) + 0.3 * t / 24
  M <- rbind(a = a, b = 2 * a + 3, c = -a)
  expect_equal(e$dance_fmer_similarity(M, t, "fcor")["a", "b"], 1)
  expect_equal(e$dance_fmer_similarity(M, t, "cosine")["a", "c"], -1)
  expect_equal(e$dance_fmer_similarity(M, t, "shape")["a", "b"], 0, tolerance = 1e-12)
  expect_gt(e$dance_fmer_similarity(M, t, "euclid")["a", "b"], 0)
})

test_that("templates: the phase template is minus the derivative; unsafe user expressions are refused", {
  t <- seq(0, 24, length.out = 241); mu <- 5 + 3 * cos(2 * pi * (t - 15) / 24)
  tp <- e$dance_fmer_templates(t, mu, which = c("phase", "amplitude"))
  d <- -(-3 * 2 * pi / 24 * sin(2 * pi * (t - 15) / 24))
  expect_gt(cor(tp$phase, d), 0.999); expect_gt(cor(tp$amplitude, mu), 0.999)
  expect_null(e$dance_fmer_eval_template("system('ls')", t))
  expect_equal(e$dance_fmer_eval_template("sin(t) + 1", 1:3), sin(1:3) + 1)
})

test_that("windows and labels read clock time across midnight", {
  info <- list(clock = TRUE, clock_origin = 0, domain = c(8, 31))
  w <- e$dance_fmer_parse_windows("night: 22:00 - 04:00\n2 - 5", info)
  expect_equal(c(w$start[1], w$end[1]), c(22, 28)); expect_equal(w$name, c("night", "window 2"))
  expect_equal(e$dance_fmer_time_label(c(8, 31), info), c("08:00", "07:00 (+1d)"))
})

test_that("non-Gaussian families give link-scale coefficients, response-scale contrasts and their own tests", {
  set.seed(4); n <- 40; times <- 0:15; g <- rep(c("a", "b"), n / 2)
  eta <- t(sapply(seq_len(n), function(i) 1 + 0.6 * cos(2 * pi * times / 16) + (g[i] == "b") * 0.5 + rnorm(1, 0, .3)))
  d <- e$dance_fmer_long_wide(matrix(rpois(length(eta), exp(eta)), n), times, seq_len(n), data.frame(g = g))
  d <- e$dance_fmer_time(d, "index")
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(family = "poisson", n_sim = 500), list(list(name = "g", type = "categorical")))
  expect_true(f$ok)
  tst <- e$dance_fmer_tests(f)
  expect_true(all(c("Wald z", "Wood chi-square", "sup-t") %in% tst$test))
  cn <- e$dance_fmer_contrast(f, list(g = "b"), list(g = "a"))
  expect_identical(cn$scale, "response scale"); expect_true(all(cn$band$slo <= cn$band$shi))
  expect_match(e$dance_fmer_residuals(f)$type, "randomized quantile")
  expect_null(e$dance_fmer_decomposition(f)$icc)                 # no ICC off the Gaussian scale
  g2 <- e$dance_fmer_fit(d, e$dance_fmer_spec(family = "gaulss"))
  expect_false(g2$ok); expect_match(g2$message, "not available yet")
})

test_that("participants with a missing or blank predictor are left out with a note; duplicated predictors are refused", {
  d <- sim(n = 24)
  d$g[d$.id %in% c("P01", "P02")] <- NA; d$g[d$.id == "P03"] <- " "
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(n_sim = 200), list(list(name = "g", type = "categorical")))
  expect_true(f$ok)
  expect_setequal(f$excluded, c("P01", "P02", "P03"))
  expect_true(any(grepl("3 participant\\(s\\) left out .*g: 3.*21 analysed", f$warnings)))
  d2 <- sim(n = 24); d2$x2 <- 2 * d2$x + 1
  r <- e$dance_fmer_fit(d2, e$dance_fmer_spec(), list(list(name = "x", type = "continuous"), list(name = "x2", type = "continuous")))
  expect_false(r$ok); expect_match(r$message, "same information")
})

test_that("normal draws from a semi-definite covariance have that covariance", {
  set.seed(2); V <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 0), 3)
  z <- e$dance_fmer_rmvn(20000, V)
  expect_equal(cov(z), V, tolerance = 0.03)
  expect_true(all(z[, 3] == 0)); expect_equal(z[, 1], z[, 2], tolerance = 1e-6)
})

test_that("an unknown level is refused by name; the fPCA text works when 90% is not reached", {
  d <- sim(n = 20)
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(n_sim = 200), list(list(name = "g", type = "categorical")))
  expect_error(e$dance_fmer_trajectory(f, list(g = "zz")), "'zz' is not a level of g")
  fp <- list(ok = TRUE, target = "fixed_resid", cumulative = c(.5, .7), share = c(.5, .2), values = c(2, 1))
  expect_match(e$dance_fmer_fpca_text(fp, f), "did not reach 90% of the variance within the 2 components accounting for 70")
  fp$cumulative <- c(.5, .95); expect_match(e$dance_fmer_fpca_text(fp, f), "identified 2 components accounting for 95")
})

test_that("interactive figures: a band and its line are one legend entry; the legend is outside the axes; no 'sans' font", {
  sys.source(file.path(app_dir, "server", "08y_helpers_fmer_plots.R"), envir = e)
  e$DANCE_SERIES1 <- "#00a0b0"; e$DANCE_EMPHASIS <- "#c0392b"
  df <- do.call(rbind, lapply(c("ctrl", "case"), function(g) data.frame(t = 0:23, est = sin(0:23 / 4) + (g == "case"),
                                                                       slo = -1, shi = 2, group = g)))
  w <- e$dance_fmer_plotly(e$dance_fmer_gg_lines(df, list(type = "index", label = "t"), list(), "Index", "y"))
  tr <- w$x$data
  nm <- vapply(tr, function(z) z$name %||% "", ""); lg <- vapply(tr, function(z) z$legendgroup %||% "", "")
  expect_setequal(unique(nm[nzchar(nm)]), c("ctrl", "case"))
  expect_equal(nm, lg)
  expect_equal(sum(vapply(tr, function(z) isTRUE(z$showlegend), logical(1))), 2)
  expect_equal(w$x$layout$legend$orientation, "v"); expect_gt(w$x$layout$legend$x, 1)
  expect_false(grepl('"family":"sans"', plotly:::to_JSON(w$x)))
  expect_false(any(grepl("est:|slo:|group:", unlist(lapply(tr, `[[`, "text")))))
})

test_that("categories written with < and > stay distinct in the model", {
  expect_equal(e$dance_fmer_safe(c("<50y", ">50y", "<=50y", ">=50y", "20-50k/y")), c("lt_50y", "gt_50y", "le_50y", "ge_50y", "v20_50k_y"))
  expect_equal(e$dance_fmer_level_cols("A", c("a b", "a_b")), c("x_A_a_b", "x_A_a_b_2"))
  d <- sim(n = 30); d$age <- ifelse(d$.id %in% sprintf("P%02d", 1:15), "<50y", ">50y")
  f <- e$dance_fmer_fit(d, e$dance_fmer_spec(n_sim = 200), list(list(name = "age", type = "categorical", ref = "<50y")))
  expect_true(f$ok); expect_true("x_age_gt_50y" %in% f$code$terms$col)
  b1 <- e$dance_fmer_trajectory(f, list(age = "<50y")); b2 <- e$dance_fmer_trajectory(f, list(age = ">50y"))
  expect_false(isTRUE(all.equal(b1$est, b2$est)))
})
