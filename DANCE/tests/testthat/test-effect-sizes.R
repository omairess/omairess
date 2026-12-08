# ==============================================================================
# tests/testthat/test-effect-sizes.R -- server/08q_helpers_effectsize.R
#
# Every effect size comes from the effectsize package; these pin the app's
# wrappers to it and to the textbook formulas: partial eta-squared
# F df1 / (F df1 + df2) (and t^2 / (t^2 + df)), Cohen's d with the pooled SD
# (d_z for paired values), the bias-adjusted Cramér's V, and the size words of
# the named rules (Field, 2013; Cohen, 1988; Funder & Ozer, 2019).
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
app_dir <- if (dir.exists("server")) "." else if (dir.exists("../../server")) "../.." else "DANCE"
`%||%` <- function(a, b) if (is.null(a)) b else a
e <- new.env()
for (f in c("08_helpers_cosinor", "08q_helpers_effectsize", "08l_helpers_dlmo", "05b_helpers_warpstats",
            "08c_helpers_circstat"))
  sys.source(file.path(app_dir, "server", paste0(f, ".R")), envir = e)
skip_if_not_installed("effectsize")

test_that("partial eta-squared is F df1 / (F df1 + df2), with effectsize's interval", {
  r <- e$dance_es_from_stat(c("F", "t", "none"), c(4.2, -1.8, 3), c(2, 30, 1), c(30, NA, 10))
  expect_equal(r$es[1], 4.2 * 2 / (4.2 * 2 + 30))
  expect_equal(r$es[2], 1.8^2 / (1.8^2 + 30))
  expect_true(is.na(r$es[3]))
  ref <- effectsize::F_to_eta2(4.2, 2, 30, alternative = "two.sided")
  expect_equal(c(r$es_lo[1], r$es_hi[1]), c(ref$CI_low, ref$CI_high))
  expect_identical(r$es_size[1:2], c("large", "medium"))
})

test_that("size words follow the named rules at their cut-offs", {
  expect_identical(e$dance_es_label(c(.005, .03, .10, .20), "eta2"), c("very small", "small", "medium", "large"))
  expect_identical(e$dance_es_label(c(.1, -.3, .6, -1.2), "d"), c("very small", "small", "medium", "large"))
  expect_identical(e$dance_es_label(c(.01, .15, .35), "V"), c("tiny", "small", "large"))
  expect_true(is.na(e$dance_es_label(NA_real_, "eta2")))
})

test_that("Cohen's d uses the pooled SD in the b - a direction; paired gives d_z", {
  set.seed(1); x <- rnorm(20, 0, 1); y <- rnorm(25, 0.8, 1.5)
  sp <- sqrt(((19) * var(x) + 24 * var(y)) / 43)
  d <- e$dance_es_d(x, y)
  expect_equal(d$es, (mean(y) - mean(x)) / sp)
  expect_identical(d$es_type, "Cohen's d")
  z <- y[1:20]
  dz <- e$dance_es_d(x, z, paired = TRUE)
  expect_equal(dz$es, mean(z - x) / sd(z - x))
  expect_identical(dz$es_type, "Cohen's d_z")
})

test_that("Cramér's V and the cluster association agree with chisq.test", {
  cl <- rep(1:3, c(30, 30, 30)); g <- rep(c("a", "b"), 45)
  g[1:20] <- "a"
  a <- e$dance_cluster_association(cl, g)
  ct <- chisq.test(table(cl, g))
  expect_equal(a$chisq, unname(ct$statistic)); expect_equal(a$p, ct$p.value)
  ref <- effectsize::chisq_to_cramers_v(unname(chisq.test(table(cl, g), correct = FALSE)$statistic), 90, 3, 2,
                                        alternative = "two.sided")
  expect_equal(a$V, ref$Cramers_v_adjusted)
})

test_that("DLMO comparisons carry eta-squared and d with the right direction", {
  set.seed(2)
  d <- data.frame(id = 1:24, group = rep(c("A", "B"), each = 12), night = "1",
                  status = "determined", dlmo_h = c(rnorm(12, 21), rnorm(12, 22)))
  r <- e$dance_dlmo_compare(d, between = TRUE)
  tt <- r$tests
  expect_equal(tt$eta2_partial, tt$statistic^2 / (tt$statistic^2 + tt$df1))
  expect_equal(tt$d, e$dance_es_d(d$dlmo_h[1:12], d$dlmo_h[13:24])$es)
  expect_equal(sign(tt$d), sign(tt$estimate))
  expect_match(e$dance_dlmo_es_text(tt[1, ]), "partial eta-squared = .*approximate: Welch.*Cohen's d")
})

test_that("the warp group test gives eta-squared for Welch and epsilon-squared for Kruskal-Wallis", {
  set.seed(3); est <- c(rnorm(15), rnorm(15, 1)); g <- rep(c("a", "b"), each = 15)
  r <- e$dance_warp_group_test(est, g)
  w <- oneway.test(est ~ g)
  expect_equal(r$tests$es[1], unname(w$statistic * w$parameter[1] / (w$statistic * w$parameter[1] + w$parameter[2])))
  expect_equal(r$tests$es[2], effectsize::rank_epsilon_squared(est, factor(g))$rank_epsilon_squared)
})
