# ==============================================================================
# server/08q_helpers_effectsize.R -- effect sizes, and what their size means
#
# Every number here comes from the effectsize package (Ben-Shachar, Lüdecke &
# Makowski, 2020, JOSS 5:2815); nothing is computed in-house. The rule, applied
# throughout the app:
#
#   * a test of a factor (an F, or a t on one degree of freedom) gets PARTIAL
#     ETA-SQUARED, the share of variance it explains, from its statistic and
#     degrees of freedom (effectsize::F_to_eta2 / t_to_eta2: eta2_p =
#     F df1 / (F df1 + df2)). With one factor it is eta-squared itself;
#   * a difference between two groups or two conditions measured on raw values
#     ALSO gets COHEN'S d (effectsize::cohens_d: the pooled SD, Cohen's classic d,
#     which his benchmarks were defined for, whatever the test;
#     d_z for a paired one), the usual standardised difference;
#   * a rank test gets the rank epsilon-squared (effectsize::rank_epsilon_squared);
#   * a contingency test gets Cramér's V (effectsize::chisq_to_cramers_v,
#     bias-adjusted).
#
# Confidence intervals are two-sided 95%, as every other interval in the app.
#
# SIZE WORDS are effectsize's own interpretation rules, named wherever they are
# shown:
#   eta-squared, epsilon-squared   Field (2013), after Cohen (1988):
#                                  < .01 very small, < .06 small, < .14 medium,
#                                  otherwise large
#   Cohen's d                      Cohen (1988): |d| < .2 very small, < .5 small,
#                                  < .8 medium, otherwise large
#   Cramér's V                     Funder & Ozer (2019): < .05 tiny, < .10 very
#                                  small, < .20 small, < .30 medium, < .40 large,
#                                  otherwise very large
#   R-squared                      Cohen (1988): < .02 very weak, < .13 weak,
#                                  < .26 moderate, otherwise substantial
# They are conventions for when nothing better is known about the field, not
# properties of the data (Cohen himself said so); the report says the same.
#
# CAVEATS stated with the numbers: an F from a mixed model (Kenward-Roger or
# Satterthwaite denominator df) or from Welch's ANOVA gives an APPROXIMATE
# partial eta-squared; an F from a multivariate test (Wilks, Hotelling) gives
# the multivariate eta-squared. Circular tests (Watson-Williams, Rayleigh) get
# no eta-squared: the analogue is not established; the difference in hours and
# the mean resultant length are their effect sizes.
#
# If effectsize is not installed, every effect size is NA and says why.
# ==============================================================================

DANCE_ES_RULES <- c(
  eta2 = "field2013", epsilon2 = "field2013", d = "cohen1988", V = "funder2019", r2 = "cohen1988")

DANCE_ES_RULES_TEXT <- c(
  eta2 = "eta-squared: < .01 very small, < .06 small, < .14 medium, otherwise large (Field, 2013, after Cohen, 1988)",
  epsilon2 = "epsilon-squared: as eta-squared (Field, 2013)",
  d = "|d|: < .2 very small, < .5 small, < .8 medium, otherwise large (Cohen, 1988)",
  V = "Cramér's V: < .05 tiny, < .10 very small, < .20 small, < .30 medium, < .40 large, otherwise very large (Funder & Ozer, 2019)",
  r2 = "R-squared: < .02 very weak, < .13 weak, < .26 moderate, otherwise substantial (Cohen, 1988)")

dance_es_available <- function() requireNamespace("effectsize", quietly = TRUE)

# The size word for each value, by the rules of its kind.
dance_es_label <- function(es, kind = c("eta2", "epsilon2", "d", "V", "r2")) {
  kind <- match.arg(kind)
  out <- rep(NA_character_, length(es))
  ok <- is.finite(es)
  if (!any(ok) || !dance_es_available()) return(out)
  v <- es[ok]
  lab <- switch(kind,
    eta2 = effectsize::interpret_eta_squared(v, rules = DANCE_ES_RULES[["eta2"]]),
    epsilon2 = effectsize::interpret_epsilon_squared(v, rules = DANCE_ES_RULES[["epsilon2"]]),
    d = effectsize::interpret_cohens_d(abs(v), rules = DANCE_ES_RULES[["d"]]),
    V = effectsize::interpret_cramers_v(v, rules = DANCE_ES_RULES[["V"]]),
    r2 = effectsize::interpret_r2(v, rules = DANCE_ES_RULES[["r2"]]))
  out[ok] <- as.character(lab)
  out
}

# Partial eta-squared from test statistics, vectorised. `kind` is "F" or "t"
# per row; anything else (a chi-square, a z, a permutation statistic) gets NA.
# Returns es, es_lo, es_hi, es_type, es_size.
dance_es_from_stat <- function(kind, statistic, df1 = NA, df2 = NA, ci = 0.95) {
  n <- length(statistic)
  kind <- rep_len(as.character(kind), n); df1 <- rep_len(as.numeric(df1), n); df2 <- rep_len(as.numeric(df2), n)
  out <- data.frame(es = rep(NA_real_, n), es_lo = rep(NA_real_, n), es_hi = rep(NA_real_, n),
                    es_type = rep(NA_character_, n), es_size = rep(NA_character_, n), stringsAsFactors = FALSE)
  if (!n || !dance_es_available()) return(out)
  for (i in seq_len(n)) {
    s <- as.numeric(statistic[i])
    r <- tryCatch(
      if (identical(kind[i], "F") && is.finite(s) && is.finite(df1[i]) && is.finite(df2[i]) && df2[i] > 0)
        effectsize::F_to_eta2(s, df1[i], df2[i], ci = ci, alternative = "two.sided")
      else if (identical(kind[i], "t") && is.finite(s) && is.finite(df1[i]) && df1[i] > 0)
        effectsize::t_to_eta2(s, df1[i], ci = ci, alternative = "two.sided")
      else NULL, error = function(e) NULL)
    if (is.null(r)) next
    out$es[i] <- r$Eta2_partial; out$es_lo[i] <- r$CI_low; out$es_hi[i] <- r$CI_high
    out$es_type[i] <- "partial eta-squared"
  }
  out$es_size <- dance_es_label(out$es, "eta2")
  out
}

# Cohen's d from raw values: two independent groups (pooled SD, Cohen's classic d,
# whatever the test) or paired values (d_z), y - x order as the app's differences ("b - a").
dance_es_d <- function(x, y, paired = FALSE, ci = 0.95) {
  none <- list(es = NA_real_, es_lo = NA_real_, es_hi = NA_real_, es_type = NA_character_, es_size = NA_character_)
  if (!dance_es_available()) return(none)
  x <- as.numeric(x); y <- as.numeric(y)
  r <- tryCatch(
    if (paired) {
      ok <- is.finite(x) & is.finite(y)
      if (sum(ok) < 2) NULL else suppressMessages(effectsize::cohens_d(y[ok], x[ok], paired = TRUE, ci = ci))
    } else {
      x <- x[is.finite(x)]; y <- y[is.finite(y)]
      if (length(x) < 2 || length(y) < 2) NULL else effectsize::cohens_d(y, x, pooled_sd = TRUE, ci = ci)
    }, error = function(e) NULL)
  if (is.null(r)) return(none)
  list(es = r$Cohens_d, es_lo = r$CI_low, es_hi = r$CI_high,
       es_type = if (paired) "Cohen's d_z" else "Cohen's d", es_size = dance_es_label(r$Cohens_d, "d"))
}

# Cramér's V for a contingency table (bias-adjusted).
dance_es_cramers_v <- function(chisq, n, nrow, ncol, ci = 0.95) {
  none <- list(es = NA_real_, es_lo = NA_real_, es_hi = NA_real_, es_type = NA_character_, es_size = NA_character_)
  if (!dance_es_available() || !is.finite(chisq)) return(none)
  r <- tryCatch(effectsize::chisq_to_cramers_v(chisq, n, nrow, ncol, ci = ci, alternative = "two.sided"),
                error = function(e) NULL)
  if (is.null(r)) return(none)
  list(es = r$Cramers_v_adjusted, es_lo = r$CI_low, es_hi = r$CI_high,
       es_type = "Cramér's V", es_size = dance_es_label(r$Cramers_v_adjusted, "V"))
}

# The rank epsilon-squared of a Kruskal-Wallis comparison.
dance_es_rank_epsilon <- function(x, g, ci = 0.95) {
  none <- list(es = NA_real_, es_lo = NA_real_, es_hi = NA_real_, es_type = NA_character_, es_size = NA_character_)
  if (!dance_es_available()) return(none)
  ok <- is.finite(as.numeric(x)) & !is.na(g)
  r <- tryCatch(effectsize::rank_epsilon_squared(as.numeric(x)[ok], factor(g[ok]), ci = ci,
                                                 alternative = "two.sided"), error = function(e) NULL)
  if (is.null(r)) return(none)
  list(es = r$rank_epsilon_squared, es_lo = r$CI_low, es_hi = r$CI_high,
       es_type = "rank epsilon-squared", es_size = dance_es_label(r$rank_epsilon_squared, "epsilon2"))
}

# "partial eta-squared = .12 [.01, .27], medium" -- one value, for text.
dance_es_text <- function(es, lo = NA, hi = NA, type = "partial eta-squared", size = NA, digits = 2) {
  if (!is.finite(es)) return("")
  f <- function(v) { s <- formatC(v, format = "f", digits = digits); if (type %in% c("Cohen's d", "Cohen's d_z")) s else sub("^(-?)0\\.", "\\1.", s) }
  paste0(type, " = ", f(es), if (is.finite(lo) && is.finite(hi)) sprintf(" [%s, %s]", f(lo), f(hi)) else "",
         if (!is.na(size)) paste0(", ", size) else "")
}

# Where the size words come from, for a note under a table.
dance_es_rules_note <- function(kinds = c("eta2", "d")) {
  if (!dance_es_available())
    return("Effect sizes need the effectsize package, which is not installed: install.packages(\"effectsize\").")
  paste0("Effect sizes by the effectsize package, 95% CIs; size words: ",
         paste(DANCE_ES_RULES_TEXT[kinds], collapse = "; "), ". Conventions, not properties of the data.")
}

# A short table cell: ".12 medium" (eta-squared) or "0.70 medium" (d). Display only.
dance_es_cell <- function(es, size = NA, d = FALSE) {
  if (length(es) != 1 || !is.finite(es)) return("")
  v <- formatC(es, format = "f", digits = 2)
  if (!d) v <- sub("^(-?)0\\.", "\\1.", v)
  paste0(v, if (!is.na(size)) paste0(" ", size) else "")
}

# Cluster x group association: Pearson's chi-square test of independence
# (stats::chisq.test with its defaults: Yates' correction on a 2 x 2 table) and
# its effect size, the bias-adjusted Cramér's V from the UNcorrected chi-square
# (as Cramér defined it). Empty clusters or groups are dropped first (they
# would make the test undefined). Used by the clustering tab and written into
# the script.
dance_cluster_association <- function(clusters, groups) {
  tab <- table(Cluster = clusters, Group = groups)
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  if (nrow(tab) < 2L || ncol(tab) < 2L)
    return(list(ok = FALSE, message = "Fewer than two clusters or two groups.", table = tab))
  ct <- tryCatch(suppressWarnings(stats::chisq.test(tab)), error = function(e) NULL)
  if (is.null(ct)) return(list(ok = FALSE, message = "The chi-square test could not be computed.", table = tab))
  x2 <- unname(suppressWarnings(stats::chisq.test(tab, correct = FALSE))$statistic)
  v <- dance_es_cramers_v(x2, sum(tab), nrow(tab), ncol(tab))
  list(ok = TRUE, table = tab, chisq = unname(ct$statistic), df = unname(ct$parameter), p = ct$p.value,
       min_expected = min(ct$expected), V = v$es, V_lo = v$es_lo, V_hi = v$es_hi, V_size = v$es_size)
}
