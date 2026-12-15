# ==============================================================================
# server/08r_helpers_fmer_data.R -- FUNCTIONAL MIXED-EFFECTS REGRESSION (FMER):
# the data, the functional index, the predictors and what the design allows
#
# Pure helpers (no reactives): the FoSR tab's FMER and hybrid modes call them,
# and the exported script calls the same functions (emit_kernel).
#
# THE LONG FRAME. Every FMER model is fitted to one row per OBSERVATION, at the
# time it was actually measured:
#   .id     participant (or the highest sampling unit below a cluster)
#   .curve  one functional observation (a participant's profile on one day /
#           in one scenario); equal to .id when each participant has one curve
#   .tr     the time as recorded (clock hours unwrapped across midnight, a
#           numeric index, ...)
#   .t      the functional index the model uses (a transformation of .tr)
#   .y      the outcome
# plus the predictors under their own names. Unequal spacing is kept: nothing
# is resampled onto a grid, nothing is smoothed first.
# ==============================================================================

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

DANCE_FMER_TIME_TYPES <- c(
  elapsed     = "Elapsed time (hours since the first observation)",
  clock       = "Clock time (continuous across midnight)",
  since_event = "Hours since an event (e.g. awakening)",
  phase       = "Phase within a period (cyclic)",
  normalized  = "Normalized domain (0 to 1)",
  index       = "The index as recorded")

# A wide matrix of curves (rows) x sampling times (columns) to the long frame.
#   Y          curves x times, the RAW values (NA = not observed)
#   times      the recorded time of each column (e.g. unwrapped clock hours)
#   id         participant of each row; curve: the curve label of each row
#              (default: each row is its own curve)
#   covariates data frame, one row per curve row of Y
dance_fmer_long_wide <- function(Y, times, id, covariates = NULL, curve = NULL) {
  Y <- as.matrix(Y); storage.mode(Y) <- "double"
  n <- nrow(Y); p <- ncol(Y)
  if (length(times) != p) stop("dance_fmer_long_wide(): one time per column is needed.")
  if (length(id) != n) stop("dance_fmer_long_wide(): one participant per row is needed.")
  if (is.null(curve)) curve <- seq_len(n)
  d <- data.frame(.row = rep(seq_len(n), each = p),
                  .id = rep(as.character(id), each = p),
                  .curve = rep(paste(as.character(id), as.character(curve), sep = "|"), each = p),
                  .tr = rep(as.numeric(times), times = n),
                  .y = as.vector(t(Y)), stringsAsFactors = FALSE)
  if (!is.null(covariates)) {
    cv <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(cv) != n) stop("dance_fmer_long_wide(): one covariate row per curve is needed.")
    for (nm in names(cv)) d[[nm]] <- cv[[nm]][d$.row]
  }
  d <- d[is.finite(d$.y) & is.finite(d$.tr), , drop = FALSE]
  d$.id <- factor(d$.id); d$.curve <- factor(d$.curve)
  rownames(d) <- NULL
  d
}

# Clock text ("08:30") to hours; numbers pass through.
dance_fmer_parse_time <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  x <- trimws(as.character(x))
  m <- regmatches(x, regexec("^(\\d{1,2})[:h](\\d{2})", x))
  out <- suppressWarnings(as.numeric(x))
  hm <- vapply(m, function(z) if (length(z) == 3) as.numeric(z[2]) + as.numeric(z[3]) / 60 else NA_real_, 0)
  out[is.na(out)] <- hm[is.na(out)]
  out
}

# A long table (one row per observation) to the long frame. Clock text in the
# time column is read as hours and, within each curve in the row order of the
# file, a time earlier than the one before it is taken to be the next day.
dance_fmer_long_table <- function(df, outcome, time, id, curve = NULL, cluster = NULL,
                                  predictors = character(0), unwrap_clock = TRUE) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (v in c(outcome, time, id, curve, cluster, predictors))
    if (!is.null(v) && nzchar(v) && !v %in% names(df)) stop(sprintf("Column '%s' is not in the data.", v))
  tr <- dance_fmer_parse_time(df[[time]])
  curve_key <- if (!is.null(curve) && nzchar(curve)) paste(df[[id]], df[[curve]], sep = "|") else as.character(df[[id]])
  clock_text <- !is.numeric(df[[time]])
  if (clock_text && unwrap_clock) {
    for (k in unique(curve_key)) {
      ii <- which(curve_key == k)
      if (length(ii) > 1) tr[ii] <- dance_unwrap_clock(tr[ii])$times
    }
  }
  d <- data.frame(.id = as.character(df[[id]]), .curve = curve_key, .tr = tr,
                  .y = suppressWarnings(as.numeric(df[[outcome]])), stringsAsFactors = FALSE)
  if (!is.null(cluster) && nzchar(cluster)) d$.cluster <- factor(df[[cluster]])
  if (!is.null(curve) && nzchar(curve)) d$.scenario <- factor(df[[curve]])
  for (p in predictors) d[[p]] <- df[[p]]
  d <- d[is.finite(d$.y) & is.finite(d$.tr) & !is.na(d$.id) & nzchar(d$.id), , drop = FALSE]
  d$.id <- factor(d$.id); d$.curve <- factor(d$.curve)
  rownames(d) <- NULL
  attr(d, "clock_text") <- clock_text
  d
}

# The functional index the model uses, from the recorded time. The recorded
# time is kept (.tr); only .t changes, so a different index never alters the
# data. `clock` says whether .tr is in clock hours (unwrapped), which is what
# lets the axis be labelled in clock time.
dance_fmer_time <- function(d, type = "elapsed", origin = NULL, period = 24, clock = FALSE) {
  type <- match.arg(type, names(DANCE_FMER_TIME_TYPES))
  tr <- d$.tr; t_first <- min(tr)
  info <- list(type = type, label = DANCE_FMER_TIME_TYPES[[type]], units = "h", clock = clock,
               clock_origin = NA_real_, period = period, cyclic_natural = FALSE, origin = origin)
  if (type == "elapsed") {
    d$.t <- tr - t_first; info$clock_origin <- if (clock) t_first else NA_real_
  } else if (type == "clock") {
    if (!clock) stop("The recorded times are not clock times; choose another functional index.")
    d$.t <- tr; info$clock_origin <- 0
  } else if (type == "since_event") {
    if (is.null(origin) || !is.finite(origin)) stop("Hours since an event need the event's time.")
    d$.t <- tr - origin; info$clock_origin <- if (clock) origin else NA_real_
  } else if (type == "phase") {
    o <- if (is.null(origin) || !is.finite(origin)) 0 else origin
    d$.t <- (tr - o) %% period; info$cyclic_natural <- TRUE
    info$clock_origin <- if (clock) o else NA_real_
    info$cycles <- (max(tr) - min(tr)) / period
  } else if (type == "normalized") {
    rg <- range(tr); d$.t <- (tr - rg[1]) / diff(rg); info$units <- "proportion of the domain"
    info$scale <- diff(rg); info$shift <- rg[1]
  } else {
    d$.t <- tr; info$units <- "index units"; info$clock_origin <- if (clock) 0 else NA_real_
  }
  info$domain <- range(d$.t)
  attr(d, "fmer_time") <- info
  d
}

# Labels for a functional-index value: clock time where the index is one,
# otherwise the number with its units.
# The day is counted from the start of the domain, so a single value at the
# end of a 31-hour recording still reads "07:00 (+1d)".
dance_fmer_time_label <- function(t, info) {
  if (!is.null(info) && isTRUE(info$clock) && is.finite(info$clock_origin %||% NA)) {
    c0 <- info$clock_origin + (info$domain[1] %||% 0)
    ct <- t + info$clock_origin
    mins <- round(ct * 60); day <- floor(mins / 1440) - floor(round(c0 * 60) / 1440); mm <- mins %% 1440
    lab <- sprintf("%02d:%02d", mm %/% 60, mm %% 60)
    return(ifelse(!is.finite(t), NA_character_, ifelse(day > 0, paste0(lab, " (+", day, "d)"), ifelse(day < 0, paste0(lab, " (", day, "d)"), lab))))
  }
  formatC(t, format = "fg", digits = 4)
}

# A grouping factor in words.
dance_fmer_factor_label <- function(f, spec = NULL) {
  for (r in spec$random %||% list()) if (identical(r$factor, f) && !is.null(r$label)) return(r$label)
  c(.id = "participant", .curve = "curve", .cluster = "cluster", .scenario = "scenario")[f] %||% f
}

# ---- the data, described ------------------------------------------------------
dance_fmer_data_summary <- function(d) {
  per_id <- tapply(d$.y, d$.id, length); per_curve <- tapply(d$.y, d$.curve, length)
  curves_per_id <- tapply(as.character(d$.curve), d$.id, function(x) length(unique(x)))
  ut <- sort(unique(d$.t))
  # coverage of the domain: how many curves have an observation at each
  # recorded index value (relative to all curves)
  cov_t <- tapply(as.character(d$.curve), d$.t, function(x) length(unique(x)))
  n_curves <- nlevels(droplevels(d$.curve))
  list(n_participants = nlevels(droplevels(d$.id)), n_curves = n_curves, n_obs = nrow(d),
       n_unique_t = length(ut), domain = range(d$.t),
       obs_per_participant = stats::quantile(per_id, c(0, .5, 1), names = FALSE),
       obs_per_curve = stats::quantile(per_curve, c(0, .5, 1), names = FALSE),
       curves_per_participant = stats::quantile(curves_per_id, c(0, .5, 1), names = FALSE),
       coverage = data.frame(t = as.numeric(names(cov_t)), n_curves = as.integer(cov_t),
                             share = as.integer(cov_t) / n_curves),
       missing_per_curve = if (length(ut) <= 500) length(ut) - per_curve else NULL,
       common_grid = length(ut) <= 500 && all(per_curve == length(ut)),
       equally_spaced = length(ut) > 2 && isTRUE(all(abs(diff(diff(ut))) < 1e-8 * max(1, diff(range(ut))))))
}

# Distribution of each predictor at the level where it varies.
dance_fmer_predictor_summary <- function(d, predictors) {
  do.call(rbind, lapply(predictors, function(p) {
    x <- d[[p]]; lev <- dance_fmer_predictor_level(d, p)
    first <- !duplicated(if (lev == "participant") d$.id else if (lev == "curve") d$.curve else seq_len(nrow(d)))
    v <- x[first]
    if (is.numeric(v) && length(unique(stats::na.omit(v))) > 7) {
      data.frame(predictor = p, level = lev, kind = "continuous", n = sum(!is.na(v)),
                 summary = sprintf("mean %.3g, SD %.3g, range %.3g to %.3g", mean(v, na.rm = TRUE),
                                   stats::sd(v, na.rm = TRUE), min(v, na.rm = TRUE), max(v, na.rm = TRUE)),
                 smallest_category = NA_integer_, stringsAsFactors = FALSE)
    } else {
      tb <- table(v, useNA = "no")
      data.frame(predictor = p, level = lev, kind = "categorical / ordinal", n = sum(tb),
                 summary = paste(sprintf("%s: %d", names(tb), as.integer(tb)), collapse = "; "),
                 smallest_category = if (length(tb)) min(tb) else NA_integer_, stringsAsFactors = FALSE)
    }
  }))
}

# Where a predictor varies: participant (constant within participant), curve
# (constant within curve) or observation (changes within a curve).
dance_fmer_predictor_level <- function(d, p) {
  x <- as.character(d[[p]])
  same <- function(g) all(tapply(x, droplevels(factor(g)), function(v) length(unique(v[!is.na(v)])) <= 1), na.rm = TRUE)
  if (same(d$.id)) "participant" else if (same(d$.curve)) "curve" else "observation"
}

# ---- predictor coding -------------------------------------------------------------
# Each predictor is a list:
#   name     column of d
#   type     "continuous" | "categorical" | "ordinal_numeric" | "ordinal_categorical"
#   effect   continuous / ordinal_numeric: "tv_linear" (beta(t) x, the default),
#            "const_linear" (beta x), "nonlin_const" (f(x)), "nonlin_tv" (f(t, x))
#            categorical: always time-varying differences (one beta_l(t) per
#            non-reference level, constant part included)
#   scaling  "none" | "center" | "z" | "custom"   (continuous only)
#   center, scale  for "custom"
#   contrast "treatment" | "sum"                  (categorical only)
#   ref      the reference level (treatment coding)
#   levels   the level order (optional)
#   reverse  for an item: c(min, max) to reverse-code (x -> min + max - x)
# Participant-level predictors are centred and scaled over PARTICIPANTS (one
# value each), not over observations, so a participant with more observations
# does not weigh more. The values used are recorded and re-applied to any new
# data (prediction, cross-validation folds use their own training values).
dance_fmer_code <- function(d, predictors, interactions = list(), coding = NULL) {
  terms <- list(); cod <- coding %||% list()
  for (pr in predictors) {
    nm <- pr$name; x <- d[[nm]]
    if (!is.null(pr$reverse) && length(pr$reverse) == 2 && is.numeric(x))
      x <- pr$reverse[1] + pr$reverse[2] - x
    type <- pr$type %||% (if (is.numeric(x)) "continuous" else "categorical")
    safe <- dance_fmer_safe(nm)
    if (type %in% c("continuous", "ordinal_numeric")) {
      x <- suppressWarnings(as.numeric(x))
      if (is.null(coding)) {
        lev <- dance_fmer_predictor_level(d, nm)
        unit <- if (lev == "participant") !duplicated(d$.id) else if (lev == "curve") !duplicated(d$.curve) else rep(TRUE, length(x))
        v <- x[unit]
        sc <- pr$scaling %||% "none"
        center <- switch(sc, none = 0, center = mean(v, na.rm = TRUE), z = mean(v, na.rm = TRUE),
                         custom = pr$center %||% 0)
        scale <- switch(sc, none = 1, center = 1, z = stats::sd(v, na.rm = TRUE), custom = pr$scale %||% 1)
        if (!is.finite(scale) || scale <= 0) scale <- 1
        cod[[nm]] <- list(type = type, center = center, scale = scale, scaling = sc, level = lev,
                          reverse = pr$reverse, effect = pr$effect %||% "tv_linear",
                          raw_mean = mean(v, na.rm = TRUE), raw_sd = stats::sd(v, na.rm = TRUE),
                          raw_range = range(v, na.rm = TRUE),
                          raw_q = stats::quantile(v, c(.1, .25, .5, .75, .9), na.rm = TRUE, names = FALSE))
      }
      cc <- cod[[nm]]
      col <- paste0("x_", safe)
      d[[col]] <- (x - cc$center) / cc$scale
      terms[[length(terms) + 1]] <- data.frame(col = col, predictor = nm, label = nm, kind = "continuous",
                                               level = NA_character_, effect = cc$effect, stringsAsFactors = FALSE)
    } else {
      x <- factor(as.character(x))
      if (is.null(coding)) {
        lv <- pr$levels %||% levels(x)
        lv <- lv[lv %in% levels(x)]
        ref <- pr$ref %||% lv[1]; if (!ref %in% lv) ref <- lv[1]
        lv <- c(ref, setdiff(lv, ref))
        con <- pr$contrast %||% "treatment"
        cm <- if (con == "sum") stats::contr.sum(length(lv)) else stats::contr.treatment(length(lv))
        rownames(cm) <- lv
        colnames(cm) <- if (con == "sum") lv[-length(lv)] else lv[-1]
        cod[[nm]] <- list(type = type, levels = lv, ref = ref, contrast = con, matrix = cm,
                          level = dance_fmer_predictor_level(d, nm), effect = "tv_linear",
                          counts = table(factor(as.character(x), levels = lv)))
      }
      cc <- cod[[nm]]
      xf <- factor(as.character(x), levels = cc$levels)
      M <- cc$matrix[as.integer(xf), , drop = FALSE]
      lcols <- dance_fmer_level_cols(nm, colnames(M))
      for (j in seq_len(ncol(M))) {
        col <- lcols[j]
        d[[col]] <- unname(M[, j])
        terms[[length(terms) + 1]] <- data.frame(
          col = col, predictor = nm,
          label = if (cc$contrast == "sum") sprintf("%s: %s vs grand mean", nm, colnames(M)[j])
                  else sprintf("%s: %s vs %s", nm, colnames(M)[j], cc$ref),
          kind = "categorical", level = colnames(M)[j], effect = "tv_linear", stringsAsFactors = FALSE)
      }
    }
  }
  tt <- if (length(terms)) do.call(rbind, terms) else
    data.frame(col = character(0), predictor = character(0), label = character(0), kind = character(0),
               level = character(0), effect = character(0), stringsAsFactors = FALSE)
  # interactions: products of the coded columns (both main effects must be in
  # the model -- checked by dance_fmer_check)
  for (ia in interactions) {
    a <- tt[tt$predictor == ia[1], , drop = FALSE]; b <- tt[tt$predictor == ia[2], , drop = FALSE]
    for (i in seq_len(nrow(a))) for (j in seq_len(nrow(b))) {
      col <- paste0(a$col[i], "_X_", sub("^x_", "", b$col[j]))
      d[[col]] <- d[[a$col[i]]] * d[[b$col[j]]]
      tt <- rbind(tt, data.frame(col = col, predictor = paste(ia, collapse = " x "),
                                 label = sprintf("%s x %s", a$label[i], b$label[j]), kind = "interaction",
                                 level = NA_character_, effect = "tv_linear", stringsAsFactors = FALSE))
    }
  }
  list(data = d, terms = tt, coding = cod, interactions = interactions)
}

# A name usable in a model formula. Comparison and other symbols become words
# first, so that categories such as "<50y" and ">50y" stay distinct ("lt_50y",
# "gt_50y") instead of both becoming "50y".
dance_fmer_safe <- function(x) {
  s <- enc2utf8(as.character(x))
  bad <- !is.na(s) & !validUTF8(s)
  if (any(bad)) s[bad] <- iconv(s[bad], "latin1", "UTF-8")
  for (r in list(c("<=", "_le_"), c("\u2264", "_le_"), c(">=", "_ge_"), c("\u2265", "_ge_"), c("<", "_lt_"), c(">", "_gt_"),
                 c("+", "_plus_"), c("%", "_pct_"), c("=", "_eq_")))
    s <- gsub(r[1], r[2], s, fixed = TRUE)
  s <- gsub("(^|[^A-Za-z0-9])-(?=[0-9])", "\\1_minus_", s, perl = TRUE)
  s <- gsub("[^A-Za-z0-9]+", "_", s)
  s <- gsub("^_+|_+$", "", s)
  ifelse(grepl("^[0-9]", s) | !nzchar(s), paste0("v", s), s)
}

# The model columns of a categorical predictor's coded levels: x_<predictor>_<level>,
# numbered apart if two level names still give the same formula name (e.g. "a b"
# and "a_b"). Used by the coding and by every prediction, so both agree.
dance_fmer_level_cols <- function(nm, levels) {
  col <- paste0("x_", dance_fmer_safe(nm), "_", dance_fmer_safe(levels))
  for (k in which(duplicated(col))) {
    i <- 2L; while (paste0(col[k], "_", i) %in% col) i <- i + 1L
    col[k] <- paste0(col[k], "_", i)
  }
  col
}

# Predictor values for prediction, coded exactly as the fit's data were.
#   values  named list: predictor -> raw value (number, or level)
#   others  how predictors not named are set: "reference" (0 after coding for
#           continuous; reference level), "mean" (participant mean; reference level)
dance_fmer_scenario <- function(code, values = list(), others = "mean") {
  out <- list()
  for (nm in names(code$coding)) {
    cc <- code$coding[[nm]]
    v <- values[[nm]]
    if (cc$type %in% c("continuous", "ordinal_numeric")) {
      if (is.null(v)) v <- if (others == "mean") cc$raw_mean else cc$center
      if (!is.null(cc$reverse) && length(cc$reverse) == 2) v <- cc$reverse[1] + cc$reverse[2] - v
      out[[paste0("x_", dance_fmer_safe(nm))]] <- (as.numeric(v) - cc$center) / cc$scale
    } else {
      if (is.null(v)) v <- cc$ref
      bad <- setdiff(as.character(v), cc$levels)
      if (length(bad)) stop(sprintf("'%s' is not a level of %s (levels: %s).", bad[1], nm, paste(cc$levels, collapse = ", ")), call. = FALSE)
      M <- cc$matrix[match(as.character(v), cc$levels), , drop = FALSE]
      lcols <- dance_fmer_level_cols(nm, colnames(M))
      for (j in seq_len(ncol(M))) out[[lcols[j]]] <- unname(M[, j])
    }
  }
  for (ia in code$interactions) {
    a <- code$terms[code$terms$predictor == ia[1], "col"]; b <- code$terms[code$terms$predictor == ia[2], "col"]
    for (ca in a) for (cb in b) out[[paste0(ca, "_X_", sub("^x_", "", cb))]] <- out[[ca]] * out[[cb]]
  }
  out
}

# ---- what the design allows -------------------------------------------------------
# Returns errors (the model is refused, with the reason) and warnings (fitted,
# with the caveat stated). Nothing is dropped or simplified here.
dance_fmer_check <- function(d, spec, code) {
  err <- character(0); wrn <- character(0)
  s <- dance_fmer_data_summary(d)
  if (s$n_participants < 3) err <- c(err, "Fewer than three participants.")
  if (s$n_unique_t < 4) err <- c(err, "Fewer than four distinct functional-index values: no function can be estimated.")
  k_max <- s$n_unique_t - 1
  for (k in c("k_mean", "k_fixed")) if ((spec[[k]] %||% 10) > k_max)
    err <- c(err, sprintf("The basis dimension %s = %d exceeds the number of distinct index values minus one (%d).",
                          k, spec[[k]], k_max))
  # random effects
  re <- spec$random %||% list()
  facs <- vapply(re, function(r) r$factor, "")
  for (r in re) {
    f <- d[[r$factor]]
    if (is.null(f)) { err <- c(err, sprintf("The grouping column '%s' is missing.", r$factor)); next }
    nl <- nlevels(droplevels(factor(f)))
    if (nl < 5) wrn <- c(wrn, sprintf("'%s' has %d levels: its variance is poorly estimated with so few.", r$label %||% r$factor, nl))
    if (r$type == "fs") {
      per <- tapply(d$.t, f, function(x) length(unique(x)))
      if (stats::median(per) < (spec$k_re %||% 5) + 1)
        wrn <- c(wrn, sprintf("The median %s has %g distinct index values for a random function of basis dimension %d: consider a smaller dimension.",
                              r$label %||% r$factor, stats::median(per), spec$k_re %||% 5))
    }
    if (r$type %in% c("re_slope", "fs_slope") && is.null(d[[r$var]]) && !startsWith(r$var, ".h_")) {
      err <- c(err, sprintf(paste("A random slope for %s needs a numeric predictor that is in the model and changes within",
                                  "participants. Remove it from the random slopes."), sub("^x_", "", r$var)))
      next
    }
    if (r$type %in% c("re_slope", "fs_slope") && !is.null(d[[r$var]])) {
      z <- d[[r$var]]
      wv <- tapply(z, d[[r$factor]], function(v) stats::var(v, na.rm = TRUE))
      if (!any(is.finite(wv) & wv > 0))
        err <- c(err, sprintf("'%s' does not vary within %s: a random slope for it cannot be told apart from the random intercept.",
                              r$var, r$label %||% r$factor))
      else if (mean(is.finite(wv) & wv > 0) < 0.5)
        wrn <- c(wrn, sprintf("'%s' varies within fewer than half of the %s levels: its random slope rests on few of them.",
                              r$var, r$label %||% r$factor))
    }
  }
  # a scenario must change within participants; a cluster must group them
  if (any(facs %in% c(".curve", ".scenario")) && ".scenario" %in% names(d)) {
    within <- tapply(as.character(d$.scenario), d$.id, function(v) length(unique(v)))
    if (all(within <= 1, na.rm = TRUE))
      err <- c(err, paste("The scenario variable is the same for all of a participant's data, so it does not identify",
                          "several curves per participant. A participant characteristic belongs among the predictors;",
                          "use the default random effects (one curve per participant)."))
  }
  if (".cluster" %in% facs && ".cluster" %in% names(d)) {
    nested <- tapply(as.character(d$.cluster), d$.id, function(v) length(unique(v)))
    if (any(nested > 1, na.rm = TRUE)) err <- c(err, "Some participants belong to several clusters: participants must be nested in clusters.")
    if (nlevels(droplevels(factor(d$.cluster))) < 5)
      err <- c(err, sprintf(paste("The cluster variable has only %d levels: a variance cannot be estimated from so few.",
                                  "A characteristic with a few categories (such as sex) belongs among the predictors."), nlevels(droplevels(factor(d$.cluster)))))
  }
  if (all(c(".id", ".curve") %in% facs) && s$curves_per_participant[3] <= 1)
    err <- c(err, paste("Each participant contributes one curve, so participant-level and curve-level random",
                        "functions are the same thing and cannot be estimated separately. Keep one of them."))
  if (all(c(".id", ".curve") %in% facs) && s$curves_per_participant[2] <= 1)
    wrn <- c(wrn, "Most participants contribute one curve: the participant / curve split rests on the few with several.")
  # fixed effects
  for (nm in names(code$coding)) {
    cc <- code$coding[[nm]]
    if (cc$type %in% c("continuous", "ordinal_numeric")) {
      if (!is.finite(cc$raw_sd) || cc$raw_sd == 0) err <- c(err, sprintf("'%s' does not vary.", nm))
      if (cc$effect %in% c("nonlin_const", "nonlin_tv") &&
          length(unique(stats::na.omit(d[[nm]]))) < 6)
        err <- c(err, sprintf("'%s' has fewer than six distinct values: a nonlinear effect cannot be estimated.", nm))
      if (identical(cc$type, "ordinal_numeric"))
        wrn <- c(wrn, sprintf("'%s' is used as a number: equal spacing of its response categories is ASSUMED.", nm))
    } else {
      cn <- cc$counts
      unit_n <- tapply(as.character(d[[nm]]), d$.id, function(v) v[1])
      per_level <- table(factor(unit_n, levels = cc$levels))
      if (any(cn == 0)) err <- c(err, sprintf("'%s' has an empty level.", nm))
      if (cc$level == "participant" && any(per_level < 2))
        err <- c(err, sprintf("A level of '%s' has fewer than two participants.", nm))
      else if (cc$level == "participant" && any(per_level < 5))
        wrn <- c(wrn, sprintf("A level of '%s' has fewer than five participants (%s): its curve is weakly determined.",
                              nm, paste(sprintf("%s %d", names(per_level), as.integer(per_level)), collapse = ", ")))
    }
    if (!is.null(spec$random) && cc$level == "participant" &&
        any(vapply(re, function(r) r$type %in% c("re_slope", "fs_slope") && identical(r$var, paste0("x_", dance_fmer_safe(nm))), logical(1))))
      err <- c(err, sprintf("'%s' is constant within participants: a participant-specific slope for it is not identifiable.", nm))
  }
  # interactions: hierarchy and sparse cells
  for (ia in code$interactions) {
    if (!all(ia %in% names(code$coding))) err <- c(err, sprintf("The interaction %s needs both main effects in the model.", paste(ia, collapse = " x ")))
    cat_ia <- ia[vapply(ia, function(v) !code$coding[[v]]$type %in% c("continuous", "ordinal_numeric"), logical(1))]
    if (length(cat_ia) == 2) {
      tb <- table(d[[cat_ia[1]]][!duplicated(d$.id)], d[[cat_ia[2]]][!duplicated(d$.id)])
      if (any(tb < 3)) wrn <- c(wrn, sprintf("The %s x %s design has cells with fewer than three participants: the interaction is weakly determined there.", cat_ia[1], cat_ia[2]))
    }
  }
  # two predictors whose names give the same formula name (e.g. "AGE (y)" and
  # "AGE_y"): refused with both names, never one silently replacing the other
  dup <- unique(code$terms$col[duplicated(code$terms$col)])
  if (length(dup)) err <- c(err, sprintf("Predictors %s give the same name in the model formula (%s). Rename one of them in the data.",
                                         paste(unique(code$terms$predictor[code$terms$col %in% dup]), collapse = " and "), paste(dup, collapse = ", ")))
  # collinearity among participant-level coded columns
  cols <- code$terms$col[code$terms$kind != "interaction"]
  labs <- stats::setNames(code$terms$label, code$terms$col)
  if (length(cols) > 1 && !length(dup)) {
    X <- as.matrix(d[!duplicated(d$.id), cols, drop = FALSE])
    if (all(apply(X, 2, stats::sd) > 0)) {
      R <- suppressWarnings(stats::cor(X, use = "pairwise.complete.obs"))
      same <- which(abs(R) > 0.9999 & upper.tri(R), arr.ind = TRUE)
      if (nrow(same)) err <- c(err, sprintf(paste("These predictor columns carry the same information, so their effects cannot be told apart: %s.",
                                                  "Keep one of them."), paste(sprintf("'%s' and '%s'", labs[cols[same[, 1]]], labs[cols[same[, 2]]]), collapse = "; ")))
      hi <- which(abs(R) > 0.8 & abs(R) <= 0.9999 & upper.tri(R), arr.ind = TRUE)
      if (nrow(hi)) wrn <- c(wrn, sprintf("Strongly correlated predictors (|r| > .8): %s. Their coefficient functions are each adjusted for the other and are unstable.",
                                          paste(sprintf("'%s' / '%s' (%.2f)", labs[cols[hi[, 1]]], labs[cols[hi[, 2]]], R[hi]), collapse = "; ")))
    }
  }
  # the outcome and its family
  fam <- spec$family %||% "gaussian"; y <- d$.y
  if (fam == "binomial" && !all(y %in% c(0, 1)))
    err <- c(err, "The binomial family needs a 0/1 outcome. A rating on a probability scale is not a count of successes; use the Gaussian or beta family.")
  if (fam %in% c("poisson", "nb") && (any(y < 0) || any(abs(y - round(y)) > 1e-8)))
    err <- c(err, "Count families need non-negative whole numbers.")
  if (fam == "Gamma" && any(y <= 0)) err <- c(err, "The Gamma family needs a strictly positive outcome.")
  if (fam == "betar") {
    nb <- sum(y <= 0 | y >= 1)
    if (any(y < 0 | y > 1)) err <- c(err, "The beta family needs an outcome between 0 and 1 (rescale first).")
    else if (nb > 0 && !identical(spec$boundary, "squeeze"))
      err <- c(err, sprintf(paste("%d observation(s) are exactly 0 or 1, which the beta family cannot take. Nothing is",
                                  "removed or clipped silently: choose the Smithson-Verkuilen transformation explicitly,",
                                  "or the Gaussian family."), nb))
  }
  if (isTRUE(spec$ar1) && !s$equally_spaced)
    err <- c(err, "AR(1) residuals need equally spaced index values; these are not. (A continuous-time correlation is not available in this engine.)")
  list(errors = unique(err), warnings = unique(wrn), summary = s)
}

# The recorded time of each column of the imported curves: clock hours
# unwrapped across midnight when the column names give clock times, else the
# numeric times, else the column index.
dance_fmer_times <- function(time_clock, time_numeric, p) {
  if (!is.null(time_clock) && length(time_clock) == p && all(is.finite(time_clock)))
    return(list(times = dance_unwrap_clock(time_clock)$times, clock = TRUE))
  if (!is.null(time_numeric) && length(time_numeric) == p && all(is.finite(time_numeric)))
    return(list(times = as.numeric(time_numeric), clock = FALSE))
  list(times = seq_len(p), clock = FALSE)
}
