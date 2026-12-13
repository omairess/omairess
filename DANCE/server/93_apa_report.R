# ==============================================================================
# server/93_apa_report.R — the APA-style analysis report
#
# WHAT THIS IS FOR. Every other export writes numbers: a CSV of scores, a PDF of
# plots, an R script that recomputes them. None of them writes the SENTENCES a
# paper needs, and the gap between "the app printed F = 4.21" and "the Methods
# section says which estimator produced it, on what basis, with which
# multiplicity correction, at what permutation resolution" is where reporting
# errors live. This module writes both halves: the analytic choices, and the
# results, in APA 7th-edition style.
#
# THREE RULES IT FOLLOWS.
#
# 1. It reports only what was actually run. Every section is conditional on the
#    corresponding result existing in `values`. A report describing an analysis
#    you did not perform is worse than no report.
#
# 2. It carries the caveats with the numbers. This audit repeatedly found the
#    app claiming more than it had computed -- an "AIC" with no likelihood, a
#    "variance decomposition" that did not decompose, a standard error of zero
#    meaning "unavailable". Those corrections are worth nothing if the document
#    generated FOR PUBLICATION reintroduces the overstatement. So each section
#    ends with what its numbers do NOT establish, in the same voice.
#
# 3. It states the resolution of what it reports. A permutation p-value has a
#    floor at 1/(B+1). Reporting "p = .0099" without "B = 100, so p cannot go
#    below .0099" reports a bound as if it were an estimate.
#
# APA 7 formatting is implemented in dance_apa_* below: no leading zero on a
# quantity that cannot exceed 1, exact p to three decimals with "< .001" as the
# floor, statistics italicised, exact degrees of freedom.
# ==============================================================================


# ---- APA number formatting ---------------------------------------------------

# APA 7 sec. 6.36: no leading zero for a statistic that cannot exceed 1
# (p, r, R-squared, eta-squared); a leading zero for everything else.
dance_apa_num <- function(x, digits = 2, bounded = FALSE) {
  if (is.null(x) || length(x) == 0) return("--")
  x <- suppressWarnings(as.numeric(x))
  out <- vapply(x, function(z) {
    if (!is.finite(z)) return("--")
    s <- formatC(z, format = "f", digits = digits)
    if (bounded) s <- sub("^(-?)0\\.", "\\1.", s)
    s
  }, character(1))
  out
}

# APA 7 sec. 6.42: exact p to three decimals; "< .001" below that.
dance_apa_p <- function(p, digits = 3) {
  v <- dance_apa_pval(p, digits)
  if (identical(v, "--")) return("--")
  if (substr(v, 1, 1) == "<" || substr(v, 1, 1) == ">") paste0("*p* ", v)
  else paste0("*p* = ", v)
}

dance_apa_pval <- function(p, digits = 3) {
  if (is.null(p) || length(p) == 0) return("--")
  p <- suppressWarnings(as.numeric(p))[1]
  if (!is.finite(p)) return("--")
  if (p < .001) return("< .001")
  if (p > .999) return("> .999")
  sub("^0\\.", ".", formatC(p, format = "f", digits = digits))
}

dance_apa_F <- function(Fv, df1, df2, p = NULL) {
  if (!is.finite(suppressWarnings(as.numeric(Fv)))) return("*F* undefined")
  out <- sprintf("*F*(%s, %s) = %s", format(df1), format(df2), dance_apa_num(Fv, 2))
  if (!is.null(p)) out <- paste0(out, ", ", dance_apa_p(p))
  out
}

# AUDIT (P12.2): `bounded` was missing here, so the cosinor section printed
# "R-squared M = 0.958" -- a leading zero on a quantity that cannot exceed 1,
# which is an APA 7 error (6.36) in exactly the same way the p-values and ranges
# were. The SD of a bounded quantity is itself bounded, so both parts follow the
# rule. The APA test suite checked p-values and ranges and not this, which is
# why it shipped.
dance_apa_M <- function(x, digits = 2, bounded = FALSE) {
  x <- x[is.finite(x)]
  if (!length(x)) return("--")
  sprintf("*M* = %s, *SD* = %s", dance_apa_num(mean(x), digits, bounded),
          dance_apa_num(stats::sd(x), digits, bounded))
}

# `bounded` propagates the no-leading-zero rule to both ends of a range: an
# eta-squared range printed as "0.007 to 0.241" is an APA error in the same way
# a single "0.007" would be.
dance_apa_range <- function(x, digits = 2, bounded = FALSE) {
  x <- x[is.finite(x)]
  if (!length(x)) return("--")
  sprintf("%s to %s", dance_apa_num(min(x), digits, bounded),
          dance_apa_num(max(x), digits, bounded))
}

# APA writes an eponymous procedure with its author's name capitalised. The app
# stores these as p.adjust() method strings ("bonferroni", "holm", "BH"), which
# are right as arguments and wrong as prose.
dance_apa_method <- function(m) {
  if (is.null(m) || !length(m)) return("--")
  switch(tolower(as.character(m)[1]),
         bonferroni = "Bonferroni", holm = "Holm", hochberg = "Hochberg",
         hommel = "Hommel", bh = , fdr = "Benjamini-Hochberg",
         by = "Benjamini-Yekutieli", tukey = "Tukey HSD",
         `games-howell` = "Games-Howell", none = "no",
         as.character(m)[1])
}

dance_md_table <- function(df, align = NULL) {
  if (is.null(df) || !nrow(df)) return(character(0))
  hdr <- names(df)
  if (is.null(align)) align <- c("l", rep("r", length(hdr) - 1))
  sep <- vapply(align, function(a) if (identical(a, "l")) ":---" else "---:",
                character(1))
  rows <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  c(paste0("| ", paste(hdr, collapse = " | "), " |"),
    paste0("| ", paste(sep, collapse = " | "), " |"),
    unname(rows))
}


# ---- the report --------------------------------------------------------------
#
# Returns a character vector of Markdown lines. `values` and `input` are the
# app's own, and nothing is recomputed here, so the report cannot disagree with
# what was on screen.
dance_apa_report <- function(values, input, title = NULL) {
  L <- character(0)
  add   <- function(...) L <<- c(L, paste0(...))
  blank <- function() L <<- c(L, "")
  h     <- function(level, text) { blank(); add(strrep("#", level), " ", text); blank() }
  `%|%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

  pkg <- function(p) tryCatch(as.character(utils::packageVersion(p)),
                              error = function(e) NA_character_)
  n_sub  <- if (!is.null(values$data)) nrow(values$data) else NA_integer_
  n_time <- if (!is.null(values$data)) ncol(values$data) else NA_integer_

  # ---------------------------------------------------------------- header --
  add("# ", title %|% "Functional data analysis: methods and results")
  blank()
  add("*Generated by DANCE on ", format(Sys.time(), "%Y-%m-%d %H:%M"), ".*")
  blank()
  add("> **How to use this document.** The *Statistical analysis* section is ",
      "written to be adapted into a Methods section and *Results* into Results, ",
      "in APA 7th-edition style. Every number comes from the analyses actually ",
      "run in this session; nothing is recomputed here, so the report cannot ",
      "disagree with what the app displayed. **Read the \"What these numbers do ",
      "not establish\" note that closes each Results subsection before ",
      "reporting anything** &mdash; several of the quantities this app produces ",
      "are descriptive and are commonly, and wrongly, reported as inferential.")
  blank()

  # ------------------------------------------------------------------ data --
  h(2, "Data")
  if (is.na(n_sub)) {
    add("No data had been imported when this report was generated.")
    return(L)
  }
  add("The analysis matrix contained ", n_sub, " curve",
      if (n_sub == 1) "" else "s", " observed at ", n_time, " time points",
      if (!is.null(values$time_labels))
        paste0(", from ", values$time_labels[1], " to ",
               values$time_labels[length(values$time_labels)]) else "", ".",
      if (!is.null(values$data_source$file))
        paste0(" It was read from ", values$data_source$file,
               if (!is.null(values$data_source$sheet)) paste0(", sheet \"", values$data_source$sheet, "\"") else "",
               ".") else "")

  # Exclusions made on the Data Import tab (server/02d_helpers_rowfilter.R).
  # APA 7 asks for the number excluded and the criterion; the app knows both,
  # but not the reason, so it asks for that rather than inventing one.
  fr_imp <- values$import_full
  rf_imp <- values$row_filter
  if (!is.null(fr_imp) && !is.null(rf_imp) && exists("dance_filter_keep", mode = "function")) {
    fk_imp <- tryCatch(dance_filter_keep(fr_imp, rf_imp$excluded_ids %|% character(0),
                                         rf_imp$excluded_levels %|% list()),
                       error = function(e) NULL)
    if (!is.null(fk_imp) && fk_imp$n_kept < fk_imp$n_total) {
      why <- character(0)
      for (nm in names(fk_imp$level_hits))
        why <- c(why, sprintf("%d with %s = %s", fk_imp$level_hits[[nm]], nm,
                              paste(rf_imp$excluded_levels[[nm]], collapse = " or ")))
      if (any(fk_imp$by_id))
        why <- c(why, sprintf("%d excluded individually", sum(fk_imp$by_id)))
      add(" Of the ", fk_imp$n_total, " curves imported, ", fk_imp$n_total - fk_imp$n_kept,
          " were excluded by the analyst before any analysis (", paste(why, collapse = "; "),
          if (any(fk_imp$by_id & fk_imp$by_level)) "; some met more than one criterion" else "",
          "), and every result below is computed on the remaining ", fk_imp$n_kept,
          ". State the reason for each exclusion: the app records what was excluded, not why.")
    }
  }

  if (!is.null(values$subject_ids)) {
    n_id <- length(unique(values$subject_ids))
    if (n_id < n_sub)
      add("These rows come from ", n_id, " distinct participants; ",
          n_sub - n_id, " row", if (n_sub - n_id == 1) " is" else "s are",
          " a repeated observation of a participant already present. A ",
          "between-groups test would treat those as independent, which is ",
          "anticonservative; use a repeated-measures design where that matters.")
    else
      add("Each row is a distinct participant (*n* = ", n_id, ").")
  }

  # AUDIT (P13.3). This was the report's ONLY statement about missing data, and
  # it is gated on values$fill_status, which the smoothing step creates. Cosinor
  # is a regression on the observations and needs no smoothing, so a perfectly
  # ordinary workflow -- import, fit cosinor, write the report -- produced a
  # document that never mentioned missingness at all. APA 7 asks for the amount
  # and the handling of missing data whether or not an imputation step ran, and
  # a reader cannot judge a curve analysis without knowing how much of it was
  # measured. The raw matrix is always available, so the count is always
  # reportable; the observed/interpolated/extrapolated split still requires the
  # smoother, because only it knows which side of a curve's own range a filled
  # cell fell on.
  fs <- values$fill_status
  if (is.null(fs) && !is.null(values$data)) {
    dm <- as.matrix(values$data)
    n_cell <- length(dm); n_miss <- sum(is.na(dm))
    if (n_miss == 0) {
      add("No values were missing: every one of the ", n_cell,
          " participant-by-time cells was measured.")
    } else {
      rows_aff <- sum(apply(dm, 1, function(r) any(is.na(r))))
      add("Of ", n_cell, " participant-by-time cells, ", n_miss, " (",
          dance_apa_num(100 * n_miss / n_cell, 1), "%) were missing, affecting ",
          rows_aff, " of ", nrow(dm), " curve", if (rows_aff == 1) "" else "s",
          ". No smoothing step has been run in this session, so these were ",
          "handled by whichever analysis read them: the cosinor fits drop ",
          "missing rows per participant and are unbiased under MCAR, while any ",
          "curve method requires a smoothed representation first.")
    }
  }
  if (!is.null(fs)) {
    n_cell <- length(fs)
    cnt <- function(k) sum(fs == k, na.rm = TRUE)
    add("Of ", n_cell, " cells, ", cnt("observed"), " (",
        dance_apa_num(100 * cnt("observed") / n_cell, 1), "%) were measured, ",
        cnt("interpolated"), " (", dance_apa_num(100 * cnt("interpolated") / n_cell, 1),
        "%) interpolated between observations and ", cnt("extrapolated"), " (",
        dance_apa_num(100 * cnt("extrapolated") / n_cell, 1),
        "%) extrapolated beyond a curve's first or last observation. ",
        "Extrapolated values are constrained by the smoother rather than ",
        "supported by data.")
  }

  if (!is.null(values$group_variables) && length(values$group_variables)) {
    gv <- values$group_variables
    rows <- do.call(rbind, lapply(names(gv), function(nm) {
      f <- droplevels(as.factor(gv[[nm]]))
      data.frame(Variable = nm, Levels = nlevels(f),
                 `n per level` = paste(sprintf("%s = %d", levels(f),
                                               as.integer(table(f))), collapse = ", "),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
    blank(); add("**Grouping variables available.**"); blank()
    L <- c(L, dance_md_table(rows, c("l", "r", "l")))
  }

  # ------------------------------------------------ statistical analysis -----
  h(2, "Statistical analysis")
  add("Analyses were carried out in R ", as.character(getRversion()),
      " with the *fda* package (version ", pkg("fda") %|% "--", ")",
      if (!is.na(pkg("mgcv"))) paste0(", *mgcv* (", pkg("mgcv"), ")") else "",
      if (!is.na(pkg("minpack.lm"))) paste0(" and *minpack.lm* (", pkg("minpack.lm"), ")") else "",
      ". All package versions are listed under Reproducibility below and are ",
      "recorded in the exported analysis script.")
  blank()

  sm <- values$smooth_fit_metrics
  if (!is.null(sm)) {
    meth <- sm$method %|% "auto"
    add("**Smoothing.** ",
        if (identical(meth, "none")) paste0("Each series was represented over ",
                                            sm$time_axis %|% "the column index", ". ")
        else paste0("Each series was represented in a ",
                    if (isTRUE(input$is_cyclic)) "Fourier" else "B-spline", " basis of ",
                    sm$n_basis %|% "--", " functions over ", sm$time_axis %|% "the column index",
                    # P19.3: the length of the cycle the Fourier basis used, and
                    # where it came from, as stored with the smoothing itself
                    if (!is.null(sm$cyclic_period) && isTRUE(is.finite(sm$cyclic_period)))
                      paste0(", with a cycle of ", format(signif(sm$cyclic_period, 6)), " ",
                             if (identical(sm$time_axis, "real clock time (hours)")) "h" else "columns",
                             " (", sm$cyclic_period_source %|% "as set", ")") else "",
                    ". "),
        if (identical(meth, "none"))
          "No smoothing was applied: each curve is its observations joined by straight lines (an order-2 B-spline basis with a knot at every observation time), with a missing value read off the line between its neighbouring observations."
        else if (identical(meth, "auto"))
          # P12.1: this used to say "over the whole sample", which was not true
          # -- the search capped its objective at 60 subjects. The cap is gone,
          # and rather than assert a scope the sentence now STATES the count, so
          # a reader can check it against the reported n. They can still differ
          # legitimately: a subject with too few observed points cannot be
          # scored and is excluded from the objective.
          paste0("The smoothing parameter was chosen by minimising the mean ",
                 "generalised cross-validation score across ",
                 if (!is.null(sm$lambda_n_used) && is.finite(sm$lambda_n_used))
                   paste0("all ", sm$lambda_n_used, " ",
                          if (!is.null(sm$n_subjects) &&
                              is.finite(sm$n_subjects) &&
                              sm$n_subjects != sm$lambda_n_used)
                            paste0("of the ", sm$n_subjects, " ") else "",
                          "subjects with enough observed time points to be scored")
                 else "the sample",
                 ", giving lambda = ",
                 formatC(sm$lambda %|% NA, format = "e", digits = 2),
                 ". A single parameter was used for the whole sample rather ",
                 "than one per subject, so the curves remain comparable. ",
                 "(In *fda*, lambda = 0 is the unpenalised fit rather than an ",
                 "automatic selection; the value quoted here is the one the GCV ",
                 "search returned.)")
        else
          paste0("The smoothing parameter was set by hand to lambda = ",
                 formatC(sm$lambda %|% NA, format = "e", digits = 2), "."),
        " Missing time points were filled by the smoother rather than by ",
        "listwise deletion, so every curve contributes over the whole interval.")
    blank()
  }

  wr <- values$warping_results
  if (!is.null(wr)) {
    mlab <- switch(wr$method %|% "",
      linear_shift = "shift registration, a translation of the time axis",
      parametric   = sprintf("parametric registration in the %s family",
                             wr$family %|% "selected"),
      landmark     = paste0("landmark registration, a monotone piecewise-linear map through matched landmarks",
                            if (!is.null(wr$landmarks_used) && length(wr$landmarks_used))
                              sprintf(" placed by hand at %s",
                                      paste(dance_apa_num(wr$landmarks_used, 3), collapse = ", "))
                            else " detected automatically, by the same deterministic rule for every curve (the strongest turning point of that curve nearest each reference position taken from the sample mean)"),
      wr$method %|% "an unnamed method")
    add("**Curve registration.** Curves were registered by ", mlab, ". ")
    if (identical(wr$method, "linear_shift"))
      add("A shift is a translation, not an endpoint-preserving ",
          "reparameterisation. ",
          if (identical(wr$boundary, "periodic wrap"))
            "The design was treated as periodic, so the warp wraps and every curve stays within the observed domain."
          else
            "The design was not treated as periodic, so values beyond the observed domain were filled by constant extrapolation; the proportion extrapolated is reported with the diagnostics.")
    else if (identical(wr$method, "parametric"))
      add("The parameter search was restricted to the interval on which the ",
          "family is a strictly increasing bijection of the observed interval, ",
          "and widened where necessary to contain that family's identity, so ",
          "that \"this curve needs no registration\" was always an available ",
          "answer.")
    if (identical(wr$method, "landmark")) {
      # P13.4: state the rule, not only its exceptions. "0 curves were rejected"
      # is a result; silence is not, and a reader cannot tell the two apart.
      if (!is.null(wr$n_rejected) && wr$n_rejected > 0)
        add(" Landmarks that cross or duplicate cannot define a monotone time ",
            "warp; ", wr$n_rejected, " curve", if (wr$n_rejected == 1) "" else "s",
            " yielded such landmarks and ", if (wr$n_rejected == 1) "was" else "were",
            " left UNREGISTERED rather than registered with a fold, and ",
            if (wr$n_rejected == 1) "is" else "are",
            " therefore carried through the analyses in their original time.")
      else
        add(" Landmarks that cross or duplicate cannot define a monotone time ",
            "warp, and such curves are left unregistered rather than registered ",
            "with a fold; no curve required that here.")
    }
    # P11.4: the estimate has a resolution, and a paper is the last place a
    # difference below it should be read as a finding. The report states the
    # floor next to the method, in the Methods section, where a reader checks
    # whether a reported phase difference is resolvable at all.
    ng <- length(wr$time_points %|% numeric(0))
    if (identical(wr$method, "linear_shift") && ng > 1)
      add(" The shift was estimated on the ", ng, "-point analysis grid, so ",
          "the resolution of the estimate is one grid step, ",
          dance_apa_num(1 / (ng - 1), 4, bounded = TRUE),
          " of the observed interval; differences smaller than that are not ",
          "resolvable and are not interpreted.")
    ap <- tryCatch(dance_amp_phase(values$fd_obj, wr), error = function(e) NULL)
    if (isTRUE(ap$ok))
      add(" How the registration divided the variation between amplitude and ",
          "phase was quantified by the decomposition of Kneip and Ramsay (2008), ",
          "computed with fda::AmpPhaseDecomp.")
    if (!is.null(values$group_labels) && nlevels(droplevels(factor(values$group_labels))) >= 2)
      add(" Each participant's registration estimate (",
          if (identical(wr$method, "linear_shift")) "the time shift"
          else if (identical(wr$method, "parametric")) "the warp parameter"
          else "the mean displacement of the time axis",
          ") was compared between groups ",
          if (identical(wr$method, "linear_shift") && identical(wr$boundary, "periodic wrap"))
            "with the Watson-Williams test, the shifts being angles on the cycle."
          else "with Welch's one-way ANOVA and the Kruskal-Wallis test, so that the timing differences registration removes from the curves are reported rather than discarded.")
    blank()
  }

  sm <- values$shift_model
  if (isTRUE(sm$ok)) {
    add("**Timing between participants.** Whether participants' curves differed ",
        "in timing was tested with a shape-invariant (self-modelling) mixed model ",
        "(Lawton, Sylvestre, & Maggio, 1972; Kneip & Gasser, 1988): every curve was ",
        "modelled as one common curve -- a natural cubic spline with ", sm$df,
        " degrees of freedom -- moved up or down and shifted in time by ",
        "participant-specific normal random effects, and fitted by maximum ",
        "likelihood (nlme) to the ", sm$n_obs, " raw observations of ",
        sm$n_participants, " participants. The standard deviation of the shifts ",
        "was estimated with a 95% confidence interval and tested against the same ",
        "model without shifts by a likelihood-ratio test whose *p* value is half ",
        "the &chi;<sup>2</sup>(1) tail, because a standard deviation of zero lies on ",
        "the boundary of the parameter space (Self & Liang, 1987). The model allows ",
        "a shift of time only, not a stretching, and treats residuals as independent.")
    blank()
  }

  mx <- values$mixed_results
  if (!is.null(mx) && isTRUE(mx$ok)) {
    add("**Mixed design.** ", mx$between_name, " varied between participants and ",
        mx$within_name, " within them. ")
    if (identical(mx$kind, "permutation")) {
      add("The three effects were tested by permutation. Condition labels ",
          "were relabelled within each participant for the within-participant ",
          "effect; whole participants were relabelled across groups for the ",
          "between-participant effect; and for the interaction, group labels ",
          "were relabelled on the participant-centred profiles, which is valid ",
          "because an interaction is a between-group difference in the ",
          "within-participant contrast and those profiles are exchangeable ",
          "across groups under its null whatever the main effects do. ",
          "*p* values were computed as (1 + #{*T*\\* >= *T*}) / (1 + *B*) with ",
          "*B* = ", mx$n_permutations, ", so none can be exactly zero; the ",
          "smallest attainable value is ", dance_apa_num(mx$p_floor, 4, bounded = TRUE),
          ". Pointwise values were adjusted across time points by ", mx$correction,
          " and evaluated at alpha = ", dance_apa_num(mx$alpha, 2, bounded = TRUE), ".")
      # AUDIT (P20/R5). This paragraph used to say EXACT permutation, full stop.
      # Only the within-participant scheme is exact; the two that move
      # participants across groups are exact only under exchangeability, which
      # unequal dispersion breaks. A Methods section that overstates the
      # guarantee is a Methods section a reviewer is entitled to reject.
      add(" The within-participant relabelling is stratified inside a ",
          "participant and is therefore exact. The two schemes that move ",
          "participants across groups are exact only when the groups are ",
          "exchangeable -- identical distributions, not merely equal means -- ",
          "so their statistic was Welch-type studentised (Janssen, 1997; ",
          "Pauly, Brunner, & Konietschke, 2015), which is asymptotically valid ",
          "under unequal variances and remains exact under exchangeability.")
      liberal <- Filter(function(nm) identical(mx[[nm]]$calibration$status, "liberal"),
                        intersect(c("between", "interaction"), names(mx)))
      if (length(liberal))
        add(" **Caution.** For the ",
            paste(c(between = "between-participant effect",
                    interaction = "interaction")[liberal], collapse = " and the "),
            ", the smallest group had ", mx$min_group_n, " participants and the ",
            "groups' dispersions differed enough that the studentised ",
            "permutation is anti-conservative at this sample size. Those ",
            "*p* values should be read as descriptive, and the inferential ",
            "claim taken from the model-based estimator instead.")
      if (!is.null(mx$multiplicity_family))
        add(" Multiplicity: ", mx$multiplicity_family, ".")
    }
    else if (identical(mx$kind, "fanova") || identical(mx$kind, "model"))
      add("A generalised additive mixed model was fitted over the ",
          "(participant, time) long form with a penalised spline of time in ",
          "each cell of the design and a factor-smooth random curve per ",
          "participant, estimated by ", mx$method, ". The repeated measurement ",
          "is therefore part of the model rather than something permuted ",
          "around. The interaction was assessed by refitting without it and ",
          "comparing by AIC, because with penalised smooths there is no single ",
          "exact test of \"the cell curves differ\".")
    else
      add("A linear mixed model was fitted over all observations with the ",
          "cosine and sine pair of a period-", format(mx$period), " cosinor ",
          "crossed with both factors, and a random intercept",
          if (isTRUE(mx$random_rhythm)) " and random cosine/sine pair" else "",
          " per participant. Differences in the rhythm were tested by ",
          "likelihood-ratio tests that drop a cosine/sine pair together, so ",
          "each is a two-degree-of-freedom test of amplitude or phase rather ",
          "than of either alone; the models were refitted by maximum ",
          "likelihood for those comparisons, since REML likelihoods are not ",
          "comparable across different fixed effects.")
    # AUDIT (P18.4): say which data the model saw. The rest of the pipeline runs
    # on the smoothed curves, so a reader is entitled to assume these did too.
    add(" Mixed models were fitted to the RAW observations rather than to the ",
        "smoothed curves: the model estimates the temporal structure itself, ",
        "so supplying it with pre-smoothed data would smooth twice and distort ",
        "the residual model.")
    if (!identical(mx$kind, "permutation"))
      add(" This model is not a permutation test: the smoothing parameters and ",
          "variance components were estimated from these data and the tests ",
          "condition on those estimates, so the *p* values are approximate.")
    blank()
  }

  fa <- values$fanova_results
  if (!is.null(fa)) {
    add("**Functional ANOVA.** ")
    # AUDIT (P13.4). The report described the test and never said WHICH CURVES it
    # was computed on. With a registration in the session that is the difference
    # between a claim about amplitude alone and a claim about amplitude and phase
    # together, and a reader has no way to tell the two apart from the output.
    # `used_warped` is what the analysis actually ran on, not what was requested.
    if (!is.null(values$warping_results) || isTRUE(fa$used_warped)) {
      if (isTRUE(fa$used_warped))
        add("This test was computed on the REGISTERED curves",
            if (!is.null(fa$warp_method_used))
              paste0(" (", fa$warp_method_used, " registration)") else "",
            ". Registration removes phase variation into the warping functions, ",
            "so a group difference found here is a difference in AMPLITUDE at ",
            "aligned time; it is not evidence that the groups differ in timing. ",
            "Differences in timing are the warping parameters, and are tested ",
            "separately if at all. ")
      else
        add("This test was computed on the UNREGISTERED curves, even though a ",
            "registration exists in this session, so a group difference here ",
            "may reflect a difference in timing, in amplitude, or in both. ")
    }
    if (identical(fa$design, "within"))
      add("A pointwise repeated-measures ANOVA was computed at each evaluation ",
          "point on the complete cases available there. The null distribution ",
          "was obtained by permuting condition labels *within each ",
          "participant*, one relabelling per participant per replicate applied ",
          "at every time point, so that whole trajectories rather than ",
          "individual values were exchanged (*B* = ", format(fa$n_permutations),
          "). Effect size is partial eta-squared, formed from the same sums of ",
          "squares as the *F* statistic.")
    else
      add("A pointwise one-way ANOVA was computed at each evaluation point, ",
          "with the null distribution obtained by permuting group labels ",
          "across whole curves (*B* = ", format(fa$n_permutations),
          "). Effect size is eta-squared.")
    add(" Pointwise *p* values were adjusted across time points by the ",
        "Benjamini-Hochberg false discovery rate and evaluated at alpha = ",
        dance_apa_num(fa$alpha %|% .05, 2, bounded = TRUE),
        ". Monte Carlo *p* values were computed as (1 + #{*T*\\* >= *T*}) / ",
        "(1 + *B*), so they can never be exactly zero; the smallest attainable ",
        "value here is ", dance_apa_pval(1 / ((fa$n_permutations %|% 0) + 1), 4), ".")
    blank()
  }

  pw <- values$pairwise_results
  if (!is.null(pw)) {
    m <- length(pw$pair_names)
    add("**Post-hoc comparisons.** All ", m, " pairwise comparisons were tested ",
        "by the same permutation procedure (*B* = ", format(pw$n_permutations),
        if (!is.null(pw$omnibus_permutations) &&
            !identical(as.integer(pw$omnibus_permutations), as.integer(pw$n_permutations)))
          paste0("; the omnibus test used ", format(pw$omnibus_permutations)) else "",
        "), with the global statistic given by the integrated squared ",
        "difference between the two mean curves. Familywise error was ",
        "controlled by the ", dance_apa_method(pw$correction_method), " correction.")
    afl <- if (identical(pw$correction_method, "none")) 1 / (pw$n_permutations + 1)
           else m / (pw$n_permutations + 1)
    add(" The smallest attainable *adjusted* *p* at this permutation count is ",
        dance_apa_pval(afl, 4),
        if (afl > (pw$alpha %|% .05))
          ", which exceeds the alpha level used: at this resolution no comparison could reach significance whatever the data showed."
        else ".")
    blank()
  }

  pa <- values$pca_anova
  if (!is.null(pa)) {
    add("**Component scores.** Group differences on the functional principal ",
        "component scores were tested component by component. Omnibus *p* ",
        "values were adjusted across components by the ",
        dance_apa_method(pa$across_pc_correction), " method, and pairwise comparisons within a ",
        "component were computed only where the across-component adjusted ",
        "omnibus *p* passed a gate of ",
        dance_apa_num(pa$posthoc_gate %|% .05, 2, bounded = TRUE),
        ", using the ", dance_apa_method(pa$posthoc_method), " correction.")
    blank()
  }

  hm <- values$harmonic_model
  if (!is.null(hm)) {
    hm_mixed <- identical(hm$approach %|% "two_stage", "mixed") && isTRUE(hm$traj$ok)
    trend_txt <- if (!identical(hm$trend_type %|% "none", "none"))
      paste0(", with a ", switch(hm$trend_type,
             exp_sat = "saturating-exponential", linear = "linear",
             log = "logarithmic", hm$trend_type), " trend term") else ""
    # the model structure, in words: a trend-only model has no cosinor basis
    harm_txt <- if ((hm$n_harmonics %|% 1L) >= 1)
      paste0("a cosinor basis of period ", format(hm$period), " with ",
             hm$n_harmonics, " harmonic", if (hm$n_harmonics == 1) "" else "s", trend_txt)
      else paste0("a non-periodic ", switch(hm$trend_type, exp_sat = "saturating-exponential",
                                           linear = "linear", log = "logarithmic", hm$trend_type),
                  " trend without harmonics (a trend-only model)")
    if (hm_mixed) {
      # ONE model, described as one model: what was regressed on what, the
      # random structure actually reached, how the design effects were tested,
      # and what happened to the fit -- singular and simplified are stated, not
      # hidden behind "converged".
      ff <- hm$traj
      dts <- ff$spec$design_terms; cls <- ff$spec$classification
      des_txt <- if (length(dts)) paste0(", crossed with ", paste(vapply(dts, function(f) {
        r <- cls[cls$factor == f, ][1, ]
        sprintf("%s (%s-participant, %d levels)", f, r$role, r$n_levels)
      }, character(1)), collapse = " and ")) else ""
      dfm <- input$harmonic_df_method %|% "kr"
      add("**Cosinor (harmonic) regression, mixed-effects.** One linear mixed ",
          "model was fitted by ", if (isTRUE(ff$REML)) "REML" else "maximum likelihood",
          " (lme4) to the raw observations of all ", ff$spec$n_participants,
          " participants (", ff$spec$n_obs, " observations): the response was ",
          "regressed on ", harm_txt, des_txt, ", with random effects for each ",
          "participant on the same basis (", ff$re_label, ").")
      if (!is.null(ff$residual_ar))
        add(" Residuals within a curve were modelled as a continuous-time first-order ",
            "autoregressive process, corr(e(t), e(t')) = \u03c6^|t \u2212 t'| with t in hours ",
            "(CAR(1); Pinheiro & Bates, 2000), which accommodates unequal spacing and missing ",
            "observations; \u03c6 was estimated by profile likelihood (",
            if (identical(ff$residual_ar$method, "REML")) "REML" else "maximum likelihood, jointly with the time constant",
            ") and the model refitted by REML at its estimate, with the fit computed on the ",
            "whitened data (an exact transformation for this structure). Inference treats ",
            "\u03c6 as known.")
      else
        add(" Residuals were modelled as independent, with one variance.")
      if (!is.null(hm$dv_name))
        add(" The dependent variable was ", hm$dv_name,
            if (!is.null(hm$dv_units)) paste0(" (", hm$dv_units, ")") else "", ".")
      add(" Time was measured from ", if (identical(dance_origin_phrase(hm), "the time origin"))
            paste0("a time origin set at ", dance_clock_label(dance_clock_origin(hm), 24, show_day = FALSE),
                   ", ", format(signif(hm$origin_lead, 3)), " h before the first observation ",
                   "(the intercept is the extrapolated midline there)") else "the first observation",
          ", and the period was ",
          "FIXED rather than estimated, so amplitude and acrophase are conditional ",
          "on that choice; acrophases are reported in clock time.")
      add(" Effects of the design factors were tested as marginal contrasts on the ",
          "fixed effects (difference contrasts on the factors in the effect, equal ",
          "weights over the others) with ",
          switch(dfm, kr = "Kenward-Roger", satterthwaite = "Satterthwaite", "approximate"),
          " denominator degrees of freedom. Each cell's amplitude and acrophase ",
          "were read off its (cosine, sine) coefficients, with uncertainty from ",
          "joint draws of the fixed-effect vector; no second-stage test was run ",
          "on participant-level estimates.")
      if (isTRUE(ff$singular))
        add(" The random-effects fit was singular (", ff$boundary_dims %|% 1L,
            " variance dimension", if (identical(as.integer(ff$boundary_dims %|% 1L), 1L)) "" else "s",
            " at zero); the term was retained and the fixed-effect tests are unaffected.")
      if (isTRUE(ff$simplified))
        add(" The requested random structure did not converge; the structure used ",
            "is rung ", ff$re_rung, " of ", ff$n_rungs, " (", ff$re_label, ").")
    } else {
      add("**Cosinor (harmonic) regression, two-stage.** Each participant's ",
          "series was fitted separately, by least squares, with ", harm_txt,
          ", to the raw observations; the cosinor is a regression on the ",
          "observations and handles missing time points natively, so no ",
          "smoothing was required.")
      if (!is.null(hm$dv_name))
        add(" The dependent variable was ", hm$dv_name,
            if (!is.null(hm$dv_units)) paste0(" (", hm$dv_units, ")") else "", ".")
      add(" The period was FIXED at ", format(hm$period),
          " rather than estimated, so the acrophase and amplitude are conditional ",
          "on that choice.")
      add(" Acrophase is reported in clock time, measured from the first time ",
          "point of the recording, which is also where every participant's trend ",
          "starts; a phase has no meaning without the origin it is measured from.")
      add(" Rhythm detection used the zero-amplitude *F* test, which compares the ",
          "full model against a refit containing the trend but no harmonics; it ",
          "tests whether the rhythmic amplitude is distinguishable from zero, ",
          "not whether the cosinor is the correct functional form.")
      add(" Joint confidence regions for amplitude and acrophase were obtained ",
          "from the error ellipse of the (cosine, sine) coefficient pair rather ",
          "than by treating the two as independent, following Bingham et al. ",
          "(1982); where the ellipse contains the origin the acrophase is not ",
          "identified at that level and is reported as such rather than as a ",
          "point estimate.")
      ms <- hm$model_selection
      if (!is.null(ms) && nrow(ms) > 0) {
        kmax <- attr(ms, "n_harmonics_max") %|% hm$n_harmonics
        add(" The reported specification was chosen from a nested set of ",
            nrow(ms), " candidates: every trend the app offers (none, linear, ",
            "logarithmic and saturating exponential) crossed with the cumulative ",
            "harmonic sets up to the ", kmax, " selected (H1",
            if (kmax > 1) paste0(" through H1-H", kmax) else "",
            "). Harmonics are cumulative, so a higher harmonic is never fitted ",
            "without the ones below it. Candidates were ranked by AICc, ",
            "corrected for the small ratio of observations to parameters that a ",
            "single participant's series gives, averaged per participant over ",
            "the same participants in every cell (the ",
            attr(ms, "n_common") %|% "", " scorable under every candidate), with ",
            "Akaike weights.")
      }
      if (!is.null(hm$group_var_name)) {
        add(" Participants were grouped by ", hm$group_var_name, ". Group ",
            "differences were tested on the per-participant point estimates: a ",
            "one-way MANOVA (Wilks' lambda) on the complete coefficient vector, ",
            "one-way ANOVAs on the scalar parameters, the population-mean ",
            "cosinor of Bingham et al. (1982) for each harmonic's amplitude and ",
            "acrophase, and the Watson-Williams *F* test on the per-participant ",
            "acrophases, which assumes von Mises distributions with a common and ",
            "sufficiently high concentration in each group. This is a two-stage ",
            "procedure: every participant's estimate is treated as exact, so a ",
            "participant whose rhythm is poorly determined counts as much as one ",
            "whose rhythm is precise.")
      }
    }
    blank()
    # EVERY assumption of the run, the list the summary prints, so a Methods
    # section adapted from this one can state each default and convention the
    # prose above does not name
    at <- if (exists("dance_cosinor_assumptions", mode = "function"))
      tryCatch(dance_cosinor_assumptions(hm, hm$traj, input$harmonic_df_method %|% "kr"),
               error = function(e) NULL) else NULL
    if (!is.null(at) && nrow(at)) {
      add("*Assumptions and fixed settings of the cosinor analysis* -- defaults, ",
          "conventions and rules of the method that the paragraph above does not set out:")
      blank()
      for (i in seq_len(nrow(at))) add("- **", at$area[i], ".** ", at$text[i])
      blank()
    }
  }

  rg <- values$reg_model
  if (!is.null(rg)) {
    add("**Function-on-scalar regression.** ")
    if (identical(rg$inference, "analytic-t-fdr")) {
      add("A separate ordinary least-squares regression was fitted at each time ",
          "point. Standard errors and *p* values are analytical, referred to ",
          "*t* on ", format(rg$df_resid), " degrees of freedom and adjusted ",
          "across time points by the Benjamini-Hochberg false discovery rate.")
      if (!is.null(rg$n_boot))
        add(" A residual bootstrap (*B* = ", format(rg$n_boot), ") supplied a ",
            "percentile confidence interval for the coefficient curves. It is ",
            "not the test: the residual bootstrap resamples from the same ",
            "homoscedastic model the analytical standard error assumes, so it ",
            "estimates the same quantity with additional Monte Carlo variance. ",
            "The interval and the test may therefore disagree at the margin.")
    } else {
      add("A generalised additive model was fitted over the (participant, time) ",
          "long form, with a penalised spline in time and a by-smooth per ",
          "predictor, estimated by REML. Coefficient curves are prediction ",
          "contrasts; no pointwise standard error is propagated through them, ",
          "so no coefficient-curve inference is reported. Term-level tests are ",
          "available from the model summary.")
    }
    blank()
  }

  cl <- values$clustering_results
  if (!is.null(cl)) {
    add("**Functional clustering.** Curves were clustered by ",
        cl$method_label %|% cl$method, " into ", cl$k, " clusters",
        if (!identical(cl$standardize %|% "none", "none"))
          paste0(", after ", cl$standardize, " standardisation") else "",
        ". Partition quality is described by the average silhouette width and ",
        "the Calinski-Harabasz index. Neither is a test, and the number of ",
        "clusters was set by the analyst rather than estimated.")
    blank()
  }
  # ------------------------------------------------------------- results -----
  h(2, "Results")
  any_result <- FALSE
  tlab <- function(frac) {
    if (is.null(values$time_labels) || !is.finite(frac)) return(NULL)
    k <- length(values$time_labels)
    values$time_labels[max(1, min(k, round(frac * (k - 1) + 1)))]
  }

  if (!is.null(sm) && is.finite(sm$mean_r_squared %|% NA)) {
    any_result <- TRUE
    h(3, "Smoothing fit")
    add("The smoother reproduced the observed series closely, ",
        "*R*<sup>2</sup> = ", dance_apa_num(sm$mean_r_squared, 3, bounded = TRUE),
        if (is.finite(sm$sd_r_squared %|% NA))
          paste0(" (*SD* = ", dance_apa_num(sm$sd_r_squared, 3, bounded = TRUE), ")") else "",
        ", *RMSE* = ", dance_apa_num(sm$mean_rmse, 3),
        if (is.finite(sm$sd_rmse %|% NA))
          paste0(" (*SD* = ", dance_apa_num(sm$sd_rmse, 3), ")") else "", ".",
        if (is.finite(sm$mean_df %|% NA))
          paste0(" The fitted curves used ", dance_apa_num(sm$mean_df, 1),
                 " effective degrees of freedom on average.") else "")
    blank()
    add("*What these numbers do not establish.* A high smoothing ",
        "*R*<sup>2</sup> means the basis followed the observations, not that ",
        "the smoothing parameter was well chosen: an interpolating fit attains ",
        "*R*<sup>2</sup> = 1.00 by construction.")
  }

  if (!is.null(fa)) {
    any_result <- TRUE
    h(3, if (identical(fa$design, "within"))
           "Repeated-measures functional ANOVA" else "Functional ANOVA")
    ns <- sum(fa$sig_regions, na.rm = TRUE); nt <- length(fa$p_values_adjusted)
    add("Comparing ", fa$n_groups, " ",
        if (identical(fa$design, "within")) "conditions" else "groups",
        if (!is.null(fa$group_var)) paste0(" of ", fa$group_var) else "", " (",
        paste(sprintf("%s: *n* = %d", fa$groups, fa$group_sizes), collapse = "; "),
        "), the curves differed at ", ns, " of ", nt,
        " evaluation points after false-discovery-rate adjustment (",
        dance_apa_num(100 * ns / nt, 1), "% of the interval).")
    if ((fa$n_undefined %|% 0) > 0)
      add(" *F* was undefined at ", fa$n_undefined, " further point",
          if (fa$n_undefined == 1) "" else "s",
          " where there was no residual variation; those points are reported ",
          "as missing rather than as null results.")
    idx <- which.max(replace(fa$F_stat, !is.finite(fa$F_stat), -Inf))
    if (length(idx) == 1 && is.finite(fa$F_stat[idx])) {
      when <- tlab(fa$time_points[idx])
      add(" The largest difference occurred",
          if (!is.null(when)) paste0(" near ", when) else "", ", ",
          dance_apa_F(fa$F_stat[idx], fa$df_between, fa$df_within,
                    fa$p_values_adjusted[idx]), " (FDR-adjusted).")
    }
    add(" ", if (identical(fa$eta_squared_type, "partial"))
              "Partial eta-squared" else "Eta-squared",
        " averaged ", dance_apa_num(mean(fa$eta_squared, na.rm = TRUE), 3, bounded = TRUE),
        " across the interval (range ", dance_apa_range(fa$eta_squared, 3, TRUE), ").")
    if (is.finite(fa$L2_stat %|% NA))
      add(" The global *L*<sup>2</sup> statistic was ",
          dance_apa_num(fa$L2_stat, 3),
          if (is.finite(fa$p_value_L2 %|% NA))
            paste0(", ", dance_apa_p(fa$p_value_L2), ".")
          else if (identical(fa$design, "within"))
            ". This procedure computes no global *p* value for a repeated-measures design; the optional global test is that of Kurylo and Smaga (2023)."
          else "; its *p* value could not be computed, because no permutation gave a defined statistic.")
    if (isTRUE((fa$n_dropped %|% 0) > 0))
      add(" ", as.integer(fa$n_dropped), " curve(s) with a missing ",
          if (identical(fa$design, "within")) "subject or condition" else "group",
          " value were left out of the test.")
    blank()
    add("*What these numbers do not establish.* The pointwise procedure ",
        "answers *where* the curves differ, not *whether* they differ overall. ",
        "The false-discovery-rate adjustment controls the expected proportion ",
        "of false positives among the flagged points, not the familywise error. ",
        if (identical(fa$eta_squared_type, "partial"))
          "Partial eta-squared removes between-participant variance from its denominator and is therefore not comparable with the classical eta-squared reported for between-groups designs."
        else "")
  }

  if (!is.null(pw)) {
    any_result <- TRUE
    h(3, "Post-hoc pairwise comparisons")
    rows <- do.call(rbind, lapply(pw$pair_names, function(nm) {
      r <- pw$results[[nm]]
      data.frame(Comparison = nm, `n₁` = r$n1, `n₂` = r$n2,
                 `L²` = dance_apa_num(r$L2_stat, 3),
                 `p` = dance_apa_pval(r$p_value_L2),
                 `p adj` = dance_apa_pval(r$p_value_L2_adjusted),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
    L <- c(L, dance_md_table(rows)); blank()
    nsig <- sum(vapply(pw$results, function(x) isTRUE(x$sig_global), logical(1)))
    add(nsig, " of ", length(pw$pair_names), " comparisons remained significant ",
        "after the ", dance_apa_method(pw$correction_method), " correction at alpha = ",
        dance_apa_num(pw$alpha, 2, bounded = TRUE), ".")
    fl <- 1 / (pw$n_permutations + 1)
    praw <- vapply(pw$results, function(x) as.numeric(x$p_value_L2), numeric(1))
    n_at <- sum(is.finite(praw) & praw <= fl + 1e-12)
    if (n_at > 0)
      add(" ", n_at, " comparison", if (n_at == 1) "" else "s",
          " reached the smallest *p* value this permutation count can produce (",
          dance_apa_pval(fl, 4), "); ", if (n_at == 1) "its true value is" else "their true values are",
          " below that bound and this run cannot separate ",
          if (n_at == 1) "it" else "them",
          ". Identical *p* values in the table above are the resolution limit, ",
          "not a tie.")
    blank()
    add("*What these numbers do not establish.* A permutation *p* value is a ",
        "Monte Carlo estimate: re-running with a different seed moves it by ",
        "roughly its own standard error, and no permutation test can report a ",
        "*p* below 1/(*B* + 1).")
  }

  if (!is.null(values$pca_results)) {
    any_result <- TRUE
    pr <- values$pca_results
    nk <- dance_n_harmonics(pr)
    if (nk >= 1) {
      h(3, "Functional principal component analysis")
      vp <- pr$varprop[seq_len(nk)]
      rot <- identical(pr$rotation, "varimax")
      add("The first ", nk, " functional principal component",
          if (nk == 1) "" else "s", " accounted for ",
          dance_apa_num(100 * sum(vp), 1), "% of the variance",
          if (!is.null(wr))
            " of the *registered* curves, so these components describe amplitude variation; the phase variation is carried by the warping parameters"
          else "", ".",
          if (rot) paste0(" The ", nk, " components were rotated by VARIMAX (fda::varmx.pca.fd; Ramsay & ",
                          "Silverman, 2005). The rotated components (RC) explain the same total variance, ",
                          "are not ordered by variance, and depend on the number of components retained; ",
                          "the component scores analysed below are the rotated scores.") else "")
      rows <- data.frame(Component = paste0(if (rot) "RC" else "PC", seq_len(nk)),
                         `Variance (%)` = dance_apa_num(100 * vp, 1),
                         `Cumulative (%)` = dance_apa_num(100 * cumsum(vp), 1),
                         check.names = FALSE, stringsAsFactors = FALSE)
      if (rot) rows$`Unrotated PC (%)` <- dance_apa_num(100 * pr$varprop_unrotated[seq_len(nk)], 1)
      blank(); L <- c(L, dance_md_table(rows)); blank()
      add("*What these numbers do not establish.* The number of components ",
          "retained was chosen by the analyst. Variance explained is not ",
          "evidence that a component is interpretable or that it would ",
          "reappear in a new sample.")
    }
  }

  if (!is.null(pa) && !is.null(pa$k)) {
    any_result <- TRUE
    h(3, "Group differences on component scores")
    rows <- do.call(rbind, lapply(seq_len(pa$k), function(j) {
      o <- pa$omnibus[[j]]
      data.frame(Component = paste0("PC", j),
                 `F` = if (is.null(o)) "--" else dance_apa_num(o$F, 2)[1],
                 # dance_pc_omnibus() names these df1/df2, not df_between/df_within;
                 # sprintf() on a NULL yields character(0) and data.frame() then
                 # fails with "arguments imply differing number of rows".
                 `df` = if (is.null(o)) "--" else sprintf("%s, %s", o$df1, o$df2),
                 `p` = dance_apa_pval(pa$p_omnibus[j]),
                 `p adj` = dance_apa_pval(pa$p_omnibus_adj[j]),
                 `ω²` = if (is.null(o)) "--" else paste(dance_apa_num(o$omega2, 3, bounded = TRUE)[1],
                                                         o$omega2_size %||% ""),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
    L <- c(L, dance_md_table(rows)); blank()
    add("*p* values are adjusted across components by the ",
        dance_apa_method(pa$across_pc_correction), " method. ",
        "ω² (omega-squared) is the variance in the component scores explained by group; ",
        dance_es_rules_note("eta2"))
    blank()
    add("*What these numbers do not establish.* A component that separates the ",
        "groups is not thereby the component that matters scientifically: the ",
        "components were extracted without reference to the grouping, and their ",
        "order reflects variance, not relevance.")
  }

  if (!is.null(hm) && (!is.null(hm$individual_fits) || isTRUE(hm$traj$ok))) {
    any_result <- TRUE
    hm_mixed <- identical(hm$approach %|% "two_stage", "mixed") && isTRUE(hm$traj$ok)
    clock_o <- tryCatch(dance_clock_origin(hm), error = function(e) 0)
    acro_txt <- function(hours, k) tryCatch(
      dance_acrophase_label(hours = hours, period = hm$period, harmonic = k,
                            clock_origin = clock_o, all = FALSE),
      error = function(e) dance_apa_num(hours, 2))
    stat_txt <- function(r) if (is.finite(r$df2 %|% NA_real_))
      sprintf("*F*(%s, %s) = %s", format(r$df1), dance_apa_num(r$df2, 1),
              dance_apa_num(r$statistic %|% r$F, 2))
      else sprintf("χ²(%s) = %s", format(r$df1), dance_apa_num(r$statistic %|% r$F, 2))
    # THE THREE QUESTIONS: the tests and the group estimates of the comparison
    # tab, from the same builder (server/08k_helpers_outcomes.R).
    q_section <- function() {
      o <- if (exists("harmonic_outcomes", mode = "function"))
        tryCatch(harmonic_outcomes(), error = function(e) NULL) else NULL
      if (is.null(o) || !isTRUE(o$ok)) return(invisible(NULL))
      add("**Results by question.** Model structure: ",
          tolower(DANCE_STRUCTURE_LABEL[[o$structure]]), ". The omnibus test asks whether the ",
          "groups' complete fitted trajectories differ at all; the three domains then ask how: ",
          "overall response level, circadian-like rhythmicity and homeostatic-like accumulation. ",
          "These describe a periodic and a non-periodic component of the fitted curve; they do not ",
          "identify the endogenous processes C and S. Each *F* test carries partial eta-squared ",
          "(η²p = *F* df1 / (*F* df1 + df2)), the share of variance it explains: approximate for a ",
          "mixed-model *F*, multivariate for a MANOVA; none for a χ² or circular test. ",
          dance_es_rules_note("eta2"))
      blank()
      for (dom in c("omnibus", "level", "rhythm", "accumulation", "accumulation_model")) {
        t_d <- if (!is.null(o$tests)) o$tests[o$tests$domain == dom, , drop = FALSE] else NULL
        e_d <- if (!is.null(o$estimates)) o$estimates[o$estimates$domain == dom, , drop = FALSE] else NULL
        if ((is.null(t_d) || !nrow(t_d)) && (is.null(e_d) || !nrow(e_d))) next
        add("*", DANCE_OUTCOME_DOMAINS[[dom]], ".*"); blank()
        if (!is.null(t_d) && nrow(t_d)) {
          rows <- data.frame(
            Test = paste0(t_d$label, ifelse(t_d$primary, " (primary)", "")),
            Statistic = vapply(seq_len(nrow(t_d)), function(i) {
              r <- t_d[i, ]
              if (!is.finite(r$statistic)) "--"
              else if (is.finite(r$df2)) sprintf("*F*(%s, %s) = %s", format(r$df1), dance_apa_num(r$df2, 1),
                                                dance_apa_num(r$statistic, 2))
              else sprintf("\u03c7\u00b2(%s) = %s", format(r$df1), dance_apa_num(r$statistic, 2)) }, ""),
            p = vapply(t_d$p, dance_apa_pval, ""),
            `η²p [95% CI]` = vapply(seq_len(nrow(t_d)), function(i) {
              r <- t_d[i, ]
              if (!is.finite(r$es %||% NA)) "--"
              else paste0(sub("^0", "", sprintf("%.2f", r$es)),
                          sprintf(" [%s, %s]", sub("^0", "", sprintf("%.2f", r$es_lo)), sub("^0", "", sprintf("%.2f", r$es_hi))),
                          ", ", r$es_size, if (!is.na(r$es_note %||% NA)) paste0(" (", r$es_note, ")") else "") }, ""),
            Method = t_d$method,
            check.names = FALSE, stringsAsFactors = FALSE)
          L <<- c(L, dance_md_table(rows)); blank()
        }
        if (!is.null(e_d) && nrow(e_d)) {
          cells <- unique(e_d$cell)
          er <- do.call(rbind, lapply(unique(e_d$outcome), function(q) {
            sub <- e_d[e_d$outcome == q, , drop = FALSE]
            vals <- vapply(cells, function(cl) {
              r <- sub[sub$cell == cl, , drop = FALSE]
              if (nrow(r)) dance_outcome_value_text(r[1, ], o$period, o$clock_origin, digits = 2) else "" }, "")
            # the note says what the number means on the original scale (log
            # runs) or that it lies where nothing was sampled
            nt <- sub[!is.na(sub$note) & nzchar(sub$note), , drop = FALSE]
            data.frame(Outcome = paste0(sub$label[1], if (any(sub$primary)) " (primary)" else ""),
                       t(stats::setNames(vals, cells)),
                       Note = paste(if (nrow(nt)) sprintf("%s: %s", nt$cell, nt$note) else character(0),
                                    collapse = "; "),
                       check.names = FALSE, stringsAsFactors = FALSE)
          }))
          if (all(!nzchar(er$Note))) er$Note <- NULL
          L <<- c(L, dance_md_table(er)); blank()
        }
      }
      add("Estimates are given with 95% intervals; acrophases as clock times of each harmonic's own ",
          "maximum, not of the fitted curve's peak. Over one common window the total trend change and ",
          "the average trend rate are one quantity in two units and share one test.")
      blank()
      td <- if (exists("harmonic_tau_diag", mode = "function"))
        tryCatch(harmonic_tau_diag(), error = function(e) NULL) else NULL
      if (!is.null(td) && isTRUE(td$ok)) {
        add("*Is tau identified?* ", paste(sprintf("%s: %s", td$rows$check, td$rows$value), collapse = "; "),
            ". Verdict: ", td$status, ". ", td$message)
        blank()
      }
      if (hm_mixed && exists("harmonic_traj_model_set", mode = "function")) {
        ms <- tryCatch(harmonic_traj_model_set(), error = function(e) NULL)
        if (!is.null(ms) && nrow(ms)) {
          add("*Model comparison (maximum likelihood).* Candidate space: ",
              paste(attr(ms, "candidates") %||% ms$model, collapse = "; "), ". ",
              attr(ms, "tau_note") %||% "", "; ", attr(ms, "residual_note") %||% "", ".")
          blank()
          L <<- c(L, dance_md_table(data.frame(
            Model = ifelse(ms$model == (attr(ms, "selected") %||% ""), paste0(ms$model, " (reported)"), ms$model),
            Structure = ms$structure, k = ms$k, AICc = dance_apa_num(ms$AICc, 2),
            `ΔAICc` = dance_apa_num(ms$dAICc, 2), `Akaike weight` = dance_apa_num(ms$weight, 3, bounded = TRUE),
            check.names = FALSE, stringsAsFactors = FALSE)))
          blank()
        }
      }
    }
    # Every pairwise table of the fitted approach -- the rows of the CSV the
    # tab and the Export tab download, so the three cannot disagree.
    pw_section <- function() {
      cpw <- if (exists("harmonic_pairwise_all", mode = "function"))
        tryCatch(harmonic_pairwise_all(), error = function(e) NULL) else NULL
      if (is.null(cpw) || !nrow(cpw)) return(invisible(NULL))
      two <- identical(cpw$approach[1], "two-stage")
      # A one-df contrast is reported as t (or z without a df), signed like the
      # difference; a joint test, and Watson-Williams for an acrophase, as F.
      test_txt <- function(i) {
        z <- cpw[i, ]
        if (!is.finite(z$statistic)) return("")
        Fs <- function() if (is.finite(z$df2))
          sprintf("*F*(%s, %s) = %s", format(z$df1), dance_apa_num(z$df2, 1), dance_apa_num(z$statistic, 2))
          else sprintf("χ²(%s) = %s", format(z$df1), dance_apa_num(z$statistic, 2))
        tz <- function(v) if (is.finite(z$df2))
          sprintf("*t*(%s) = %s", dance_apa_num(z$df2, 1), dance_apa_num(v, 2))
          else sprintf("*z* = %s", dance_apa_num(v, 2))
        if (two) return(if (grepl("^phase", z$quantity)) Fs() else tz(z$statistic))
        if (is.finite(z$df1) && z$df1 > 1) return(Fs())
        if (is.finite(z$df1) && z$df1 == 1)      # an F or chi-square on one df
          return(tz(sign(z$estimate %|% 1) * sqrt(max(0, z$statistic))))
        tz(z$statistic)                           # already a t or z
      }
      est_txt <- function(i) {
        z <- cpw[i, ]
        if (!is.finite(z$estimate)) return("joint test")
        paste0(dance_apa_num(z$estimate, 2),
               if (is.finite(z$ci_lo) && is.finite(z$ci_hi))
                 paste0(" [", dance_apa_num(z$ci_lo, 2), ", ", dance_apa_num(z$ci_hi, 2), "]") else "")
      }
      rows <- data.frame(
        Quantity = ifelse(duplicated(cpw$label), "", cpw$label),
        Comparison = cpw$comparison,
        `Difference [95% CI]` = vapply(seq_len(nrow(cpw)), est_txt, ""),
        Test = vapply(seq_len(nrow(cpw)), test_txt, ""),
        p = vapply(cpw$p, dance_apa_pval, ""),
        `p (adj.)` = vapply(cpw$p_adjusted, dance_apa_pval, ""),
        check.names = FALSE, stringsAsFactors = FALSE)
      add("**Pairwise comparisons.**"); blank()
      L <<- c(L, dance_md_table(rows)); blank()
      add("Each quantity's pairs are one family, adjusted with the ",
          switch(cpw$adjustment[1], holm = "Holm", bonferroni = "Bonferroni", none = "no"),
          " method", if (identical(cpw$adjustment[1], "none")) " (unadjusted)" else "",
          ". ",
          if (two) paste0("Differences are of the per-participant estimates: Welch *t* tests, ",
                          "and Watson-Williams *F* tests for an acrophase (difference in hours). ")
          else paste0("Differences are model-based contrasts between design cells, on the ",
                      "degrees of freedom of the design tests; a joint test compares several ",
                      "components at once and has no single difference. "),
          if (any(grepl(" / ", cpw$comparison, fixed = TRUE)))
            "A time constant is compared as a ratio, cell 1 over cell 2, tested on the log scale. " else "",
          "Comparisons are over the whole ",
          "design; comparisons within a level of another factor are on the comparison tab.")
      blank()
    }
    if (hm_mixed) {
      h(3, "Cosinor regression (mixed-effects)")
      ff <- hm$traj
      add("The model comprised ", ff$spec$n_participants, " participants, ",
          ff$spec$n_curves, " curves and ", ff$spec$n_obs, " observations in ",
          nrow(ff$spec$cells), " design cell", if (nrow(ff$spec$cells) == 1) "" else "s",
          ". Random structure: ", ff$re_label,
          if (isTRUE(ff$singular)) " (singular fit, retained)" else "", ".")
      r2 <- tryCatch(dance_traj_r2(ff), error = function(e) NULL)
      if (!is.null(r2))
        add(" Marginal *R*<sup>2</sup> = ", dance_apa_num(r2$marginal, 3, bounded = TRUE),
            " (fixed effects), conditional *R*<sup>2</sup> = ",
            dance_apa_num(r2$conditional, 3, bounded = TRUE),
            " (fixed and random effects; Nakagawa & Schielzeth, 2013, with ",
            "Johnson's 2014 random-slope extension).")
      ar <- ff$residual_ar
      if (!is.null(ar))
        add(" The residuals were autocorrelated within curves: \u03c6 = ",
            dance_apa_num(ar$phi, 2, bounded = TRUE), " per hour, 95% profile interval [",
            dance_apa_num(ar$ci[1], 2, bounded = TRUE), ", ",
            dance_apa_num(ar$ci[2], 2, bounded = TRUE), "]",
            if (!identical(ar$method %||% "REML", "REML")) " (at the estimated time constant)" else "",
            "; against independent residuals",
            if (!identical(ar$method %||% "REML", "REML")) " (with the time constant re-estimated)" else "",
            ", ",
            "\u03c7<sup>2</sup>(1) = ", dance_apa_num(ar$lrt$statistic, 2), ", ",
            dance_apa_p(ar$lrt$p), " (half the \u03c7<sup>2</sup>(1) tail, as \u03c6 = 0 lies ",
            "on the boundary)",
            if (!is.null(ar$comparison) && nrow(ar$comparison) == 2L) paste0(
              "; ", ar$comparison$likelihood[1], " AIC ", dance_apa_num(ar$comparison$AIC[1], 1),
              " with independent residuals and ", dance_apa_num(ar$comparison$AIC[2], 1),
              " with AR(1) residuals, both models on the same observations, fixed effects and ",
              "random structure") else "", ".")
      blank()
      ce <- tryCatch(dance_traj_cell_equations(ff), error = function(e) NULL)
      if (!is.null(ce)) {
        tb <- ce$table
        has_tr <- !identical(ff$spec$trend %|% "none", "none")
        rows <- data.frame(Cell = tb$cell, n = tb$n_participants,
                           Intercept = dance_apa_num(tb$intercept, 2),
                           check.names = FALSE, stringsAsFactors = FALSE)
        if (has_tr) {
          rows$`Midline level` <- dance_apa_num(tb$mesor, 2)
          rows$Change <- dance_apa_num(tb$change, 2)
        }
        for (k in seq_len(ce$n_harmonics)) {
          rows[[paste0("H", k, " amplitude")]] <- dance_apa_num(tb[[paste0("amplitude_", k)]], 2)
          rows[[paste0("H", k, " acrophase")]] <- vapply(tb[[paste0("acrophase_time_", k)]],
                                                          acro_txt, character(1), k = k)
        }
        L <- c(L, dance_md_table(rows)); blank()
        tw <- ce$window
        wc <- if (is.null(tw)) NULL else
          dance_window_clock(tw$t0, tw$t_max, ff$clock_origin %|% 0, ff$spec$period %|% 24)
        add("Cell values are the fixed effects of the one model. The midline is the ",
            "curve without its harmonics (intercept plus trend); the intercept is the ",
            "midline at ", dance_origin_phrase(hm),
            if (has_tr && !is.null(wc)) paste0(
              " (", dance_clock_label((ff$clock_origin %|% 0) + (ff$spec$t0 %|% 0), 24, show_day = FALSE),
              "); the time-averaged midline level is that midline averaged over the ",
              "recording (", wc$text, "), and the change is how far the trend moves ",
              "it over the same window") else "; without a trend it is the time-averaged midline level",
            ". Amplitudes and acrophases are read off each cell's (cosine, sine) ",
            "coefficients, and acrophases are clock times.",
            if (identical(ff$spec$trend, "exp_sat")) paste0(
              " The saturating trend's time constant was ",
              switch(ff$tau_mode %|% "fixed",
                profile = paste0("estimated for all cells by profile likelihood at ",
                                 dance_apa_num(ff$spec$tau, 1), " h (95% profile interval ",
                                 dance_apa_num(ff$tau_profile$ci[1], 1), " to ",
                                 dance_apa_num(ff$tau_profile$ci[2], 1), " h); the tests are ",
                                 "conditional on that value"),
                fixed_after_flat = paste0("not identified by these data (the profile ",
                                          "likelihood was flat), so it was held at ",
                                          dance_apa_num(ff$spec$tau, 1), " h"),
                paste0("held at ", dance_apa_num(ff$spec$tau, 1), " h")),
              ", and the model estimates its rise A per cell; the change is A times ",
              dance_apa_num(tw$end[[1]], 3), ", the share of A reached by the last ",
              "observation.") else "",
            " Participant-level values are conditional modes and are not compared here.")
        blank()
        # A, tau and A/tau per cell, from the nonlinear mixed model when it was fitted
        sf <- ff$sat
        if (identical(ff$spec$trend, "exp_sat") && isTRUE(sf$ok)) {
          st <- sf$table
          ci <- function(e, l, h, d = 2) paste0(dance_apa_num(e, d), " [", dance_apa_num(l, d),
                                                ", ", dance_apa_num(h, d), "]")
          add("**Saturating trend per cell.**"); blank()
          L <- c(L, dance_md_table(data.frame(
            Cell = st$cell,
            `A [95% CI]` = ci(st$A, st$A_lo, st$A_hi),
            `tau, h [95% CI]` = ci(st$tau, st$tau_lo, st$tau_hi, 1),
            `A/tau [95% CI]` = ci(st$init_slope, st$init_slope_lo, st$init_slope_hi, 3),
            check.names = FALSE, stringsAsFactors = FALSE))); blank()
          add("A (the rise the trend approaches), tau (its time constant) and A/tau (the ",
              "initial slope) were estimated in every cell by a nonlinear mixed-effects model ",
              "(nlme; Pinheiro & Bates, 2000), with tau on the log scale and intervals on ",
              sf$df, " degrees of freedom. Random structure: ", sf$re_label, ".",
              if (isTRUE(sf$lrt$ok)) paste0(
                " A model with one tau for all cells was compared against it by a ",
                "likelihood-ratio test: chi-square(", sf$lrt$df, ") = ",
                dance_apa_num(sf$lrt$statistic, 2), ", ", dance_apa_p(sf$lrt$p), ".")
              else "")
          for (f in dance_traj_sat_flags(sf)) add(" ", f)
          blank()
        }
      }
      # the omnibus tests the comparison tab computed, from its own cache: a
      # reactive, so this works inside the app and is skipped when the report is
      # generated outside a reactive context
      tests <- tryCatch(harmonic_traj_tests(), error = function(e) NULL)
      if (!is.null(tests)) {
        trow <- function(nm, r, label) {
          if (is.null(r) || !isTRUE(r$ok)) return(NULL)
          data.frame(Effect = label, Statistic = stat_txt(r), p = dance_apa_pval(r$p),
                     Method = r$method %|% "", check.names = FALSE, stringsAsFactors = FALSE)
        }
        ers <- do.call(rbind, c(
          lapply(names(tests$effects), function(nm)
            trow(nm, tests$effects[[nm]], paste0(nm, ": whole trajectory"))),
          lapply(names(tests$blocks), function(nm)
            trow(nm, tests$blocks[[nm]],
                 if (nm %in% DANCE_TRAJ_LEVEL_QUANTITIES)
                   paste0("Any cell difference in the ", dance_traj_block_label(nm))
                 else paste0("Any cell difference in the ",
                             tolower(dance_traj_block_label(nm)), " block")))))
        if (!is.null(ers) && nrow(ers)) {
          add("**Design effects.**"); blank()
          L <- c(L, dance_md_table(ers)); blank()
        }
      }
      q_section()
      pw_section()
      cal <- tryCatch(dance_traj_calibration(ff, input$harmonic_df_method %|% "kr", "full"),
                      error = function(e) NULL)
      add("*What these numbers do not establish.* The *p* values are approximate: ",
          "the denominator degrees of freedom are an approximation and the random ",
          "structure was chosen from the same data. ",
          if (!is.null(cal)) cal$calibration else "",
          " The period was fixed, so nothing here tests whether ", format(hm$period),
          " is the right period, and the cosinor family contains no competing ",
          "shape, so nothing here tests whether a sinusoid is the right form.")
    } else {
    h(3, "Cosinor regression (two-stage)")
    fits <- hm$individual_fits
    ok <- vapply(fits, function(f) isTRUE(f$success), logical(1))
    g1 <- function(nm) vapply(fits[ok], function(f) {
      v <- f[[nm]]; if (length(v)) as.numeric(v)[1] else NA_real_ }, numeric(1))
    add(sum(ok), " of ", length(fits), " series were fitted successfully.")
    if (sum(ok) > 0) {
      ip <- hm$individual_params
      has_tr <- !identical(hm$trend_type %|% "none", "none")
      add(if (has_tr) " Intercept " else " Intercept (= time-averaged midline level, no trend) ",
          dance_apa_M(g1("mesor")),
          if (has_tr && !is.null(ip$mesor_adj))
            paste0("; time-averaged midline level ", dance_apa_M(ip$mesor_adj)) else "",
          if (has_tr && !is.null(ip$trend_change))
            paste0("; non-periodic change over the recording ", dance_apa_M(ip$trend_change)) else "",
          "; amplitude ", dance_apa_M(g1("amplitudes")), "; acrophase ",
          dance_apa_M(g1("acrophases_time")), " h.")
      pv <- g1("p_value"); nsig <- sum(is.finite(pv) & pv < .05)
      add(" A detectable rhythm (zero-amplitude *F* test, alpha = .05) was ",
          "present in ", nsig, " of ", sum(ok), " series (",
          dance_apa_num(100 * nsig / sum(ok), 1), "%). Model fit was ",
          "*R*<sup>2</sup> ", dance_apa_M(g1("r_squared"), 3, bounded = TRUE), ".")
    }

    # ---- the joint confidence regions the app already computes --------------
    # AUDIT (P12.2): dance_bingham_ci() builds the error ellipse for every
    # subject and the report never printed it. An amplitude without an interval
    # and an acrophase without one are not publication-grade, and the
    # "identified" count is the honest way to say how often the ellipse
    # contained the origin -- i.e. how often the phase is not estimable at all.
    bs <- hm$bingham_summary
    if (!is.null(bs) && length(bs) >= 1 && !is.null(bs[[1]])) {
      b1 <- bs[[1]]
      add(" Joint 95% confidence regions (first harmonic) had a median ",
          "half-width of ", dance_apa_num(b1$median_amp_halfwidth, 3),
          " for the amplitude",
          if (is.finite(b1$median_acro_halfwidth_h %|% NA_real_))
            paste0(" and ", dance_apa_num(b1$median_acro_halfwidth_h, 2),
                   " h for the acrophase") else "",
          ". The acrophase was identified at the 95% level in ",
          b1$n_identified, " of ", b1$n, " series",
          if (b1$n_identified < b1$n)
            "; in the remainder the confidence ellipse contained the origin, so no phase is estimable at that level"
          else "", ".")
    }
    blank()

    # ---- model selection ------------------------------------------------------
    ms <- hm$model_selection
    if (!is.null(ms) && nrow(ms) > 0) {
      sel <- attr(ms, "selected")
      add("**Model selection.**")
      blank()
      mrows <- data.frame(
        Model    = ifelse(!is.null(sel) & ms$model == sel,
                          paste0(ms$model, " (reported)"), ms$model),
        AICc     = dance_apa_num(ms$AICc, 2),
        `ΔAICc`  = dance_apa_num(ms$dAICc, 2),
        `Akaike weight` = dance_apa_num(ms$weight, 3, bounded = TRUE),
        check.names = FALSE, stringsAsFactors = FALSE)
      L <- c(L, dance_md_table(mrows)); blank()
      best <- ms$model[which.min(ms$dAICc)]
      if (!is.null(sel) && !identical(sel, best)) {
        d <- ms$dAICc[ms$model == sel]
        add("The specification reported above (", sel, ") is not the ",
            "best-supported candidate: ", best, " has the lowest AICc, and the ",
            "reported model is ", dance_apa_num(d, 2), " AICc units behind it ",
            "with an Akaike weight of ",
            dance_apa_num(ms$weight[ms$model == sel], 3, bounded = TRUE),
            ". Say why it was preferred, or report the better-supported one.")
      } else {
        add("The specification reported above has the lowest AICc in this set.")
      }
      blank()
      add("*What these numbers do not establish.* Akaike weights are ",
          "conditional on the candidate set: they redistribute over whatever ",
          "was fitted, so a weight of .90 means \"best of these\", not ",
          "\"probably correct\". The set here contains no model outside the ",
          "cosinor family, so nothing in this table tests whether a sinusoid ",
          "is the right shape for these data. And the parameters, intervals ",
          "and *p*-values reported elsewhere in this document were computed on ",
          "a specification chosen from these same data; they are not adjusted ",
          "for that selection and are anticonservative to the extent that the ",
          "choice was data-driven.")
      blank()
    }

    # ---- per-group description ----------------------------------------------
    gf <- hm$group_fits
    if (!is.null(hm$group_var_name) && !is.null(gf) && length(gf) >= 1) {
      gf <- gf[!vapply(gf, function(g) isTRUE(g$is_unassigned), logical(1))]
    }
    if (!is.null(hm$group_var_name) && length(gf) >= 1) {
      add("**By ", hm$group_var_name, ".**")
      blank()
      gtr <- !identical(hm$trend_type %|% "none", "none")
      grows <- do.call(rbind, lapply(names(gf), function(nm) {
        g <- gf[[nm]]
        data.frame(
          Group      = nm,
          `n`        = g$n %|% NA,
          `Intercept` = dance_apa_num(g$intercept %|% NA_real_, 2),
          `Midline level` = dance_apa_num(g$rhythm_adjusted_mean %|% g$intercept %|% NA_real_, 2),
          `Change`   = if (gtr) dance_apa_num(g$trend_change %|% NA_real_, 2) else "",
          `Amplitude`= paste0(dance_apa_num(g$mean_amplitude %|% NA_real_, 2), " (",
                              dance_apa_num(g$sd_amplitude %|% NA_real_, 2), ")"),
          `Acrophase (h)` = dance_apa_num(g$mean_acrophase_time %|% NA_real_, 2),
          check.names = FALSE, stringsAsFactors = FALSE)
      }))
      if (!gtr) grows$Change <- NULL
      if (!gtr) grows$`Midline level` <- NULL
      L <- c(L, dance_md_table(grows)); blank()
      add(if (gtr) paste0("Intercept is the midline at ", dance_origin_phrase(hm), "; the time-averaged midline level is the ",
                          "mean of the participants' midlines averaged over the recording ",
                          "(the rhythm-adjusted mean); Change is the mean non-periodic ",
                          "change from the first to the last observation. ")
          else "Without a trend the intercept is the time-averaged midline level. ",
          "Amplitude is given as *M* (*SD*) ",
          "of the per-participant estimates. Acrophase is a group mean of a ",
          "circular quantity and is reported for description only; the test ",
          "below is the inferential statement.")
      blank()
    }

    # ---- group comparison: the same tests the comparison tab shows ----------
    gv <- hm$group_var_name
    gvals <- if (!is.null(gv)) values$covariates[[gv]] else NULL
    ts_df <- if (!is.null(gvals)) tryCatch(dance_ts_frame(hm, gvals), error = function(e) NULL) else NULL
    ts_comp <- NULL
    if (!is.null(ts_df) && nlevels(ts_df$group) >= 2) {
      add("**Group differences (", gv, ").**"); blank()
      mv <- tryCatch(dance_ts_manova(ts_df, dance_ts_coef_cols(hm)), error = function(e) NULL)
      ts_comp <- tryCatch(dance_ts_components(ts_df, hm), error = function(e) NULL)
      trow <- function(label, r) {
        if (is.null(r) || !isTRUE(r$ok)) return(NULL)
        data.frame(Test = label, Statistic = stat_txt(r), p = dance_apa_pval(r$p),
                   Method = r$method %|% "", check.names = FALSE, stringsAsFactors = FALSE)
      }
      rows <- do.call(rbind, c(list(trow("Complete coefficient vector", mv)),
                               lapply(ts_comp, function(r) trow(r$label, r))))
      if (!is.null(rows) && nrow(rows)) { L <- c(L, dance_md_table(rows)); blank() }
      notes <- Filter(function(r) isTRUE(r$ok) && !is.null(r$note), ts_comp)
      for (r in notes) add("*Note.* ", r$label, ": ", r$note, " ")
      if (length(notes)) blank()
      add("Group comparisons are on the per-participant point estimates, each ",
          "treated as exact. The Watson-Williams test assumes von Mises ",
          "distributions with a common, sufficiently high concentration; it is ",
          "unreliable when the phases are widely dispersed.")
      blank()
      q_section()
      pw_section()
    }

    add("*What these numbers do not establish.* Acrophase is a **circular** ",
        "quantity. The mean quoted above is arithmetic and is interpretable ",
        "only when the acrophases do not straddle the period boundary; use the ",
        "circular summary on the polar-plot tab for a directional mean and its ",
        "concentration.")
    if (!is.null(ts_comp)) {
      # Bingham's own caveat, checked rather than merely recited: an amplitude
      # difference is uninterpretable when the acrophases differ, and the
      # population-mean cosinor says so per harmonic.
      amp_rows <- Filter(function(r) identical(r$kind, "amplitude") && isTRUE(r$ok), ts_comp)
      for (r in amp_rows)
        add(" Bingham et al. (1982) note that a difference in amplitude cannot be ",
            "interpreted when the groups also differ in acrophase, because the ",
            "amplitude is then estimated about different phases: ",
            if (!is.null(r$note))
              paste0("for harmonic ", r$harmonic, " the amplitude comparison should NOT be read as a difference in rhythm strength (", r$note, ").")
            else paste0("for harmonic ", r$harmonic, " the acrophase test had power and was not significant, so the caution does not apply."))
    }
    }
  }

  if (!is.null(mx) && isTRUE(mx$ok)) {
    any_result <- TRUE
    h(3, if (identical(mx$kind, "permutation")) "Mixed functional ANOVA (permutation)"
         else "Mixed functional model")
    b <- mx$balance
    add("The design had ", b$n_subjects, " participants",
        if (b$n_partial > 0)
          paste0(", of whom ", b$n_partial, " did not contribute every level of ",
                 mx$within_name)
        else ", each contributing every level of the within-participant factor",
        ", giving ", mx$n_obs, " observations.")
    blank()

    if (identical(mx$kind, "permutation")) {
      lab <- c(within = "Within-participant", between = "Between-participant",
               interaction = "Interaction")
      rows <- do.call(rbind, lapply(names(lab), function(nm) {
        r <- mx[[nm]]; if (is.null(r)) return(NULL)
        data.frame(Effect = lab[[nm]],
                   `Global p` = dance_apa_pval(r$global_p),
                   `Points flagged` = sprintf("%d of %d", r$n_significant, length(r$p_values)),
                   `Smallest pointwise p adj` = dance_apa_pval(min(r$p_adjusted, na.rm = TRUE)),
                   check.names = FALSE, stringsAsFactors = FALSE)
      }))
      L <- c(L, dance_md_table(rows)); blank()
      if (isTRUE(mx$any_missing))
        add("Some participants were missing observations at some time points; a ",
            "participant contributes at a time point only where every condition ",
            "is observed there, which keeps the relabelling a symmetry.")
      blank()
      add("*What these numbers do not establish.* The pointwise procedure ",
          "answers *where* the effects appear, not whether they are present ",
          "overall; the global column is the *whether*. The adjustment controls ",
          "the expected proportion of false positives among the flagged points, ",
          "not the familywise error. No permutation *p* can fall below ",
          dance_apa_num(mx$p_floor, 4, bounded = TRUE),
          ", so identical values are the resolution of this run, not a tie.")
      # P20/R5: the per-effect status, in the Results section as well as Methods.
      for (nm in c("within", "between", "interaction")) {
        r <- mx[[nm]]
        if (is.null(r) || is.null(r$calibration)) next
        blank()
        add("*", lab[[nm]], ".* ", r$calibration$message)
      }
    } else if (identical(mx$kind, "fanova") || identical(mx$kind, "model")) {
      if (!is.null(mx$s_table)) {
        st <- mx$s_table
        rows <- data.frame(
          Term = rownames(st),
          `edf` = dance_apa_num(st[["edf"]], 2),
          `F`   = dance_apa_num(st[["F"]], 2),
          `p`   = vapply(st[["p-value"]], dance_apa_pval, character(1)),
          check.names = FALSE, stringsAsFactors = FALSE)
        L <- c(L, dance_md_table(rows)); blank()
      }
      if (is.finite(mx$aic_delta))
        # P18.5: a maximum-likelihood comparison, reported as weight of evidence
        # rather than as a decision at a threshold.
        add("A ", mx$aic_basis %|% "ML", "-based comparison favoured the model ",
            "allowing each cell its own temporal shape by ",
            dance_apa_num(abs(mx$aic_delta), 1), " AIC units (",
            dance_apa_num(mx$aic_full, 1), " with the interaction, ",
            dance_apa_num(mx$aic_additive, 1), " without)",
            if (mx$aic_delta <= 2 && mx$aic_delta >= -2)
              ", which is too small a difference to separate them"
            else if (mx$aic_delta < -2)
              " -- read the other way: the additive model is the better-supported one"
            else "",
            ". This is model-comparison evidence, not a hypothesis test, and no ",
            "*p* value follows from it.")
      if (is.finite(mx$dev_expl %|% NA_real_))
        add(" The model accounted for ", dance_apa_num(100 * mx$dev_expl, 1),
            "% of the deviance.")
      blank()
      add("*What these numbers do not establish.* A smooth term's *p* value ",
          "tests whether THAT cell's curve is flat, not whether two cells ",
          "differ; the AIC comparison is what addresses the interaction. The ",
          "participant term is a random functional effect, so the fitted cell ",
          "curves are population curves and describe no individual. And the ",
          "*p* values are approximate, for the reason given in the Methods.")
    } else {
      cl <- mx$cells
      rows <- data.frame(
        Cell = paste(cl$within, cl$between, sep = " x "),
        `Midline level` = dance_apa_num(cl$mesor, 2),
        Amplitude = dance_apa_num(cl[["amplitude_1"]], 2),
        `Acrophase` = dance_apa_num(cl[["acrophase_1"]], 2),
        check.names = FALSE, stringsAsFactors = FALSE)
      L <- c(L, dance_md_table(rows)); blank()
      add("Acrophase is in time units from the start of the observation window.")
      blank()
      if (!is.null(mx$tests)) {
        trows <- data.frame(
          Test = mx$tests$term,
          `chi-square` = dance_apa_num(mx$tests$chisq, 2),
          df = mx$tests$df,
          p = vapply(mx$tests$p, dance_apa_pval, character(1)),
          check.names = FALSE, stringsAsFactors = FALSE)
        L <- c(L, dance_md_table(trows)); blank()
      }
      add("*What these numbers do not establish.* No interval is quoted for ",
          "amplitude or acrophase: amplitude is a norm and acrophase an angle, ",
          "both nonlinear in the coefficients, and a delta-method interval on ",
          "a phase near the period boundary misleads. The tests above are on ",
          "the coefficient pair, which is what the model tests exactly. The ",
          "period was fixed rather than estimated, so every rhythm parameter ",
          "here is conditional on that choice.",
          if (isTRUE(mx$singular))
            " The random-effects fit was SINGULAR: a variance component is estimated at zero, so the random structure is not supported by this sample."
          else "",
          if (!isTRUE(mx$random_rhythm))
            " Only a random intercept was fitted; the full random rhythm did not converge, so between-participant variation in the rhythm itself is not modelled."
          else "")
    }
    blank()
  }

  if (!is.null(rg) && !is.null(rg$beta.hat)) {
    any_result <- TRUE
    h(3, "Function-on-scalar regression")
    bh <- rg$beta.hat
    if (identical(rg$inference, "analytic-t-fdr")) {
      rows <- do.call(rbind, lapply(seq_len(nrow(bh)), function(i) {
        pp <- rg$beta.p[i, ]
        data.frame(Coefficient = rownames(bh)[i],
                   `β range` = dance_apa_range(bh[i, ], 3),
                   `Points p adj < .05` = sprintf("%d of %d",
                                                  sum(pp < .05, na.rm = TRUE), length(pp)),
                   `Min p adj` = dance_apa_pval(min(pp, na.rm = TRUE)),
                   check.names = FALSE, stringsAsFactors = FALSE)
      }))
      L <- c(L, dance_md_table(rows)); blank()
      add("Each coefficient curve is summarised by the range of the estimate ",
          "over the interval and the number of time points at which the ",
          "FDR-adjusted *p* fell below .05.")
    } else {
      add("Coefficient curves were obtained as prediction contrasts from the ",
          "fitted generalised additive model; no pointwise inference on those ",
          "curves is available.")
    }
    if (!is.null(rg$r2_t))
      add(" Pointwise *R*<sup>2</sup> averaged ",
          dance_apa_num(mean(rg$r2_t, na.rm = TRUE), 3, bounded = TRUE),
          " (range ", dance_apa_range(rg$r2_t, 3, TRUE), ").")
    blank()
    # AUDIT (P13.2). This caveat was printed unconditionally, and it describes
    # the POINTWISE OLS fit: "each time point was fitted separately", "the
    # pointwise intervals are not simultaneous bands". Under the GAM branch both
    # halves are false -- the whole point of that branch is a penalised spline in
    # time, so the curves are not fitted independently, and the sentence above it
    # has just said that NO pointwise inference is available, so there are no
    # intervals for it to be talking about. A caveat that describes a different
    # estimator is not a small stylistic problem: it tells a reader their
    # coefficient curves are unsmoothed when they are penalised, and warns them
    # about the coverage of bands that do not exist.
    if (identical(rg$inference, "analytic-t-fdr")) {
      add("*What these numbers do not establish.* Each time point was fitted ",
          "separately, so the coefficient curves carry no smoothness constraint ",
          "and the pointwise intervals are not simultaneous bands: the ",
          "probability that the whole curve lies inside them is lower than the ",
          "nominal level at any single point. The false-discovery-rate ",
          "adjustment controls the expected proportion of false positives among ",
          "the flagged time points, not the familywise error.")
    } else {
      add("*What these numbers do not establish.* The coefficient curves are ",
          "prediction contrasts read off the fitted model, not estimated ",
          "parameters with a sampling distribution attached: no standard error ",
          "is propagated through them, so nothing in this subsection is a test ",
          "of where a predictor matters, and the curves should not be read as ",
          "if they carried confidence bands. The smoothness you see is imposed ",
          "by the penalty and its amount was chosen by REML from these same ",
          "data. For term-level inference use the model summary, whose ",
          "*p*-values are approximate because the smoothing parameters were ",
          "estimated rather than fixed.")
    }
  }

  if (!is.null(cl)) {
    any_result <- TRUE
    h(3, "Functional clustering")
    add("The ", cl$k, "-cluster solution had sizes ",
        paste(cl$cluster_sizes, collapse = ", "), ", accounting for ",
        dance_apa_num(100 * (cl$r_squared %|% NA), 1),
        "% of the total sum of squares.")
    if (is.finite(cl$silhouette_width %|% NA))
      add(" The average silhouette width was ",
          dance_apa_num(cl$silhouette_width, 3, bounded = TRUE),
          if (is.finite(cl$ch_index %|% NA))
            paste0(" and the Calinski-Harabasz index ",
                   dance_apa_num(cl$ch_index, 1)) else "", ".")
    blank()
    add("*What these numbers do not establish.* k-means partitions any data ",
        "set, including one with no cluster structure at all. Silhouette width ",
        "and the Calinski-Harabasz index describe the partition obtained; ",
        "neither tests whether clusters exist.")
  }

  if (!is.null(wr) && !is.null(wr$fit_statistics)) {
    any_result <- TRUE
    st <- wr$fit_statistics$summary
    h(3, "Registration diagnostics")
    g <- st$dispersion_reduction
    add("Registration reduced between-curve dispersion by ",
        if (!is.finite(g %|% NA)) "an unreported amount"
        else paste0(dance_apa_num(100 * g, 1), "%"),
        " (*V*<sub>pre</sub> = ", dance_apa_num(st$total_dispersion_pre, 3),
        ", *V*<sub>post</sub> = ", dance_apa_num(st$total_dispersion_post, 3),
        "). The time axis moved by ",
        dance_apa_num(st$mean_phase_displacement, 4),
        " of the interval on average.")
    if (is.finite(g %|% NA) && g > 0.15 &&
        is.finite(st$mean_phase_displacement %|% NA) &&
        st$mean_phase_displacement < 0.02)
      add(" **Caution.** A large reduction obtained from a near-identity warp ",
          "usually means the criterion absorbed *amplitude* differences rather ",
          "than aligning phase &mdash; near a peak, a small move in time changes ",
          "the value a great deal. Inspect the registered curves before ",
          "reporting this as evidence of phase variation.")
    ap <- tryCatch(dance_amp_phase(values$fd_obj, wr), error = function(e) NULL)
    if (isTRUE(ap$ok))
      add(" In the amplitude/phase decomposition (Kneip & Ramsay, 2008), the ",
          "registration attributed ", dance_apa_num(100 * ap$RSQR, 1),
          "% of the variation to phase (MS<sub>amplitude</sub> = ",
          dance_apa_num(ap$MS.amp, 3), ", MS<sub>phase</sub> = ",
          dance_apa_num(ap$MS.pha, 3), ", *C* = ", dance_apa_num(ap$C, 3), ").")
    g_lab <- values$group_labels
    if (!is.null(g_lab) && !is.null(values$fd_obj) && length(g_lab) == ncol(values$fd_obj$coefs)) {
      ax <- dance_smoothing_axis(input, values)
      unit <- if (isTRUE(ax$using_real_time)) "h" else "time steps"
      ids <- values$subject_ids %||% rownames(values$data)
      if (length(ids) != length(g_lab)) ids <- seq_along(g_lab)
      we <- dance_warp_estimates(wr, as.character(ids), span = diff(ax$t_rng), unit = unit)
      gt <- dance_warp_group_test(we$estimate, g_lab, circular = isTRUE(attr(we, "circular")),
                                  cycle = attr(we, "span"))
      if (isTRUE(gt$ok)) {
        add(" By group, the ", attr(we, "label"), " averaged ",
            paste(sprintf("%s for %s (*SD* = %s, *n* = %d)", dance_apa_num(gt$groups$mean, 2),
                          gt$groups$group, dance_apa_num(gt$groups$sd, 2), gt$groups$n),
                  collapse = "; "), ". ")
        tt <- gt$tests
        add(paste(sprintf("%s, %s(%s) = %s, %s%s", tt$test,
                          ifelse(grepl("Kruskal", tt$test), "*H*", "*F*"), tt$df,
                          dance_apa_num(tt$statistic, 2),
                          vapply(tt$p, dance_apa_p, character(1)),
                          vapply(seq_len(nrow(tt)), function(i) if (is.finite(tt$es[i]))
                            paste0(", ", dance_es_text(tt$es[i], tt$es_lo[i], tt$es_hi[i], tt$es_type[i], tt$es_size[i]))
                            else "", "")),
                  collapse = "; "), ".")
        if (any(is.finite(tt$es))) add(" ", dance_es_rules_note(c("eta2", "epsilon2")))
      }
    }
    blank()
    add("*What these numbers do not establish.* The dispersion reduction is **not** an ",
        "amplitude/phase variance decomposition: *V*<sub>pre</sub> and ",
        "*V*<sub>post</sub> are two dispersions of the same curves, before and ",
        "after registration, and are not orthogonal components of a total. No ",
        "information criterion is reported, because no probability model for ",
        "the observed curves under a candidate registration is specified and ",
        "there is therefore no likelihood to penalise. Do not report the ",
        "reduction as \"variance explained by phase\".")
  }

  if (isTRUE(sm$ok)) {
    any_result <- TRUE
    h(3, "Timing between participants")
    u <- sm$unit %||% "h"
    add("In the shape-invariant model, participants' time shifts had a standard ",
        "deviation of ", dance_apa_num(sm$sd_shift, 2), " ", u,
        if (all(is.finite(sm$sd_shift_ci)))
          paste0(" (95% CI [", dance_apa_num(sm$sd_shift_ci[1], 2), ", ",
                 dance_apa_num(sm$sd_shift_ci[2], 2), "])") else "",
        "; against a model without shifts, &chi;<sup>2</sup>(1) = ",
        dance_apa_num(sm$lrt$statistic, 2), ", ", dance_apa_p(sm$lrt$p),
        " (AIC ", dance_apa_num(sm$AIC[["with_shift"]], 1), " vs. ",
        dance_apa_num(sm$AIC[["without_shift"]], 1), "; BIC ",
        dance_apa_num(sm$BIC[["with_shift"]], 1), " vs. ",
        dance_apa_num(sm$BIC[["without_shift"]], 1), ").")
    blank()
  }

  dl <- values$dlmo_results
  if (isTRUE(dl$ok)) {
    any_result <- TRUE
    h(3, "Dim-light melatonin onset")
    for (ln in dance_dlmo_apa(dl)) add(ln)
    add("*What these numbers do not establish.* A DLMO is defined by the threshold ",
        "and method: onsets from different thresholds or methods are not ",
        "interchangeable, and a profile with no determined onset is missing, not ",
        "early or late, so the means describe the determined profiles only.")
    blank()
  }

  fm <- values$fmer_fit
  if (isTRUE(fm$ok) && !is.null(values$fmer_settings)) {
    any_result <- TRUE
    st <- values$fmer_settings
    h(3, if (!is.null(fm$hybrid) || !is.null(fm$two_stage)) "Hybrid parametric-functional regression" else "Functional mixed-effects regression")
    o <- fm$outputs
    o$contrasts <- lapply(values$fmer_contrasts %||% list(), function(cn) dance_fmer_contrast(fm, cn$A, cn$B, cn$label))
    rep <- dance_fmer_report(fm, o, "integrated", st$outcome, st$units,
                             items = if (isTRUE(values$fmer_items$ok)) values$fmer_items,
                             cv = if (isTRUE(values$fmer_cv$ok)) values$fmer_cv)
    for (ln in sub("^## ", "#### ", rep)) add(ln)
    add("*What these numbers do not establish.* Coefficient functions are conditional associations, ",
        "not effects of an intervention; random-effect variances describe the model's covariance ",
        "structure, not mechanisms; and regions where a band includes zero are not evidence of equivalence.")
    blank()
  }

  if (!any_result) {
    add("No analysis had been run when this report was generated. Run an ",
        "analysis and regenerate it.")
  }

  # ------------------------------------------- publication-ready text (cosinor)
  # Statistical Analysis, Results and Table 1 in APA style, from the same
  # outcome and pairwise tables as the sections above (server/08p_helpers_pubtext.R)
  # local(): none of its names (o, info, ...) may rebind the report's own
  pub <- tryCatch(local({
    hm <- values$harmonic_model
    if (is.null(hm) || !exists("harmonic_outcomes", mode = "function")) NULL else {
      o <- harmonic_outcomes()
      if (!isTRUE(o$ok)) NULL else {
        mixed <- identical(hm$approach %|% "two_stage", "mixed") && isTRUE(hm$traj$ok)
        ff <- hm$traj
        pub_pw <- tryCatch(harmonic_pairwise_all(), error = function(e) NULL)
        Y <- hm$Y; tv <- hm$time_vec; co <- dance_clock_origin(hm); P <- hm$period %|% 24
        wc <- dance_window_clock(min(tv, na.rm = TRUE), max(tv, na.rm = TRUE), co, P)
        win <- sub(" (+1d)", " the following day", sprintf("a %s-hour period (%s–%s)",
                   format(round(max(tv) - min(tv), 2)), wc$start, wc$end), fixed = TRUE)
        cells <- unique(o$estimates$cell)
        # participants per group (curves per design cell)
        gn <- if (mixed) {
          dd <- ff$spec$data; dts <- ff$spec$design_terms
          key <- if (length(dts)) do.call(paste, c(lapply(dts, function(f) as.character(dd[[f]])), list(sep = " x ")))
                 else rep(cells[1], nrow(dd))
          cv <- if ("curve" %in% names(dd)) "curve" else "subject"
          vapply(cells, function(cl) length(unique(dd[[cv]][key == cl])), integer(1))
        } else {
          tsx <- tryCatch(harmonic_ts(), error = function(e) NULL)
          if (!is.null(tsx$df)) vapply(cells, function(cl) sum(as.character(tsx$df$group) == cl), integer(1)) else NULL
        }
        re_terms <- if (mixed) {
          tm <- trimws(strsplit(gsub("\\|.*$", "", gsub("^\\(|\\)$", "", strsplit(ff$re_formula, ")\\s*\\+\\s*\\(")[[1]][1])), "\\+")[[1]])
          lab <- unique(ifelse(tm == "1", "intercept", ifelse(grepl("^trend", tm), "trend",
                        ifelse(grepl("^[cs][0-9]+$", tm), "harmonic components", tm))))
          lab
        } else NULL
        r2 <- if (mixed) tryCatch(dance_traj_r2(ff), error = function(e) NULL) else NULL
        prm <- hm$individual_params
        tsp <- hm$tau_spec %|% list()
        info <- list(
          approach = if (mixed) "mixed" else "two_stage",
          factor = paste(hm$group_var_name %|% (ff$spec$design_terms %|% "group"), collapse = " x "),
          role = if (mixed && length(ff$spec$within_terms %|% character(0))) "within-subjects" else "between-subjects",
          n_part = if (mixed) ff$spec$n_participants else nrow(Y), n_obs = sum(is.finite(Y)), n_time = length(tv),
          n_missing = sum(!is.finite(Y)), window = win, period = P, K = as.integer(hm$n_harmonics %|% 1L),
          window_short = sprintf("%s h, %s\u2013%s", format(round(max(tv) - min(tv), 2)), wc$start, wc$end),
          tau = if (mixed) ff$spec$tau else tsp$value,
          tau_mode = if (mixed) (if (isTRUE(ff$sat$ok)) "per_cell" else if (isTRUE(ff$tau_estimated)) "estimate" else "fixed")
                     else (if (identical(tsp$mode, "fixed")) "fixed" else "estimate"),
          re_terms = re_terms, re_uncorrelated = mixed && grepl("||", ff$re_formula, fixed = TRUE),
          residuals = if (mixed && isTRUE(ff$phi > 0)) "car1" else "independent", phi = if (mixed) ff$phi else NA,
          df_method = if (identical(input$harmonic_df_method %|% "kr", "satterthwaite")) "Satterthwaite" else "Kenward–Roger",
          r2_marginal = r2$marginal %|% NA, r2_conditional = r2$conditional %|% NA,
          r2_ts = if (!mixed && !is.null(prm$r_squared)) c(mean(prm$r_squared, na.rm = TRUE),
                    range(prm$r_squared, na.rm = TRUE)) else NULL,
          group_n = gn, log_scale = dance_scale_is_log(hm$scale %|% list()),
          origin_text = if (identical(dance_origin_phrase(hm), "the time origin"))
            sprintf("Time was measured from a time origin at %s, %s h before the first observation, so that the intercept and the trend were anchored there (an extrapolation over the interval without data).",
                    dance_clock_label(co, 24, show_day = FALSE), format(signif(hm$origin_lead, 3))) else NULL,
          origin_clock = dance_clock_label(co, 24, show_day = FALSE),
          versions = c(R = as.character(getRversion()), lme4 = pkg("lme4"), lmerTest = pkg("lmerTest")))
        dance_pub_cosinor(o, pub_pw, info)
      }
    }
  }), error = function(e) NULL)
  if (length(pub)) {
    h(2, "Publication-ready text: cosinor regression")
    add("*Written from the results above, in APA style, for adaptation into a manuscript. Every number is ",
        "taken from the tables of this report; the wording is chosen by rule (a test is called significant ",
        "at p < .05). Read it against your results, and edit the interpretation, before use.*")
    blank()
    L <- c(L, pub)
    blank()
  }

  # -------------------------------------------------------- reproducibility --
  h(2, "Reproducibility")
  pkgs <- c("shiny", "fda", "mgcv", "minpack.lm", "cluster", "fda.usc",
            "rmfanova", "plotly", "ggplot2", "dplyr", "DT", "readxl", "dlmoR")
  rows <- do.call(rbind, c(
    list(data.frame(Package = "R", Version = as.character(getRversion()),
                    stringsAsFactors = FALSE)),
    lapply(pkgs, function(p) {
      v <- pkg(p)
      if (is.na(v)) NULL else data.frame(Package = p, Version = v,
                                         stringsAsFactors = FALSE) })))
  L <- c(L, dance_md_table(rows, c("l", "r"))); blank()
  add("The **Download Analysis Code (R)** button on this tab writes a script ",
      "that reproduces every estimate above in a plain R session. It carries ",
      "the app's own estimators verbatim rather than a re-implementation, and ",
      "records these versions so a later run reports any that have changed.")
  blank()
  add("This project is **not** environment-pinned until `renv.lock` has been ",
      "generated on the analysis machine (`Rscript tools/renv_bootstrap.R`).")
  blank()
  add("---")
  blank()
  add("*Prepared with DANCE. Check every number against the app before ",
      "submission: this report is an aid to writing, not a substitute for ",
      "reading your own results.*")

  L
}


# ==============================================================================
# dance_apa_html(md_lines, title) -- a standalone HTML rendering
# ==============================================================================
# Deliberately small: headings, bold/italic, tables, blockquotes, rules,
# paragraphs. It exists so the report can be opened, read and printed to PDF
# without pandoc or rmarkdown, neither of which this app depends on. The APA
# table rules (top, below the header, bottom; no vertical lines) are in the
# stylesheet, so the printed output is close to journal style.
dance_apa_html <- function(md_lines, title = "Analysis report") {
  # Report text contains user-supplied strings: column names, factor levels, the
  # title. Escape BOTH angle brackets unconditionally, then restore only the
  # exact tag forms the report itself writes. An allow-list applied by NOT
  # escaping (the earlier approach) leaves ">" through and depends on the
  # negative lookahead being exhaustive; escaping first and restoring a fixed
  # literal set cannot be widened by anything in the input.
  keep <- c("sub", "sup", "strong", "em", "b", "i")
  esc <- function(x) {
    x <- gsub("&(?!(amp|lt|gt|mdash|nbsp);)", "&amp;", x, perl = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    for (t in keep) {
      x <- gsub(paste0("&lt;", t, "&gt;"),  paste0("<", t, ">"),  x, fixed = TRUE)
      x <- gsub(paste0("&lt;/", t, "&gt;"), paste0("</", t, ">"), x, fixed = TRUE)
    }
    gsub("&lt;br&gt;", "<br>", x, fixed = TRUE)
  }
  # A literal asterisk is written "\\*" in the Markdown (a column name or a
  # DANCE). Leaving it in place while the italic pass runs makes the emphasis
  # regex mis-pair its delimiters, so the title rendered as "F\\CK ... 19:26.*".
  # Park it out of the way first and restore it last.
  inline <- function(x) {
    x <- gsub("\\\\\\*", "\u0001", x)                     # literal * -> sentinel
    x <- gsub("\\*\\*(.+?)\\*\\*", "<strong>\\1</strong>", x)
    x <- gsub("\\*([^*]+?)\\*", "<em>\\1</em>", x)
    x <- gsub("`([^`]+)`", "<code>\\1</code>", x)
    gsub("\u0001", "*", x)                                # sentinel -> literal *
  }
  cells <- function(r) trimws(strsplit(gsub("^\\||\\|$", "", r), "\\|")[[1]])

  out <- character(0); i <- 1L; n <- length(md_lines)
  while (i <= n) {
    ln <- md_lines[i]
    if (!nzchar(trimws(ln))) { i <- i + 1L; next }
    if (grepl("^#{1,6} ", ln)) {
      lev <- nchar(sub("^(#+).*$", "\\1", ln))
      out <- c(out, sprintf("<h%d>%s</h%d>", lev,
                            inline(esc(sub("^#+ ", "", ln))), lev))
      i <- i + 1L; next
    }
    if (grepl("^-{3,}$", trimws(ln))) { out <- c(out, "<hr>"); i <- i + 1L; next }
    if (grepl("^> ", ln)) {
      blk <- character(0)
      while (i <= n && grepl("^> ", md_lines[i])) {
        blk <- c(blk, sub("^> ", "", md_lines[i])); i <- i + 1L }
      out <- c(out, "<blockquote><p>",
               inline(esc(paste(blk, collapse = " "))), "</p></blockquote>")
      next
    }
    if (grepl("^\\|", ln) && i < n && grepl("^\\|[ :|-]+\\|$", md_lines[i + 1L])) {
      hdr <- cells(ln); i <- i + 2L; body <- character(0)
      while (i <= n && grepl("^\\|", md_lines[i])) {
        body <- c(body, paste0("<tr><td>",
                  paste(inline(esc(cells(md_lines[i]))), collapse = "</td><td>"),
                  "</td></tr>")); i <- i + 1L }
      out <- c(out, "<table><thead><tr><th>",
               paste(inline(esc(hdr)), collapse = "</th><th>"),
               "</th></tr></thead><tbody>", body, "</tbody></table>")
      next
    }
    # a bulleted list: consecutive lines starting "- "
    if (grepl("^- ", ln)) {
      items <- character(0)
      while (i <= n && grepl("^- ", md_lines[i])) {
        items <- c(items, sub("^- ", "", md_lines[i])); i <- i + 1L }
      out <- c(out, "<ul>", paste0("<li>", inline(esc(items)), "</li>"), "</ul>")
      next
    }
    para <- character(0)
    while (i <= n && nzchar(trimws(md_lines[i])) &&
           !grepl("^(#{1,6} |\\||> |-{3,}$|- )", md_lines[i])) {
      para <- c(para, md_lines[i]); i <- i + 1L }
    out <- c(out, "<p>", inline(esc(paste(para, collapse = " "))), "</p>")
  }

  c('<!DOCTYPE html>', '<html lang="en"><head><meta charset="utf-8">',
    sprintf("<title>%s</title>", esc(title)),
    "<style>",
    "body{font-family:Georgia,'Times New Roman',serif;font-size:12pt;",
    "line-height:1.9;max-width:44em;margin:3em auto;padding:0 1.5em;color:#1a1a1a;}",
    "h1{font-size:1.6em;margin:0 0 .2em;line-height:1.3;}",
    "h2{font-size:1.22em;margin:2.4em 0 .4em;border-bottom:1px solid #d8d6d1;",
    "padding-bottom:.25em;}",
    "h3{font-size:1.04em;margin:1.8em 0 .3em;font-style:italic;}",
    "p{margin:.7em 0;text-align:justify;}",
    "ul{margin:.7em 0;padding-left:1.4em;} li{margin:.3em 0;}",
    "table{border-collapse:collapse;margin:1.4em 0;font-size:.94em;width:100%;}",
    "th,td{padding:.42em .7em;border:0;}",
    "thead th{border-top:1px solid #1a1a1a;border-bottom:1px solid #1a1a1a;",
    "text-align:left;font-weight:600;}",
    "tbody tr:last-child td{border-bottom:1px solid #1a1a1a;}",
    "td:not(:first-child),th:not(:first-child){text-align:right;}",
    "blockquote{margin:1.6em 0;padding:.9em 1.2em;background:#f6f5f2;",
    "border-left:3px solid #7a7873;font-size:.95em;}",
    "blockquote p{text-align:left;}",
    "hr{border:0;border-top:1px solid #d8d6d1;margin:2.6em 0;}",
    "code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.88em;",
    "background:#f2f1ee;padding:.1em .32em;border-radius:3px;}",
    "@media print{body{margin:0;max-width:none;font-size:11pt;}",
    "h2,h3{page-break-after:avoid;} table,blockquote{page-break-inside:avoid;}}",
    "</style></head><body>", out, "</body></html>")
}
