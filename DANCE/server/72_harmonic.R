# ==========================================================================
# server/72_harmonic.R
#
# PORTED VERBATIM by tools/port_fck.py — do not hand-edit the ranges
# below without updating that script's manifest.  Provenance:
#   CIRCAREG.R lines 2879-7190  (cosinor core, harmonic regression + outputs)
#
# CHANGELOG - 2026-09-03 cosinor audit (this file is NO LONGER verbatim)
# -----------------------------------------------------------------------------
# HARD BUGS
#  1.1 The pooled fitted equation dropped the homeostatic term. Root cause: the
#      pooled builder read pop$indiv_means$A_sat / $tau / $trend_linear /
#      $trend_log, and indiv_means was never given ANY trend parameter, so the
#      branch was dead for every trend type. Both the pooled and the group
#      equations now go through dance_format_equation(); the duplicate builder is
#      deleted.
#  1.2 The Rayleigh test used the amplitude-weighted resultant (0.824 -> Z=886)
#      where the unweighted one was required (0.789 -> Z=812). dance_resultants()
#      returns both under unambiguous names; only the unweighted one reaches
#      dance_rayleigh(). The amplitude-weighted vector mean is unchanged.
#  1.3 R2_S and R2_C were overlapping marginals summing to 124.7%. Replaced by
#      commonality analysis (unique_S + unique_C + shared == total). The
#      auto-generated dominance verdict is deleted.
#  1.4 "MESOR" was the fitted constant. Renamed to Intercept (beta_0) here, in
#      the plots, in the parameter table, in the CSV export and in the pairwise
#      comparisons. A genuine rhythm-adjusted mean is computed by integration
#      and reported as the time-averaged midline level. time_origin added.
#  1.5 Group n's summed to 1304 of 1305: unique() kept NA as a level and
#      which(x == NA) is empty, so the subject fell through the n>=3 guard in
#      silence. UNASSIGNED is now a real row and the totals are asserted.
#  1.6 Every averaged quantity now names its estimator; a linear SD is never
#      printed beside a vector- or circular-averaged value.
#  1.7 fmt2() (round half away from zero) throughout; the DV is named with units
#      and bounds; the "(units)" placeholder is interpolated; the H2 modulo
#      convention is printed next to every H2 acrophase.
#
# STATISTICAL
#  2.1 data_source = raw | smoothed is now a user choice, with the inflation it
#      causes stated in the report rather than left implicit.
#  2.2 Parameter correlation matrix, design condition number at each origin, and
#      free-tau vs fixed-tau Delta-AIC, so the A_sat/tau ridge is documented.
#  2.3 Convergence was never inspected: nls(warnOnly=TRUE) RETURNS a fit at the
#      iteration limit, so every non-converged optimisation was counted as a
#      success. Now captured per subject; converged / boundary / failed are
#      reported separately and non-converged fits are excluded from the
#      population summaries.
#  2.4 Delta-AICc across a nested model set with Akaike weights, replacing mean
#      AIC/AICc/BIC (which are constant offsets of one another, hence the
#      identical SDs).
#  2.5 Delta-method amplitude AND acrophase SEs in the nonlinear path, plus
#      Bingham elliptical joint confidence regions.
#  2.6 Population-mean cosinor with group x harmonic terms as the primary
#      analysis; effect sizes and CIs on every group contrast; a monotone-trend
#      contrast for the ordered age bands; the Watson-Williams concentration
#      assumption checked in the output.
#
# FOUND DURING THE AUDIT, NOT IN THE BRIEF
#   a. The zero-amplitude F test put the WHOLE model's sum of squares over the
#      harmonics' df alone, crediting Process S's variance to the rhythm. Now a
#      proper full-vs-trend-only test. This, not only the smoothing, is why
#      95.3% of subjects came out "significantly rhythmic".
#   b. "LOOCV RMSE" in the nonlinear path was the in-sample residual RMSE. Now
#      genuine leave-one-out refits, with the label following the computation.
#   c. The nonlinear amplitude SE was sqrt(se_c^2+se_s^2)/sqrt(2) -- covariance
#      discarded -- and the acrophase SE was NA unconditionally.
#   d. acrophases_time omitted the /h divisor, so acrophase_time_2 was on a 0-24
#      scale while the group summaries used 0-12; the H2 group tests ran on the
#      wrong scale.
#   e. In the nonlinear path R2_S reused the full model's coefficients with the
#      cosines deleted rather than refitting the trend-only model.
#
# Tests: tests/testthat/test-cosinor-audit.R (and tests/audit_test.R, which runs
# the same file without testthat). Old-vs-new report: tests/report_harness.R.
# ==========================================================================
  # ==============================================================================
  # HARMONIC REGRESSION (COSINOR ANALYSIS) MODULE
  # ==============================================================================
  
  # Variable selection UI for harmonic regression
  # ---- THE MODEL STRUCTURE ----------------------------------------------------
  # Rhythmic component only, non-periodic trend only, or both. The two controls
  # underneath keep their meaning -- the trend family and the harmonic count --
  # and every read of them goes through these two helpers, so a hidden control
  # can never leak into a model that does not have that component.
  # A session saved before the selector existed has no structure: it is read off
  # the trend it carries ("none" was the rhythm-only model).
  harmonic_structure <- function() {
    st <- input$harmonic_structure
    if (is.null(st) || !st %in% c("rhythm", "trend", "combined"))
      st <- if (identical(input$harmonic_trend_type %||% "none", "none")) "rhythm" else "combined"
    st
  }
  harmonic_eff_trend <- function() {
    if (identical(harmonic_structure(), "rhythm")) return("none")
    tr <- input$harmonic_trend_type %||% "linear"
    if (identical(tr, "none")) "linear" else tr
  }
  harmonic_eff_K <- function() {
    if (identical(harmonic_structure(), "trend")) return(0L)
    k <- suppressWarnings(as.integer(input$n_harmonics %||% 1L))
    if (!length(k) || !is.finite(k) || k < 1L) 1L else k
  }

  output$harmonic_var_select_ui <- renderUI({
    req(values$data)  # Only require data; covariates are optional

    # Time variable options from covariates (if available)
    numeric_vars <- if(!is.null(values$covariates)) {
      names(values$covariates)[sapply(values$covariates, is.numeric)]
    } else {
      character(0)  # Empty vector if no covariates
    }
    n_time <- ncol(values$data)
    col_names <- colnames(values$data)
    
    # Try to extract time values from column names
    # Looks for patterns like: VAS_10, T10, time10, col_10, 10:00, 11PM, 2AM, etc.
    suggested_times <- NULL
    detected_pattern <- NULL
    
    if(!is.null(col_names) && length(col_names) > 0) {
      
      # Pattern 0: AM/PM format (e.g., 11PM, 2AM, 11:30PM, VAS_11PM)
      # Check if any column contains AM or PM
      if(any(grepl("[0-9]\\s*[AaPp][Mm]", col_names))) {
        if(all(grepl("[0-9]\\s*[AaPp][Mm]", col_names))) {
          suggested_times <- sapply(col_names, function(cn) {
            # Extract hour, optional minutes, and AM/PM
            # First try with minutes (e.g., 11:30PM)
            if(grepl("[0-9]{1,2}:[0-9]{2}\\s*[AaPp][Mm]", cn)) {
              hour <- as.numeric(gsub(".*?([0-9]{1,2}):[0-9]{2}\\s*[AaPp][Mm].*", "\\1", cn))
              mins <- as.numeric(gsub(".*?[0-9]{1,2}:([0-9]{2})\\s*[AaPp][Mm].*", "\\1", cn))
            } else {
              # Without minutes (e.g., 11PM)
              hour <- as.numeric(gsub(".*?([0-9]{1,2})\\s*[AaPp][Mm].*", "\\1", cn))
              mins <- 0
            }
            ampm <- toupper(gsub(".*([AaPp][Mm]).*", "\\1", cn))
            
            # Convert to 24-hour: 12AM=0, 1-11AM=1-11, 12PM=12, 1-11PM=13-23
            hour_24 <- if(ampm == "AM") {
              if(hour == 12) 0 else hour
            } else {
              if(hour == 12) 12 else hour + 12
            }
            hour_24 + mins / 60
          }, USE.NAMES = FALSE)
          detected_pattern <- "AM/PM format"
        }
      }
      
      # The clock times the import parsed (server/03_helpers_clock.R), when it
      # could vouch for them. This list used to run its own patterns, which
      # disagreed with the import: for MT_20h00, MT_20h30, ... the "trailing
      # numbers" rule below took the MINUTES and suggested 0, 30, 0, 30, ...
      if(is.null(suggested_times)) {
        ch <- dance_clock_hours(col_names)
        if(!is.null(ch)) {
          suggested_times <- ch
          detected_pattern <- "the clock times read at import"
        }
      }

      # Pattern 1: Dutch/European hour format with "u" suffix (e.g., KSS_9u_dag1, var_14u_something)
      # The number before "u" or "u_" is the hour
      if(is.null(suggested_times)) {
        if(all(grepl("_[0-9]{1,2}u", col_names))) {
          suggested_times <- as.numeric(gsub(".*_([0-9]{1,2})u.*", "\\1", col_names))
          detected_pattern <- "hour with 'u' suffix (e.g., 9u = 9:00)"
        }
      }
      
      # Pattern 2: Trailing numbers (e.g., VAS_10, VAS_12, T10, col10)
      # BUT skip if trailing number looks like day indicator (dag1, dag2, day1, day2)
      if(is.null(suggested_times)) {
        # Check if trailing numbers are likely day indicators
        trailing_nums <- gsub(".*[^0-9]([0-9]+)$", "\\1", col_names)
        is_day_indicator <- all(grepl("(dag|day)[0-9]+$", col_names, ignore.case = TRUE))
        
        if(!is_day_indicator && all(grepl("^[0-9]+$", trailing_nums))) {
          suggested_times <- as.numeric(trailing_nums)
          detected_pattern <- "trailing numbers"
        }
      }
      
      # Pattern 3: Numbers after underscore (e.g., var_10, var_12)
      if(is.null(suggested_times)) {
        underscore_nums <- gsub(".*_([0-9]+).*", "\\1", col_names)
        if(all(grepl("^[0-9]+$", underscore_nums)) && !all(underscore_nums == col_names)) {
          suggested_times <- as.numeric(underscore_nums)
          detected_pattern <- "underscore pattern"
        }
      }
      
      # Pattern 4: Time format HH:MM or HH (e.g., 10:00, 12:30) - 24h format
      if(is.null(suggested_times)) {
        time_match <- grepl("([0-9]{1,2}):?([0-9]{0,2})", col_names)
        if(all(time_match)) {
          hours <- as.numeric(gsub(".*?([0-9]{1,2}):?([0-9]{0,2}).*", "\\1", col_names))
          mins <- gsub(".*?([0-9]{1,2}):?([0-9]{0,2}).*", "\\2", col_names)
          mins <- ifelse(mins == "", 0, as.numeric(mins))
          suggested_times <- hours + mins / 60
          detected_pattern <- "time format"
        }
      }

    }
    
    # Build suggestion text
    suggestion_text <- "e.g., 8,9,10,11,12,14,16,18,20,21,22,23,0,2,4,6"
    suggestion_value <- ""
    detection_msg <- NULL
    
    if(!is.null(suggested_times) && length(suggested_times) == n_time) {
      suggestion_value <- paste(suggested_times, collapse = ",")
      suggestion_text <- suggestion_value
      times_preview <- paste(head(suggested_times, 6), collapse=", ")
      if(n_time > 6) times_preview <- paste0(times_preview, ", ...")
      detection_msg <- div(style = "color: green; font-size: 0.9em;",
                           icon("check-circle"),
                           sprintf(" Detected %d time values from column names: %s", 
                                   n_time, times_preview))
    }
    
    tagList(
      selectInput("harmonic_time_var", "Time Variable:", 
                  choices = c("Use column index (equally spaced over one period)" = "_index_", 
                              "Specify times manually" = "_manual_",
                              # MERGED APP: reuse the clock times parsed once
                              # at import (values$time_clock) instead of
                              # re-detecting them here.  Additive: the default
                              # is still "_index_".
                              "Use shared clock times parsed at import" = "_shared_",
                              numeric_vars),
                  selected = "_index_"),
      conditionalPanel(
        condition = "input.harmonic_time_var == '_shared_'",
        if(!is.null(values$time_clock) && length(values$time_clock) == n_time) {
          div(style = "color: green; font-size: 0.9em;", icon("check-circle"),
              sprintf(" Using the %d clock times parsed at import: %s%s",
                      n_time, paste(head(values$time_clock, 6), collapse = ", "),
                      if(n_time > 6) ", ..." else ""))
        } else {
          div(style = "color: #b00; font-size: 0.9em;", icon("exclamation-triangle"),
              " Import could not parse clock times from the column names. Use 'Specify times manually'.")
        }
      ),
      conditionalPanel(
        condition = "input.harmonic_time_var == '_manual_'",
        if(!is.null(detection_msg)) detection_msg,
        textAreaInput("harmonic_manual_times", 
                      paste0("Enter ", n_time, " time values (comma-separated):"),
                      value = suggestion_value,
                      placeholder = suggestion_text,
                      rows = 2),
        helpText("Enter the actual clock times for each column in your data. Use 24-hour format or decimal hours.")
      ),
      conditionalPanel(
        condition = "input.harmonic_time_var == '_index_'",
        if(!is.null(suggested_times) && length(suggested_times) == n_time) {
          dance_status(HTML(paste0("<b>Note:</b> Detected time values in column names (", 
                               paste(head(suggested_times, 4), collapse=", "), 
                               if(n_time > 4) ", ..." else "",
                               "). Consider using 'Specify times manually' if spacing is unequal.")))
        } else {
          dance_status(HTML(sprintf("<b>Warning:</b> no time is read from your data: the %d columns are placed equally spaced over exactly ONE period (every P/%d h from 0). A recording longer than one period, or unequally spaced (e.g., hourly by day, 2-hourly at night), needs its clock times: use the shared clock times or 'Specify times manually'.", n_time, n_time)))
        }
      )
    )
  })
  
  # Group variable UI
  # ==========================================================================
  # STUDY DESIGN (P21 phase 4)
  # ==========================================================================
  # One helper renders every factor selector, so the between picker in the
  # "between" panel and the between picker in the "mixed" panel cannot drift
  # apart. Shiny needs distinct input ids per panel, hence the pairs.
  .harmonic_cat_vars <- reactive({
    req(values$covariates)
    nm <- names(values$covariates)[vapply(values$covariates, function(x)
      is.factor(x) || is.character(x) || length(unique(x[!is.na(x)])) <= 12, logical(1))]
    nm
  })
  .harmonic_factor_picker <- function(id, label, allow_none = TRUE) {
    v <- .harmonic_cat_vars()
    ch <- if (allow_none) c("None" = "_none_", v) else v
    selectInput(id, label, choices = ch)
  }
  output$harmonic_between_var_ui  <- renderUI(.harmonic_factor_picker(
    "harmonic_between_var",  "Group variable (between-subject):"))
  output$harmonic_between_var_ui2 <- renderUI(.harmonic_factor_picker(
    "harmonic_between_var2", "Between-subject factor:"))
  output$harmonic_within_var_ui   <- renderUI(.harmonic_factor_picker(
    "harmonic_within_var",   "Condition variable (within-subject):"))
  output$harmonic_within_var_ui2  <- renderUI(.harmonic_factor_picker(
    "harmonic_within_var2",  "Within-subject factor:"))

  # Which factors the current design actually selects, in one place, so the
  # readout below and the fitter cannot disagree about what was chosen.
  harmonic_design_terms <- reactive({
    d <- input$harmonic_design %||% "between"
    pick <- function(x) if (!is.null(x) && nzchar(x) && x != "_none_") x else NULL
    switch(d,
      between = list(design = d, between = pick(input$harmonic_between_var),  within = NULL),
      within  = list(design = d, between = NULL, within = pick(input$harmonic_within_var)),
      mixed   = list(design = d, between = pick(input$harmonic_between_var2),
                     within  = pick(input$harmonic_within_var2)))
  })

  # THE ONE GROUPING VARIABLE THE REST OF THE MODULE ALREADY UNDERSTOOD.
  # ------------------------------------------------------------------------
  # Eleven outputs -- the fitted-curve plot, the polar plot, all four parameter
  # histograms, the individual table, the export and the legacy comparison --
  # were written against a single `harmonic_group_var` input. Replacing that
  # control with the Study Design panel left every one of them reading an input
  # that no longer existed, so they silently fell back to "no group" and drew a
  # pooled curve with no error anywhere. That is the failure this derivation
  # prevents: the design panel is now the single source, and the legacy
  # consumers read it through here rather than through an input that is gone.
  #
  # A between-participant factor is the grouping variable when there is one;
  # otherwise the within-participant factor, since those displays split on
  # whatever single factor the design offers. A mixed design shows the between
  # factor, which is what a two-stage display can represent -- the crossing
  # itself is tab 6's job.
  harmonic_group_var_eff <- reactive({
    dance_group_var_from_design(input)
  })

  # THE CLASSIFICATION IS SHOWN BEFORE THE FIT, NOT AFTER IT.
  # The app can read between/within off the data by counting levels per
  # participant, and it does -- but a classification the user cannot see is a
  # guess wearing a confident face, and it decides the random-effects structure.
  # This panel states what the data say, whether it matches what was selected,
  # and how many curves that implies.
  output$harmonic_design_readout <- renderUI({
    dt <- harmonic_design_terms()
    chosen <- c(dt$between, dt$within)
    if (!length(chosen)) return(dance_status(HTML(
      "<i>No design factor selected \u2014 one trajectory will be fitted for the whole sample.</i>")))
    req(values$covariates, values$data)
    # the participant identifier read at import -- the same one the fit uses.
    # Row names are CURVES: with several curves per participant they made every
    # curve its own participant, so a within factor read as "between".
    subj <- values$subject_ids %||% rownames(values$data) %||% as.character(seq_len(nrow(values$data)))
    rows <- lapply(chosen, function(f) {
      v <- values$covariates[[f]]
      if (is.null(v)) return(sprintf("<li><b>%s</b> \u2014 not found in the data</li>", f))
      per <- tapply(as.character(v), subj, function(x) length(unique(x[!is.na(x)])))
      per <- per[is.finite(per) & per > 0]
      nlv <- length(unique(v[!is.na(v)]))
      role <- if (nlv < 2) "constant" else if (max(per) == 1) "between"
              else if (min(per) > 1) "within" else "partial"
      want <- if (identical(f, dt$between)) "between" else "within"
      ok <- identical(role, want)
      sprintf("<li><b>%s</b>: %d level(s), the data look <b>%s</b> %s</li>",
              f, nlv, role,
              if (ok) "\u2713"
              else sprintf("\u2014 <span style='color:#b8860b'>you selected it as %s</span>", want))
    })
    n_sub <- length(unique(subj))
    no_id <- is.null(values$subject_ids)
    n_cells <- prod(vapply(chosen, function(f)
      max(1L, length(unique(values$covariates[[f]][!is.na(values$covariates[[f]])]))), integer(1)))
    dance_status(HTML(sprintf(
      "<b>Read from your data:</b><ul style='margin:4px 0 4px 16px;padding:0'>%s</ul>%d curves from %d participants, %d design cell(s).%s%s",
      paste(unlist(rows), collapse = ""), nrow(values$data), n_sub, n_cells,
      if (no_id) " <span style='color:#b8860b'>No participant identifier was read at import, so every curve counts as its own participant; a within-participant factor cannot be recognised. Name the identifier column on the Data Import tab.</span>" else "",
      if (!is.null(dt$within))
        sprintf(" Each participant contributes up to %d curve(s).",
                max(1L, length(unique(values$covariates[[dt$within]][!is.na(values$covariates[[dt$within]])]))))
      else " One curve per participant.")))
  })

  # Parameter bounds hints based on data
  output$harmonic_bounds_hints <- renderUI({
    req(values$data)

    # The raw observations, which is what the fit will use: a bounds hint read
    # off a smoothed copy describes a different range from the one being fitted
    # -- and on the scale it will use: the bounds apply on the log scale when
    # that is chosen
    Y <- values$data
    sa <- dance_scale_apply(Y, dance_scale_spec(input$harmonic_scale %||% "original",
                                                input$harmonic_log_offset %||% 0))
    if (isTRUE(sa$ok)) Y <- sa$Y

    # Calculate data statistics
    y_min <- min(Y, na.rm = TRUE)
    y_max <- max(Y, na.rm = TRUE)
    y_range <- y_max - y_min
    y_mean <- mean(Y, na.rm = TRUE)

    # Get time information
    n_time <- ncol(Y)
    time_max <- if(!is.null(input$harmonic_time_var) && input$harmonic_time_var == "_index_") {
      input$harmonic_period
    } else {
      n_time  # Conservative estimate
    }

    # Build hints text
    hints_html <- sprintf(
      "<div style='background-color: #e8f4f8; padding: 10px; border-radius: 5px; margin-bottom: 10px;'>
       <strong>📊 Data Range Hints:</strong><br>
       <small>
       <strong>Your data:</strong> Min=%.2f, Max=%.2f, Mean=%.2f, Range=%.2f<br>
       <strong>Suggested intercept (\u03b2\u2080) bounds:</strong> [%.2f, %.2f] (mean \u00b1 range)<br>
       <strong>Suggested Amplitude max:</strong> %.2f (observed range)<br>",
      y_min, y_max, y_mean, y_range,
      y_mean - y_range, y_mean + y_range,
      y_range
    )

    # Add exp_sat specific hints if that trend type is selected
    if(identical(harmonic_eff_trend(), "exp_sat")) {
      hints_html <- paste0(hints_html, sprintf(
        "<strong>Suggested A_sat bounds:</strong> [%.2f, %.2f] (0.5× to 2× range)<br>
         <strong>τ:</strong> its range is set with the trend under Model Specification<br>",
        y_range * 0.5, y_range * 2
      ))
    }

    hints_html <- paste0(hints_html, "</small></div>")

    HTML(hints_html)
  })

  # Warning UI for harmonic count vs data points
  output$harmonic_warning_ui <- renderUI({
    req(values$data)
    n_time <- ncol(values$data)
    n_harmonics <- input$n_harmonics
    
    # Need at least 2*n_harmonics + 1 parameters (2 per harmonic + MESOR)
    min_required <- 2 * n_harmonics + 2  # +2 for some df for error
    max_safe_harmonics <- floor((n_time - 2) / 2)
    
    period <- if(!is.null(input$harmonic_period)) input$harmonic_period else 24
    
    # Build harmonic info table
    harmonic_info <- paste0(
      "<small><b>Harmonic periods:</b> ",
      paste(vapply(seq_len(n_harmonics), function(h) paste0("H", h, "=", round(period/h, 1), "h"), character(1)), collapse=", "),
      "</small>"
    )
    
    if(n_harmonics > max_safe_harmonics) {
      tagList(
        div(style = "color: red; font-weight: bold;",
            icon("exclamation-triangle"),
            sprintf(" Warning: %d harmonics require at least %d time points. You have %d.", 
                    n_harmonics, min_required, n_time)),
        div(style = "color: orange;",
            sprintf("Maximum safe harmonics for your data: %d", max_safe_harmonics)),
        HTML(harmonic_info)
      )
    } else if(n_harmonics > max_safe_harmonics - 1) {
      tagList(
        div(style = "color: orange;",
            icon("exclamation-circle"),
            " Approaching maximum harmonics for your data. Model may overfit."),
        HTML(harmonic_info)
      )
    } else {
      HTML(harmonic_info)
    }
  })
  
  # Subject selector for individual plots
  # The "Show" menu. With many participants the options are sent from the
  # server as the user types (server-side selectize), so the browser is not
  # handed thousands of options at once.
  harmonic_subject_menu <- function(label, choices, selected = "mean") {
    if (length(choices) <= 200L)
      return(selectInput("harmonic_subject_select", label, choices = choices, selected = selected))
    session$onFlushed(function()
      updateSelectizeInput(session, "harmonic_subject_select", choices = choices,
                           selected = selected, server = TRUE), once = TRUE)
    selectizeInput("harmonic_subject_select", label, choices = NULL,
                   options = list(placeholder = "Type a participant ID..."))
  }

  output$harmonic_subject_selector <- renderUI({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    if (harmonic_is_mixed()) {
      # ONE model: the cell curves are the fit; a participant is that cell's
      # curve plus their conditional modes. Chosen by curve id, not row index,
      # because a within-participant design gives a participant several curves.
      ff <- harmonic_traj(); if (!isTRUE(ff$ok)) return(NULL)
      d <- ff$spec$data
      cv <- if ("curve" %in% names(d)) "curve" else "subject"
      curves <- unique(as.character(d[[cv]]))
      return(harmonic_subject_menu("Show:",
                  c("Cell curves (the fitted model)" = "mean",
                    "All participants (shrunken) over the cells" = "all",
                    stats::setNames(curves, paste("Participant", curves)))))
    }
    if(!is.null(mod$individual_fits)) {
      n_subj <- length(mod$individual_fits)
      
      # Check which fits succeeded and show details for failed ones
      subject_labels <- sapply(1:n_subj, function(i) {
        fit_i <- mod$individual_fits[[i]]
        if(!is.null(fit_i) && isTRUE(fit_i$success)) {
          paste("Subject", i)
        } else if(!is.null(fit_i) && !is.null(fit_i$n_valid)) {
          paste0("Subject ", i, " (failed: ", fit_i$n_valid, "/", fit_i$n_required, " pts)")
        } else {
          paste("Subject", i, "(failed)")
        }
      })
      
      harmonic_subject_menu("Select Subject:",
                  c("All (overlay)" = "all",
                    "Mean curve" = "mean",
                    setNames(as.character(1:n_subj), subject_labels)))
    }
  })
  
  # Harmonic selector for polar plot
  output$harmonic_selector_polar <- renderUI({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    if(mod$n_harmonics > 1) {
      selectInput("selected_harmonic_polar", "Display Harmonic:", 
                  choices = setNames(1:mod$n_harmonics, paste("H", 1:mod$n_harmonics, sep="")),
                  selected = 1)
    } else {
      dance_status("Only one harmonic fitted (fundamental).")
    }
  })
  
  
  

  # ==============================================================================
  # CORE COSINOR FITTING FUNCTIONS
  # ==============================================================================
  
  # Single cosinor fit for one subject
  fit_cosinor <- function(time, y, period = 24, n_harmonics = 1, trend_type = "none",
                          use_bounds = FALSE, mesor_min = NA, mesor_max = NA,
                          amplitude_min = 0, amplitude_max = NA,
                          A_sat_min = NA, A_sat_max = NA,
                          tau_min = 0.5, tau_max = NA, tau_fixed = NA,
                          t_origin = NULL) {
    # Remove NAs
    valid <- complete.cases(time, y)
    time <- time[valid]
    y <- y[valid]
    n <- length(y)
    # WHERE THE TREND STARTS. The caller passes the recording's first time point
    # so that every participant's trend -- and so every intercept -- is anchored
    # at the same instant. Without it the anchor was this series' first
    # NON-MISSING time, so a participant missing the first observation had an
    # intercept at a later hour than everyone else's, and the group means
    # averaged values from different times.
    t0 <- if (length(t_origin) == 1L && is.finite(t_origin)) t_origin else min(time)

    # Set default bounds based on data if not specified
    if(use_bounds) {
      y_min <- min(y, na.rm = TRUE)
      y_max <- max(y, na.rm = TRUE)
      y_range <- y_max - y_min
      t_max <- max(time) - min(time)

      if(is.na(mesor_min)) mesor_min <- y_min - y_range
      if(is.na(mesor_max)) mesor_max <- y_max + y_range
      if(is.na(amplitude_max)) amplitude_max <- y_range * 2
      if(is.na(A_sat_max)) A_sat_max <- y_range * 2
      if(is.na(tau_max)) tau_max <- t_max * 5
    }

    # Calculate number of trend parameters
    n_trend_params <- switch(trend_type,
                             "none" = 0,
                             "linear" = 1,
                             "log" = 1,
                             # A and tau for the nonlinear fit; A alone when tau is held
                             "exp_sat" = if (isTRUE(is.finite(tau_fixed))) 1 else 2,
                             0)

    min_params <- 2 * n_harmonics + 1 + n_trend_params
    if(n < min_params + 1) {
      return(list(success = FALSE, message = "Insufficient data points"))
    }

    # For exponential saturation, use nonlinear fitting
    if(trend_type == "exp_sat") {
      return(fit_cosinor_nonlinear(time, y, period, n_harmonics, trend_type,
                                    FALSE, NULL, 0.32, 0.66,
                                    use_bounds, mesor_min, mesor_max, amplitude_min, amplitude_max,
                                    A_sat_min, A_sat_max, tau_min, tau_max,
                                    tau_fixed = tau_fixed, t_origin = t0))
    }

    # ========================================================================
    # AUDIT (P21, finding A4)
    #
    # This used to read
    #
    #     if (use_bounds && trend_type %in% c("linear", "log", "none"))
    #       return(fit_cosinor_nonlinear(...))
    #
    # -- i.e. ticking a bound sent a model that is LINEAR IN EVERY PARAMETER to
    # nlsLM, inheriting its convergence failures, iteration-limit returns and
    # boundary pinning for no gain at all. §3 of the redesign brief names this
    # case directly: do not run a fixed-basis model through a nonlinear
    # optimiser.
    #
    # The bounds are inequality CONSTRAINTS, and the constrained and
    # unconstrained least-squares solutions coincide exactly whenever no
    # constraint is active. So: fit the closed form first, and fall back to the
    # constrained optimiser only when the unconstrained solution actually
    # violates a bound. In the common case the user gets the exact lm fit --
    # with exact standard errors -- instead of an optimiser's approximation of
    # it; in the rare case nothing is lost, because that is the branch that was
    # running before.
    #
    # `bounds_active` records which it was, so the readout can distinguish "no
    # bound was binding" from "a bound was applied".
    # ========================================================================
    .bounds_violated <- function(fit) {
      if (!isTRUE(fit$success)) return(TRUE)
      v <- character(0)
      chk <- function(val, lo, hi, nm) {
        if (is.null(val) || !is.finite(val)) return(invisible(NULL))
        if (is.finite(lo) && val < lo) v <<- c(v, nm)
        if (is.finite(hi) && val > hi) v <<- c(v, nm)
      }
      chk(fit$mesor, mesor_min, mesor_max, "mesor")
      # P19.19: only the MAXIMUM is a constraint the optimiser can act on. The
      # minimum is reported and never imposed (see P0.5 in
      # fit_cosinor_nonlinear: forcing a flat participant up to a floor would
      # invent a rhythm), so an amplitude below it is not a reason to leave the
      # closed-form fit. It used to count as a violation here: the fit was sent
      # to the optimiser, which cannot raise it, came back with the same
      # amplitude, and was labelled as constrained.
      for (a in fit$amplitudes) chk(a, -Inf, amplitude_max, "amplitude")
      length(v) > 0
    }
    .below_min <- function(fit) {
      if (!isTRUE(fit$success) || !is.finite(amplitude_min) || amplitude_min <= 0 ||
          !length(fit$amplitudes)) return(integer(0))
      which(is.finite(fit$amplitudes) & fit$amplitudes < amplitude_min)
    }

    if(use_bounds && trend_type %in% c("linear", "log", "none")) {
      .free <- fit_cosinor(time, y, period, n_harmonics, trend_type,
                           use_bounds = FALSE, t_origin = t0)
      if(!.bounds_violated(.free)) {
        .free$bounds_active <- FALSE
        .free$bounds_requested <- TRUE
        .free$amplitude_below_min <- .below_min(.free)
        .free$fit_route <- "closed-form least squares (no bound was binding)"
        if (length(.free$amplitude_below_min))
          .free$fit_route <- "closed-form least squares (no bound was binding; an amplitude is below the stated minimum, which is reported and not imposed)"
        return(.free)
      }
      .con <- fit_cosinor_nonlinear(time, y, period, n_harmonics, trend_type,
                                    FALSE, NULL, 0.32, 0.66,
                                    use_bounds, mesor_min, mesor_max, amplitude_min, amplitude_max,
                                    A_sat_min, A_sat_max, tau_min, tau_max, t_origin = t0)
      .con$bounds_active <- TRUE
      .con$bounds_requested <- TRUE
      .con$fit_route <- "constrained optimiser (the unconstrained fit violated a bound)"
      return(.con)
    }
    
    # Build design matrix with multiple harmonics (linear models)
    X <- matrix(1, nrow = n, ncol = 1)  # Intercept
    colnames_X <- "Intercept"
    trend_cols <- character(0)
    
    # Add trend based on type
    if(trend_type == "linear") {
      X <- cbind(X, time)
      colnames_X <- c(colnames_X, "trend_linear")
      trend_cols <- "trend_linear"
    } else if(trend_type == "log") {
      # Use log(t+1) to avoid log(0) and handle t=0
      t_offset <- t0
      log_time <- log(time - t_offset + 1)
      X <- cbind(X, log_time)
      colnames_X <- c(colnames_X, "trend_log")
      trend_cols <- "trend_log"
    }
    
    coef_offset <- 1 + length(trend_cols)
    
    for(h in seq_len(n_harmonics)) {
      omega <- 2 * pi * h / period
      X <- cbind(X, cos(omega * time), sin(omega * time))
      colnames_X <- c(colnames_X, paste0("cos", h), paste0("sin", h))
    }
    colnames(X) <- colnames_X
    
    # Fit linear model
    fit <- lm(y ~ X - 1)  # -1 because X already has intercept
    coefs <- coef(fit)
    se <- summary(fit)$coefficients[, 2]
    
    # Extract parameters
    mesor <- coefs[1]
    mesor_se <- se[1]
    
    # Extract trend parameters
    trend_params <- list()
    if(trend_type != "none") {
      for(i in seq_along(trend_cols)) {
        trend_params[[trend_cols[i]]] <- list(
          coef = coefs[1 + i],
          se = se[1 + i]
        )
      }
    }
    
    # Calculate amplitude and acrophase for each harmonic
    amplitudes <- numeric(n_harmonics)
    acrophases <- numeric(n_harmonics)
    amp_se <- numeric(n_harmonics)
    acro_se <- numeric(n_harmonics)
    
    vcov_mat <- vcov(fit)
    # AUDIT (P12.2): the joint elliptical confidence region was computed only by
    # the NONLINEAR fitter, so the default analysis -- a linear cosinor with no
    # trend, which is what most users run -- reported an amplitude and an
    # acrophase with no confidence limits at all. Cornelissen (2014) and Bingham
    # et al. (1982) both prescribe limits read off the error ellipse of the
    # (cosine, sine) pair rather than intervals that treat amplitude and phase as
    # independent, and the ellipse is also what tells you when a phase is not
    # identified (the region contains the origin). dance_bingham_ci() is already a
    # shared helper and this fitter already has the covariance matrix; there was
    # no reason for the two fitters to differ, and a reader cannot tell from the
    # output which fitter produced their numbers.
    bingham <- vector("list", n_harmonics)

    for(h in seq_len(n_harmonics)) {
      cos_idx <- coef_offset + 2 * (h - 1) + 1
      sin_idx <- coef_offset + 2 * (h - 1) + 2
      
      beta_cos <- coefs[cos_idx]
      beta_sin <- coefs[sin_idx]
      
      amplitudes[h] <- sqrt(beta_cos^2 + beta_sin^2)
      acrophases[h] <- atan2(beta_sin, beta_cos)
      if(acrophases[h] < 0) acrophases[h] <- acrophases[h] + 2 * pi

      # bingham[h] <- list(...), not bingham[[h]] <- ...: the region is NULL
      # when the fit has no residual df, and assigning NULL with [[ ]] DELETES
      # the slot, so harmonic 2's region moved into slot 1 and fi$bingham[[2]]
      # was out of bounds (a curve with 5 observations and two harmonics).
      bingham[h] <- list(dance_bingham_ci(as.numeric(beta_cos), as.numeric(beta_sin),
                                     vcov_mat[c(cos_idx, sin_idx),
                                              c(cos_idx, sin_idx), drop = FALSE],
                                     length(y), length(coefs),
                                     level = 0.95, period = period, harmonic = h))

      if(amplitudes[h] > 1e-10) {
        grad_amp <- c(beta_cos, beta_sin) / amplitudes[h]
        idx <- c(cos_idx, sin_idx)
        var_amp <- t(grad_amp) %*% vcov_mat[idx, idx] %*% grad_amp
        amp_se[h] <- sqrt(var_amp)
        
        grad_acro <- c(-beta_sin, beta_cos) / (amplitudes[h]^2)
        var_acro <- t(grad_acro) %*% vcov_mat[idx, idx] %*% grad_acro
        acro_se[h] <- sqrt(var_acro)
      } else {
        amp_se[h] <- NA
        acro_se[h] <- NA
      }
    }
    
    # AUDIT (extra i): harmonic h completes h cycles per period, so its acrophase
    # occupies the EFFECTIVE period T/h and the conversion to hours must divide
    # by h. Both fitters omitted the divisor, so acrophase_time_2 was written on
    # a 0-24 scale while the vector-averaged group value used 0-12. The report
    # printed the two side by side as if comparable, and the group comparisons
    # (output$harmonic_group_test_results) tested H2 on the wrong scale.
    acrophases_time <- vapply(seq_len(n_harmonics),
                              function(h) phi_to_hours(acrophases[h], period, h),
                              numeric(1))
    acro_se_time <- vapply(seq_len(n_harmonics),
                           function(h) phi_to_hours(acro_se[h], period, h),
                           numeric(1))

    # Goodness of fit - calculate manually because lm(y ~ X - 1) R² is vs origin, not mean
    ss_total <- sum((y - mean(y))^2)
    ss_resid <- sum(residuals(fit)^2)
    r_squared <- dance_r_squared(ss_resid, ss_total)   # P0.6: SST = 0 -> NA, not NaN

    # Adjusted R² accounting for number of predictors
    n_predictors <- ncol(X)  # intercept + trend + harmonics
    adj_r_squared <- 1 - (1 - r_squared) * (n - 1) / (n - n_predictors)

    percent_rhythm <- r_squared * 100

    # AUDIT (extra a): the zero-amplitude test is "all harmonic coefficients are
    # zero GIVEN the trend", so the numerator SS is (trend-only residual SS minus
    # full residual SS). The old code used (ss_total - ss_resid) -- the WHOLE
    # model's SS, homeostatic trend included -- over the harmonics' df alone,
    # charging the rhythm for every bit of variance Process S explains. With a
    # saturating trend worth ~28% of variance on its own this is a large upward
    # bias, and it is a bigger contributor to the 95.3% "significant rhythm" rate
    # than the FDA smoothing is.
    X_trend_only <- X[, seq_len(coef_offset), drop = FALSE]
    ss_resid_trend_only <- tryCatch({
      sum(residuals(lm(y ~ X_trend_only - 1))^2)
    }, error = function(e) ss_total)
    .zt <- dance_zero_amplitude_test(ss_resid, ss_resid_trend_only,
                                   n, n_predictors, n_harmonics)
    f_stat  <- .zt$F
    p_value <- .zt$p

    # ===========================================================================
    # Model selection metrics: AIC, AICc, BIC, LOOCV
    # ===========================================================================

    # Log-likelihood for Gaussian linear model
    # P0.6: a perfect fit gave log(0) -> log_lik = Inf -> AIC = -Inf, so a flat
    # subject beat every rival model. sigma^2 is floored relative to the data.
    sigma_sq <- ss_resid / n
    log_lik <- dance_gaussian_loglik(ss_resid, n, y_scale = stats::sd(y))

    # AIC: Akaike Information Criterion
    # AIC = -2*log(L) + 2*k, where k = number of parameters
    k <- n_predictors + 1  # predictors + sigma
    aic <- -2 * log_lik + 2 * k

    # AICc: Corrected AIC for small samples
    # AICc = AIC + 2*k*(k+1)/(n-k-1)
    aicc <- if(n - k - 1 > 0) {
      aic + (2 * k * (k + 1)) / (n - k - 1)
    } else {
      NA  # Not defined when n-k-1 <= 0
    }

    # BIC: Bayesian Information Criterion
    # BIC = -2*log(L) + k*log(n)
    bic <- -2 * log_lik + k * log(n)

    # LOOCV: Leave-one-out cross-validation (leave out time points)
    # For each observation, refit the model without it and predict
    loocv_errors <- numeric(n)
    for(i in 1:n) {
      # Remove observation i
      X_loo <- X[-i, , drop = FALSE]
      y_loo <- y[-i]

      # Refit model
      fit_loo <- tryCatch({
        lm.fit(X_loo, y_loo)
      }, error = function(e) NULL)

      if(!is.null(fit_loo)) {
        # Predict left-out observation
        y_pred <- sum(X[i, ] * fit_loo$coefficients)
        loocv_errors[i] <- (y[i] - y_pred)^2
      } else {
        loocv_errors[i] <- NA
      }
    }

    # LOOCV RMSE (root mean squared error)
    loocv_rmse <- sqrt(mean(loocv_errors, na.rm = TRUE))

    # ===========================================================================
    # Variance decomposition: Calculate R² for Process S and Process C separately
    # ===========================================================================
    r_squared_S <- 0  # Variance explained by homeostatic trend alone
    r_squared_C <- 0  # Variance explained by circadian rhythm alone
    percent_S <- 0    # Percentage of total R² from Process S
    percent_C <- 0    # Percentage of total R² from Process C

    # Baseline model (MESOR only)
    y_mean <- mean(y)
    ss_resid_baseline <- sum((y - y_mean)^2)

    # Model with trend only (Process S)
    if(trend_type != "none") {
      if(trend_type == "exp_sat") {
        # For exponential saturation, use the already fitted trend component
        # Extract fitted trend values from the full model
        if(!is.null(trend_params$A_sat) && !is.null(trend_params$tau)) {
          A_sat_val <- trend_params$A_sat$coef
          tau_val <- trend_params$tau$coef
          t_offset_temp <- t0
          fitted_trend <- mesor + A_sat_val * (1 - exp(-(time - t_offset_temp) / tau_val))
          ss_resid_trend <- sum((y - fitted_trend)^2)
          r_squared_S <- dance_r_squared(ss_resid_trend, ss_total)
        }
      } else {
        X_trend <- matrix(1, nrow = n, ncol = 1)
        if(trend_type == "linear") {
          X_trend <- cbind(X_trend, time)
        } else if(trend_type == "log") {
          t_offset_temp <- t0
          log_time_temp <- log(time - t_offset_temp + 1)
          X_trend <- cbind(X_trend, log_time_temp)
        }
        fit_trend <- lm(y ~ X_trend - 1)
        ss_resid_trend <- sum(residuals(fit_trend)^2)
        r_squared_S <- dance_r_squared(ss_resid_trend, ss_total)
      }
    }

    # Model with circadian only (Process C)
    X_circ <- matrix(1, nrow = n, ncol = 1)
    for(h in seq_len(n_harmonics)) {
      omega <- 2 * pi * h / period
      X_circ <- cbind(X_circ, cos(omega * time), sin(omega * time))
    }
    fit_circ <- lm(y ~ X_circ - 1)
    ss_resid_circ <- sum(residuals(fit_circ)^2)
    r_squared_C <- dance_r_squared(ss_resid_circ, ss_total)

    # AUDIT 1.3: r_squared_S and r_squared_C are MARGINAL R2s from two
    # overlapping, collinear predictor blocks. They do not partition anything --
    # in the reported output they summed to 1.121 against a total of 0.892, and
    # their "proportions" summed to 124.7%. Commonality analysis (Chevan &
    # Sutherland 1991) gives a partition that sums to the total exactly, and
    # makes the shared component (0.229 in that output) visible instead of
    # double-counting it.
    #
    # The marginal R2s are still returned, because they are what the commonality
    # decomposition is computed FROM and dropping them would make the arithmetic
    # unauditable. They are no longer presented as a decomposition.
    # no rhythm, no rhythm-only model: the decomposition has one block
    if (n_harmonics < 1) r_squared_C <- NA_real_
    .cm <- dance_commonality(r_squared, r_squared_S, r_squared_C)
    unique_S <- .cm$unique_S
    unique_C <- .cm$unique_C
    shared_SC <- .cm$shared
    .pc <- dance_commonality_pct(.cm)
    percent_S <- .pc$unique_S       # now: % of total R2 UNIQUE to S
    percent_C <- .pc$unique_C       # now: % of total R2 UNIQUE to C
    percent_shared <- .pc$shared
    
    # Store time offset for prediction (needed for log/sqrt)
    t_offset <- if(trend_type == "log") t0 else 0
    t_center <- 0
    
    list(
      success = TRUE,
      mesor = mesor,
      mesor_se = mesor_se,
      trend_type = trend_type,
      trend_params = trend_params,
      t_offset = t_offset,
      t_center = t_center,
      amplitudes = amplitudes,
      amp_se = amp_se,
      acrophases = acrophases,
      acrophases_time = acrophases_time,
      acro_se = acro_se,
      acro_se_time = acro_se_time,
      bingham = bingham,                # P12.2: joint elliptical CI per harmonic
      coefs = coefs,
      se = se,
      vcov = vcov_mat,
      r_squared = r_squared,
      adj_r_squared = adj_r_squared,
      percent_rhythm = percent_rhythm,
      f_stat = f_stat,
      p_value = p_value,
      aic = aic,                        # Akaike Information Criterion
      aicc = aicc,                      # Corrected AIC for small samples
      bic = bic,                        # Bayesian Information Criterion
      loocv_rmse = loocv_rmse,          # Leave-one-out CV RMSE
      r_squared_S = r_squared_S,        # MARGINAL R² of trend-only model
      r_squared_C = r_squared_C,        # MARGINAL R² of harmonics-only model
      unique_S = unique_S,              # commonality: unique to Process S
      unique_C = unique_C,              # commonality: unique to Process C
      shared_SC = shared_SC,            # commonality: shared (may be negative)
      percent_S = percent_S,            # % of total R² UNIQUE to S
      percent_C = percent_C,            # % of total R² UNIQUE to C
      percent_shared = percent_shared,  # % of total R² shared
      ss_resid_trend_only = ss_resid_trend_only,
      ss_total = ss_total,
      ss_resid = ss_resid,
      converged = TRUE,                 # closed-form OLS: always converged
      convergence = "ols",
      boundary_hit = FALSE,
      fitted = fitted(fit),
      residuals = residuals(fit),
      time = time,
      y = y,
      period = period,
      n_harmonics = n_harmonics,
      n = n
    )
  }

# Nonlinear fitting function for exponential saturation trend
fit_cosinor_nonlinear <- function(time, y, period, n_harmonics, trend_type = "none",
                                   include_inertia = FALSE, wake_onset = NULL,
                                   W0_init = 0.32, tau_W_init = 0.66,
                                   use_bounds = FALSE, mesor_min = NA, mesor_max = NA,
                                   amplitude_min = 0, amplitude_max = NA,
                                   A_sat_min = NA, A_sat_max = NA,
                                   tau_min = 0.5, tau_max = NA,
                                   do_loocv = TRUE, tau_fixed = NA, t_origin = NULL) {
  # This function handles exponential saturation trend (exp_sat) and bounded optimization

  # tau HELD at a value: the trend is then linear in A, tau is a constant of the
  # formula rather than a parameter, and the fit reports it back as fixed
  fixed_tau <- identical(trend_type, "exp_sat") && length(tau_fixed) == 1L &&
    is.finite(tau_fixed) && tau_fixed > 0
  # the caller's tau RANGE, honoured whether or not the other bounds are on
  tau_min_in <- tau_min; tau_max_in <- tau_max
  n <- length(y)
  # the trend's origin: the recording's first time point when the caller gives
  # it (every participant then shares one anchor), else this series' first time
  t_offset <- if (length(t_origin) == 1L && is.finite(t_origin)) t_origin else min(time)
  t_shifted <- time - t_offset  # For exponential saturation
  t_max <- max(t_shifted)

  # Initial values from data
  y_range <- max(y) - min(y)
  y_min <- min(y)
  y_max <- max(y)
  y_mean <- mean(y)

  # Set default bounds based on data if not specified
  if(use_bounds) {
    if(is.na(mesor_min)) mesor_min <- y_min - y_range
    if(is.na(mesor_max)) mesor_max <- y_max + y_range
    if(is.na(amplitude_max)) amplitude_max <- y_range * 2
    if(is.na(A_sat_min)) A_sat_min <- -Inf  # Allow negative for decreasing trends
    if(is.na(A_sat_max)) A_sat_max <- y_range * 2
    if(is.na(tau_min) || tau_min <= 0) tau_min <- 0.5
    if(is.na(tau_max)) tau_max <- t_max * 5
  } else {
    # No user-specified bounds - use wide defaults with minimal numerical constraints
    # For exp_sat, we still need sensible bounds for numerical stability
    mesor_min <- -Inf
    mesor_max <- Inf
    amplitude_min <- -Inf
    amplitude_max <- Inf

    # For exp_sat: Use original bounds from CIRCAREGold.R when bounding disabled
    # These bounds apply to Approaches 1-2, but Approach 3 will be unbounded
    if(trend_type == "exp_sat") {
      # A_sat unbounded; tau inside the range the user set (Model
      # Specification), and only when none was given the original defaults
      # of 0.5 h to five times the recording
      A_sat_min <- -Inf
      A_sat_max <- Inf
      tau_min <- if (isTRUE(is.finite(tau_min_in)) && tau_min_in > 0) tau_min_in else 0.5
      tau_max <- if (isTRUE(is.finite(tau_max_in)) && tau_max_in > tau_min) tau_max_in else t_max * 5
    } else {
      A_sat_min <- -Inf
      A_sat_max <- Inf
      tau_min <- 0.5
      tau_max <- Inf
    }
  }

  # Estimate trend direction from linear regression
  lin_fit <- lm(y ~ t_shifted)
  # unname(): coef() carries the regressor's name ("t_shifted"), and a start
  # value built from it (A_sat = lin_slope * t_max, used when the slope is not
  # positive) made nls call the parameter "A_sat.t_shifted". Every reader then
  # looked up "A_sat" and found nothing: with tau held the fit was discarded
  # ("Result extraction failed"), with tau estimated A_sat came back NA -- so a
  # participant whose response FELL over the recording lost the saturating
  # trend. See CALCULATIONS_LOG section 32.
  lin_slope <- unname(coef(lin_fit)[2])
  lin_intercept <- unname(coef(lin_fit)[1])

  # Build formula dynamically based on components
  # Always start with mesor
  formula_parts <- c("mesor")
  start_list <- list(mesor = y_mean)
  lower_bounds <- c(mesor = mesor_min)
  upper_bounds <- c(mesor = mesor_max)

  # Add trend component
  if(trend_type == "linear") {
    formula_parts <- c(formula_parts, "beta_t * time")
    start_list$beta_t <- lin_slope
    lower_bounds["beta_t"] <- -Inf
    upper_bounds["beta_t"] <- Inf

  } else if(trend_type == "log") {
    formula_parts <- c(formula_parts, "beta_log * log(time - t_offset + 1)")
    start_list$beta_log <- lin_slope * log(t_max + 1)
    lower_bounds["beta_log"] <- -Inf
    upper_bounds["beta_log"] <- Inf

  } else if(trend_type == "exp_sat") {
    formula_parts <- c(formula_parts, "A_sat * (1 - exp(-t_shifted / tau))")

    # Better starting values for exp_sat
    if(lin_slope > 0) {
      start_list$A_sat <- y_range * 1.5
      start_list$tau <- t_max / 4
    } else {
      start_list$A_sat <- lin_slope * t_max
      start_list$tau <- t_max / 3
    }
    start_list$tau <- max(1, min(start_list$tau, t_max * 2))

    # Apply user-specified or default bounds
    lower_bounds["A_sat"] <- A_sat_min
    lower_bounds["tau"] <- tau_min
    upper_bounds["A_sat"] <- A_sat_max
    upper_bounds["tau"] <- tau_max
    if (fixed_tau) {
      # tau is data, not a parameter: it comes from fit_data below
      start_list$tau <- NULL
      lower_bounds <- lower_bounds[names(lower_bounds) != "tau"]
      upper_bounds <- upper_bounds[names(upper_bounds) != "tau"]
    } else {
      # a start outside the range would be clipped to a bound and stall there
      start_list$tau <- min(max(start_list$tau, tau_min * 1.05), tau_max * 0.95)
    }
  }

  # Add harmonic components
  # vapply, not sapply: with no harmonics (the trend-only model) sapply
  # returns list(), which turns the whole formula into a list
  harmonic_parts <- vapply(seq_len(n_harmonics), function(h) {
    omega <- 2 * pi * h / period
    start_list[[paste0("b_cos", h)]] <<- 0
    start_list[[paste0("b_sin", h)]] <<- 0

    # Bound harmonic coefficients to respect amplitude constraints
    # Since amplitude = sqrt(b_cos^2 + b_sin^2), bound each coefficient to +/- amplitude_max
    lower_bounds[paste0("b_cos", h)] <<- -amplitude_max
    lower_bounds[paste0("b_sin", h)] <<- -amplitude_max
    upper_bounds[paste0("b_cos", h)] <<- amplitude_max
    upper_bounds[paste0("b_sin", h)] <<- amplitude_max

    sprintf("b_cos%d * cos(%f * time) + b_sin%d * sin(%f * time)", h, omega, h, omega)
  }, character(1))
  formula_parts <- c(formula_parts, harmonic_parts)

  # Build complete formula
  formula_str <- sprintf("y ~ %s", paste(formula_parts, collapse = " + "))

  # Debug: Print formula being fitted (useful for verification)
  # cat(sprintf("Fitting model: %s\n", formula_str))

  # Ensure starting values respect bounds (clamp them)
  for(param_name in names(start_list)) {
    if(param_name %in% names(lower_bounds)) {
      start_val <- start_list[[param_name]]
      lb <- lower_bounds[param_name]
      ub <- upper_bounds[param_name]

      # Clamp to bounds if finite
      if(!is.infinite(lb) && start_val < lb) {
        start_list[[param_name]] <- lb + (ub - lb) * 0.1  # 10% above lower bound
      }
      if(!is.infinite(ub) && start_val > ub) {
        start_list[[param_name]] <- ub - (ub - lb) * 0.1  # 10% below upper bound
      }
    }
  }

  # Prepare data frame for fitting
  fit_data <- data.frame(
    y = y,
    time = time,
    t_shifted = t_shifted,
    t_offset = t_offset
  )
  if (fixed_tau) fit_data$tau <- tau_fixed

  # Try fitting with multiple approaches
  fit_success <- FALSE
  nls_fit <- NULL
  error_msgs <- c()
  conv_status <- "not_attempted"
  conv_detail <- NA_character_
  # start values carry no names of their own: nls names each parameter after
  # its start, so a named start would rename the parameter
  start_list <- lapply(start_list, function(v) unname(as.numeric(v)))

  # AUDIT 2.3: nls.control(warnOnly = TRUE) makes nls RETURN a fit object when
  # it hits maxiter instead of raising an error, and nlsLM likewise returns on
  # the iteration limit. The old code set fit_success <- TRUE whenever tryCatch
  # did not fire, so an optimiser that never converged was counted as a success.
  # That is how "Successfully fitted: 1305 / 1305" coexisted with an R² range
  # starting at 0.060, which is not attainable by a converged 8-parameter least
  # squares fit on 16 points.
  #
  # This asks the fit object what actually happened.
  dance_conv_of <- function(fit) {
    if (is.null(fit)) return(list(ok = FALSE, status = "null", detail = NA_character_))
    ci <- tryCatch(fit$convInfo, error = function(e) NULL)
    if (!is.null(ci)) {
      if (isTRUE(ci$isConv))
        return(list(ok = TRUE, status = "converged",
                    detail = sprintf("%d iterations, tol %.3g",
                                     ci$finIter %||% NA, ci$finTol %||% NA)))
      return(list(ok = FALSE, status = "maxiter",
                  detail = ci$stopMessage %||% "did not converge"))
    }
    # minpack.lm carries its own record
    inf <- tryCatch(fit$convInfo$stopCode, error = function(e) NULL)
    ni <- tryCatch(fit$niter, error = function(e) NULL)
    if (!is.null(ni) && is.finite(ni))
      return(list(ok = ni < 300, status = if (ni < 300) "converged" else "maxiter",
                  detail = sprintf("%d iterations", ni)))
    list(ok = TRUE, status = "converged_unverified", detail = NA_character_)
  }

  # Choose fitting strategy based on trend type and whether bounds are enabled
  # NOTE: For exp_sat, Approaches 1-2 use bounds, but Approach 3 falls back to unbounded
  if(use_bounds || trend_type == "exp_sat") {
    # BOUNDED OPTIMIZATION: Use algorithms that support bounds
    # (Either user requested bounds, or exp_sat in Approaches 1-2)

    # Approach 1: Try nlsLM (Levenberg-Marquardt) if available - most robust
    if(requireNamespace("minpack.lm", quietly = TRUE)) {
      tryCatch({
        nls_fit <- minpack.lm::nlsLM(
          as.formula(formula_str),
          data = fit_data,
          start = start_list,
          lower = lower_bounds,
          upper = upper_bounds,
          control = minpack.lm::nls.lm.control(maxiter = 300)
        )
        .cv <- dance_conv_of(nls_fit)
        conv_status <- .cv$status; conv_detail <- .cv$detail
        fit_success <- isTRUE(.cv$ok)
      }, error = function(e) {
        error_msgs <<- c(error_msgs, paste("nlsLM:", e$message))
      })
    }

    # Approach 2: Try standard nls with port algorithm (allows bounds)
    if(!fit_success) {
      tryCatch({
        nls_fit <- nls(
          as.formula(formula_str),
          data = fit_data,
          start = start_list,
          algorithm = "port",
          lower = lower_bounds,
          upper = upper_bounds,
          control = nls.control(maxiter = 300, warnOnly = TRUE)
        )
        .cv <- dance_conv_of(nls_fit)
        conv_status <- .cv$status; conv_detail <- .cv$detail
        fit_success <- isTRUE(.cv$ok)
      }, error = function(e) {
        error_msgs <<- c(error_msgs, paste("nls-port:", e$message))
      })
    }

  } else {
    # UNBOUNDED OPTIMIZATION: Use default algorithms without bounds
    # (Only for linear/log/none trends when user hasn't requested bounds)

    # Approach 1: Try nlsLM without bounds if available
    if(requireNamespace("minpack.lm", quietly = TRUE)) {
      tryCatch({
        nls_fit <- minpack.lm::nlsLM(
          as.formula(formula_str),
          data = fit_data,
          start = start_list,
          control = minpack.lm::nls.lm.control(maxiter = 300)
        )
        .cv <- dance_conv_of(nls_fit)
        conv_status <- .cv$status; conv_detail <- .cv$detail
        fit_success <- isTRUE(.cv$ok)
      }, error = function(e) {
        error_msgs <<- c(error_msgs, paste("nlsLM:", e$message))
      })
    }

    # Approach 2: Try standard nls with default algorithm (no bounds)
    if(!fit_success) {
      tryCatch({
        nls_fit <- nls(
          as.formula(formula_str),
          data = fit_data,
          start = start_list,
          control = nls.control(maxiter = 300, warnOnly = TRUE)
        )
        .cv <- dance_conv_of(nls_fit)
        conv_status <- .cv$status; conv_detail <- .cv$detail
        fit_success <- isTRUE(.cv$ok)
      }, error = function(e) {
        error_msgs <<- c(error_msgs, paste("nls-default:", e$message))
      })
    }
  }

  # Approach 3: Try different starting values for tau parameters
  if(!fit_success && (trend_type == "exp_sat" || include_inertia)) {
    for(tau_mult in c(0.1, 0.5, 2, 5)) {
      if(trend_type == "exp_sat" && !fixed_tau) {
        start_list$tau <- min(max(t_max * tau_mult / 3, tau_min * 1.05), tau_max * 0.95)
      }
      if(include_inertia) {
        start_list$tau_W <- tau_W_init * tau_mult
      }

      tryCatch({
        # tau stays inside its range here too: this retry used to drop every
        # bound for exp_sat, which is where a tau of hundreds of hours came from
        if(use_bounds || trend_type == "exp_sat") {
          # Use port algorithm with bounds (only if user explicitly requested bounds)
          nls_fit <- nls(
            as.formula(formula_str),
            data = fit_data,
            start = start_list,
            algorithm = "port",
            lower = lower_bounds,
            upper = upper_bounds,
            control = nls.control(maxiter = 300, warnOnly = TRUE)
          )
        } else {
          # Use default algorithm without bounds (original fallback behavior)
          # This matches CIRCAREGold.R Approach 3 - unbounded even for exp_sat
          nls_fit <- nls(
            as.formula(formula_str),
            data = fit_data,
            start = start_list,
            control = nls.control(maxiter = 300, warnOnly = TRUE)
          )
        }

        # Check if fit is reasonable (R² > 0)
        fitted_check <- predict(nls_fit)
        ss_tot_check <- sum((y - mean(y))^2)
        ss_res_check <- sum((y - fitted_check)^2)
        r2_check <- 1 - ss_res_check / ss_tot_check

        .cv <- dance_conv_of(nls_fit)
        if(r2_check > 0 && isTRUE(.cv$ok)) {
          conv_status <- .cv$status; conv_detail <- .cv$detail
          fit_success <- TRUE
          break
        }
        # remember the best non-converged attempt so it can be REPORTED as
        # non-converged rather than silently discarded or silently accepted
        conv_status <- .cv$status; conv_detail <- .cv$detail
      }, error = function(e) {
        error_msgs <<- c(error_msgs, paste("retry", tau_mult, ":", e$message))
      })
    }
  }

  if(!fit_success || is.null(nls_fit)) {
    return(list(
      success = FALSE,
      converged = FALSE,
      convergence = if (identical(conv_status, "not_attempted")) "failed" else conv_status,
      convergence_detail = conv_detail,
      message = sprintf("Nonlinear fit failed to converge (%s). Errors: %s",
                       conv_status, paste(head(error_msgs, 3), collapse = "; "))
    ))
  }

  # ---- AUDIT (P0.5): make the amplitude bound mean what the UI says ----------
  # The UI offers "Amplitude bounds" and the code bounded b_cos and b_sin
  # SEPARATELY at +/- amplitude_max, with the comment
  #     # Since amplitude = sqrt(b_cos^2 + b_sin^2), bound each coefficient
  # A box of half-width A permits sqrt(A^2 + A^2) = A*sqrt(2), so a user who
  # asked for a maximum of 10 could be handed an amplitude of 14.14. The
  # constraint region is a DISC and a box cannot express it.
  #
  # Refitting inside the inscribed square (half-width A/sqrt(2)) does satisfy
  # the constraint, but it also forbids legitimate amplitudes up to A at
  # off-axis phases, so applying it unconditionally would distort every fit to
  # protect the few that violate. It is therefore applied ONLY when the
  # converged fit actually breaks the promise: fits inside the disc keep the
  # full box, violating fits are refitted inside the inscribed square, which is
  # the largest box guaranteed to satisfy the stated bound.
  #
  # amplitude_min is NOT enforced here. It is a floor on a fitted magnitude,
  # which is not a constraint an optimiser should be given -- forcing a flat
  # subject up to a minimum amplitude would invent a rhythm. It is reported
  # instead; see amplitude_below_min in the returned object.
  amp_bound_action <- "not requested"
  if (use_bounds && is.finite(amplitude_max) && n_harmonics >= 1) {
    .amp_of <- function(fit) {
      cf <- coef(fit)
      vapply(seq_len(n_harmonics), function(h) {
        a <- cf[paste0("b_cos", h)]; b <- cf[paste0("b_sin", h)]
        if (is.na(a) || is.na(b)) NA_real_ else sqrt(a^2 + b^2)
      }, numeric(1))
    }
    amps0 <- .amp_of(nls_fit)
    if (any(is.finite(amps0) & amps0 > amplitude_max * (1 + 1e-9))) {
      lb2 <- lower_bounds; ub2 <- upper_bounds
      inscribed <- amplitude_max / sqrt(2)
      for (h in seq_len(n_harmonics)) {
        lb2[paste0("b_cos", h)] <- -inscribed; ub2[paste0("b_cos", h)] <- inscribed
        lb2[paste0("b_sin", h)] <- -inscribed; ub2[paste0("b_sin", h)] <- inscribed
      }
      st2 <- as.list(coef(nls_fit))
      for (nm in names(st2)) {
        if (nm %in% names(lb2) && is.finite(lb2[[nm]]) && st2[[nm]] < lb2[[nm]])
          st2[[nm]] <- lb2[[nm]] * 0.9
        if (nm %in% names(ub2) && is.finite(ub2[[nm]]) && st2[[nm]] > ub2[[nm]])
          st2[[nm]] <- ub2[[nm]] * 0.9
      }
      refit <- tryCatch(minpack.lm::nlsLM(as.formula(formula_str), data = fit_data,
                 start = st2, lower = lb2, upper = ub2,
                 control = minpack.lm::nls.lm.control(maxiter = 300)),
                 error = function(e) NULL)
      if (!is.null(refit) && isTRUE(dance_conv_of(refit)$ok)) {
        nls_fit <- refit
        amp_bound_action <- sprintf(
          "amplitude exceeded the stated maximum (%.4g); refitted inside the inscribed box (+/-%.4g per coefficient)",
          max(amps0, na.rm = TRUE), inscribed)
      } else {
        amp_bound_action <- sprintf(
          "amplitude %.4g exceeds the stated maximum %.4g and the constrained refit did not converge -- this fit does NOT satisfy the bound you set",
          max(amps0, na.rm = TRUE), amplitude_max)
      }
    } else {
      amp_bound_action <- "satisfied by the unconstrained-in-disc fit"
    }
  }

  # Extract results
  tryCatch({
    coefs <- coef(nls_fit)
    se <- tryCatch(summary(nls_fit)$coefficients[, 2],
                   error = function(e) rep(NA, length(coefs)))
    names(se) <- names(coefs)
    # a held tau goes back into the coefficient vector where every reader of
    # an exp_sat fit expects it -- after A_sat -- with no standard error
    if (fixed_tau) {
      at <- match("A_sat", names(coefs))
      coefs <- append(coefs, c(tau = tau_fixed), after = at)
      se <- append(se, c(tau = NA_real_), after = at)
    }

    mesor <- coefs["mesor"]
    mesor_se <- se["mesor"]

    # Extract trend parameters based on type
    trend_params <- list()
    if(trend_type == "linear") {
      trend_params$trend_linear <- list(
        coef = as.numeric(coefs["beta_t"]),
        se = as.numeric(se["beta_t"])
      )
    } else if(trend_type == "log") {
      trend_params$trend_log <- list(
        coef = as.numeric(coefs["beta_log"]),
        se = as.numeric(se["beta_log"])
      )
    } else if(trend_type == "exp_sat") {
      trend_params$A_sat <- list(
        coef = as.numeric(coefs["A_sat"]),
        se = if(!is.na(se["A_sat"])) as.numeric(se["A_sat"]) else NA
      )
      trend_params$tau <- list(
        coef = as.numeric(coefs["tau"]),
        se = if(!is.na(se["tau"])) as.numeric(se["tau"]) else NA,
        fixed = fixed_tau
      )
    }

    # No inertia parameters for exp_sat-only fitting
    inertia_params <- NULL

    # Extract harmonic parameters
    amplitudes <- numeric(n_harmonics)
    acrophases <- numeric(n_harmonics)
    amp_se <- numeric(n_harmonics)
    acro_se <- numeric(n_harmonics)

    # AUDIT (extra c) + 2.5: the old SEs here were
    #     amp_se  <- sqrt(se_cos^2 + se_sin^2) / sqrt(2)
    #     acro_se <- NA          # "Complex for nonlinear"
    # The first is neither the delta-method result nor an approximation to it --
    # it discards the cos/sin covariance entirely and mis-weights both terms.
    # The second is why there were no acrophase confidence intervals anywhere in
    # the app for an exp_sat model: none had ever been computed.
    #
    # nls supplies a full covariance matrix. The delta method applies to a
    # nonlinear fit exactly as it does to a linear one, so both SEs are now
    # computed the same way Fitter A computes them.
    Vfull <- tryCatch(stats::vcov(nls_fit), error = function(e) NULL)
    bingham <- vector("list", n_harmonics)

    for(h in seq_len(n_harmonics)) {
      beta_cos <- as.numeric(coefs[paste0("b_cos", h)])
      beta_sin <- as.numeric(coefs[paste0("b_sin", h)])
      amplitudes[h] <- sqrt(beta_cos^2 + beta_sin^2)
      acrophases[h] <- atan2(beta_sin, beta_cos)
      if(acrophases[h] < 0) acrophases[h] <- acrophases[h] + 2 * pi

      Vh <- NULL
      if(!is.null(Vfull)) {
        nmc <- paste0("b_cos", h); nms <- paste0("b_sin", h)
        if(all(c(nmc, nms) %in% rownames(Vfull)))
          Vh <- Vfull[c(nmc, nms), c(nmc, nms), drop = FALSE]
      }
      amp_se[h]  <- dance_amp_se(beta_cos, beta_sin, Vh)
      acro_se[h] <- dance_acro_se(beta_cos, beta_sin, Vh)

      # Bingham elliptical joint region for (amplitude, acrophase)
      # [h] <- list(...): a NULL region must keep its slot (see fit_cosinor)
      bingham[h] <- list(dance_bingham_ci(beta_cos, beta_sin, Vh, n, length(coefs),
                                     level = 0.95, period = period, harmonic = h))
    }

    # AUDIT (extra i): divide by h -- harmonic h lives on the effective period T/h.
    acrophases_time <- vapply(seq_len(n_harmonics),
                              function(h) phi_to_hours(acrophases[h], period, h),
                              numeric(1))
    acro_se_time <- vapply(seq_len(n_harmonics),
                           function(h) phi_to_hours(acro_se[h], period, h),
                           numeric(1))

    # Goodness of fit
    fitted_vals <- predict(nls_fit)
    ss_total <- sum((y - mean(y))^2)
    ss_resid <- sum((y - fitted_vals)^2)
    r_squared <- dance_r_squared(ss_resid, ss_total)   # P0.6: SST = 0 -> NA, not NaN
    percent_rhythm <- max(0, r_squared * 100)

    # Calculate p-value for circadian rhythm (a held tau is not a parameter)
    n_params <- length(coefs) - as.integer(fixed_tau)

    # AUDIT (extra a): test the harmonics GIVEN the trend, by refitting the
    # trend-only model. See the note in fit_cosinor() -- the old numerator was
    # the whole model's SS over the harmonics' df alone.
    # AUDIT (P0.3): the exp_sat branch used to freeze tau at its full-model value
    # and refit only M and A_sat by OLS. That is not the nested null -- tau is
    # free under it -- so SSE0 was too large, F was biased up, and the test
    # rejected true nulls at 14.6% against a nominal 5%. It now refits tau.
    # See dance_reduced_exp_sat_sse() in server/08_helpers_cosinor.R.
    ss_resid_trend_only <- tryCatch({
      if(fixed_tau) {
        # the trend-only model with the SAME held tau: linear, so least squares
        sum(residuals(lm(y ~ I(1 - exp(-(time - t_offset) / tau_fixed))))^2)
      } else if(trend_type == "exp_sat" && !is.null(trend_params$A_sat) && !is.null(trend_params$tau)) {
        dance_reduced_exp_sat_sse(
          y, time, t_offset,
          start = list(mesor = as.numeric(coefs[["mesor"]]),
                       A_sat = trend_params$A_sat$coef,
                       tau   = trend_params$tau$coef),
          lower = as.list(lower_bounds), upper = as.list(upper_bounds))
      } else if(trend_type == "linear") {
        sum(residuals(lm(y ~ time))^2)
      } else if(trend_type == "log") {
        sum(residuals(lm(y ~ log(time - t_offset + 1)))^2)
      } else {
        ss_total
      }
    }, error = function(e) ss_total)

    .zt <- dance_zero_amplitude_test(ss_resid, ss_resid_trend_only,
                                   n, n_params, n_harmonics)
    f_stat  <- .zt$F
    p_value <- .zt$p
    df2 <- .zt$df2

    # ===========================================================================
    # Model selection metrics: AIC, AICc, BIC, LOOCV
    # ===========================================================================

    # Log-likelihood for Gaussian nonlinear model
    # P0.6: a perfect fit gave log(0) -> log_lik = Inf -> AIC = -Inf, so a flat
    # subject beat every rival model. sigma^2 is floored relative to the data.
    sigma_sq <- ss_resid / n
    log_lik <- dance_gaussian_loglik(ss_resid, n, y_scale = stats::sd(y))

    # AIC: Akaike Information Criterion
    k <- n_params + 1  # parameters + sigma
    aic <- -2 * log_lik + 2 * k

    # AICc: Corrected AIC for small samples
    aicc <- if(n - k - 1 > 0) {
      aic + (2 * k * (k + 1)) / (n - k - 1)
    } else {
      NA
    }

    # BIC: Bayesian Information Criterion
    bic <- -2 * log_lik + k * log(n)

    # LOOCV: Leave-one-out cross-validation
    # Note: For nonlinear models, this is computationally expensive
    # We'll use a simplified approach: predict each point using the full model
    # and apply a leave-one-out correction based on leverage
    # AUDIT (extra b): this used to be
    #     residuals_vec <- y - fitted_vals; sqrt(mean(residuals_vec^2))
    # i.e. the IN-SAMPLE residual RMSE, returned under the name "LOOCV RMSE".
    # Every cross-validation number the report printed for an exp_sat model was
    # training error, while Fitter A under the same label did real LOOCV -- two
    # different quantities sharing one column.
    #
    # With n = 16 a genuine leave-one-out refit is 16 nls calls per subject,
    # which is affordable, so it is now done properly. If a refit fails the
    # point is dropped from the average and the count is reported, rather than
    # the whole thing silently degrading to training error.
    loocv_rmse <- NA_real_
    loocv_n_failed <- 0L
    loocv_is_true_cv <- FALSE
    if(isTRUE(do_loocv)) {
      errs <- rep(NA_real_, n)
      for(i in seq_len(n)) {
        d_loo <- fit_data[-i, , drop = FALSE]
        f_loo <- tryCatch({
          if(requireNamespace("minpack.lm", quietly = TRUE)) {
            minpack.lm::nlsLM(as.formula(formula_str), data = d_loo,
                              start = as.list(coef(nls_fit)),
                              lower = lower_bounds, upper = upper_bounds,
                              control = minpack.lm::nls.lm.control(maxiter = 200))
          } else {
            nls(as.formula(formula_str), data = d_loo, start = as.list(coef(nls_fit)),
                control = nls.control(maxiter = 200, warnOnly = TRUE))
          }
        }, error = function(e) NULL)
        if(is.null(f_loo)) { loocv_n_failed <- loocv_n_failed + 1L; next }
        yhat <- tryCatch(as.numeric(predict(f_loo, newdata = fit_data[i, , drop = FALSE])),
                         error = function(e) NA_real_)
        if(is.finite(yhat)) errs[i] <- (y[i] - yhat)^2 else loocv_n_failed <- loocv_n_failed + 1L
      }
      if(any(is.finite(errs))) {
        loocv_rmse <- sqrt(mean(errs, na.rm = TRUE))
        loocv_is_true_cv <- TRUE
      }
    } else {
      # explicitly labelled as what it is, never as cross-validation
      loocv_rmse <- sqrt(mean((y - fitted_vals)^2))
      loocv_is_true_cv <- FALSE
    }

    # ===========================================================================
    # Variance decomposition: Calculate R² for Process S and Process C separately
    # ===========================================================================
    r_squared_S <- 0  # Variance explained by homeostatic trend alone
    r_squared_C <- 0  # Variance explained by circadian rhythm alone
    percent_S <- 0    # Percentage of total R² from Process S
    percent_C <- 0    # Percentage of total R² from Process C

    # Model with trend only (Process S) - using exp_sat trend
    # AUDIT: the marginal R² of Process S has to come from a model REFIT without
    # the harmonics. The old code reused the FULL model's mesor and A_sat and
    # simply deleted the cosine terms from the prediction, which is not the
    # trend-only fit -- it is the full fit with part of it thrown away, and it
    # understates R²_S (and so overstates the shared component). ss_resid_trend_only
    # above is the proper refit and is reused here so the F test and the
    # decomposition cannot disagree about what "Process S alone" means.
    if(trend_type != "none" && is.finite(ss_resid_trend_only) && ss_total > 0) {
      r_squared_S <- max(0, 1 - ss_resid_trend_only / ss_total)
    }

    # Model with circadian only (Process C)
    # Build a model with MESOR + harmonics only (no trend)
    tryCatch({
      X_circ <- matrix(1, nrow = n, ncol = 1)
      for(h in seq_len(n_harmonics)) {
        omega <- 2 * pi * h / period
        X_circ <- cbind(X_circ, cos(omega * time), sin(omega * time))
      }
      fit_circ <- lm(y ~ X_circ - 1)
      ss_resid_circ <- sum(residuals(fit_circ)^2)
      r_squared_C <- max(0, 1 - ss_resid_circ / ss_total)
    }, error = function(e) {
      r_squared_C <<- 0
    })

    # AUDIT 1.3: commonality, not two overlapping marginals. See fit_cosinor().
    # no rhythm, no rhythm-only model: the decomposition has one block
    if (n_harmonics < 1) r_squared_C <- NA_real_
    .cm <- dance_commonality(r_squared, r_squared_S, r_squared_C)
    unique_S <- .cm$unique_S
    unique_C <- .cm$unique_C
    shared_SC <- .cm$shared
    .pc <- dance_commonality_pct(.cm)
    percent_S <- .pc$unique_S
    percent_C <- .pc$unique_C
    percent_shared <- .pc$shared

    # which bounds, if any, this fit ended up sitting on
    .bh <- dance_bounds_hit(coefs, lower_bounds, upper_bounds)

    list(
      success = TRUE,
      # AUDIT (P0.5): what the amplitude bound actually did to this fit, and
      # whether any harmonic came out below the minimum the user asked for.
      # amplitude_min is reported, never imposed: forcing a flat subject up to
      # a floor would invent a rhythm.
      amp_bound_action = amp_bound_action,
      amplitude_below_min = if (use_bounds && is.finite(amplitude_min) &&
                                amplitude_min > 0 && length(amplitudes))
        which(amplitudes < amplitude_min) else integer(0),
      mesor = as.numeric(mesor),
      mesor_se = if(!is.na(mesor_se)) as.numeric(mesor_se) else NA,
      trend_type = trend_type,
      trend_params = trend_params,
      inertia_params = inertia_params,  # NEW: Sleep inertia parameters
      t_offset = t_offset,
      t_center = 0,
      amplitudes = amplitudes,
      amp_se = amp_se,
      acrophases = acrophases,
      acrophases_time = acrophases_time,
      acro_se = acro_se,
      acro_se_time = acro_se_time,
      coefs = coefs,
      se = se,
      vcov = NULL,
      r_squared = r_squared,
      adj_r_squared = r_squared,  # Approximate
      percent_rhythm = percent_rhythm,
      f_stat = f_stat,
      p_value = p_value,
      aic = aic,                        # Akaike Information Criterion
      aicc = aicc,                      # Corrected AIC for small samples
      bic = bic,                        # Bayesian Information Criterion
      loocv_rmse = loocv_rmse,          # genuine LOOCV when loocv_is_true_cv
      loocv_is_true_cv = loocv_is_true_cv,
      loocv_n_failed = loocv_n_failed,
      r_squared_S = r_squared_S,        # MARGINAL R² of trend-only model
      r_squared_C = r_squared_C,        # MARGINAL R² of harmonics-only model
      unique_S = unique_S,              # commonality: unique to Process S
      unique_C = unique_C,              # commonality: unique to Process C
      shared_SC = shared_SC,            # commonality: shared (may be negative)
      percent_S = percent_S,            # % of total R² UNIQUE to S
      percent_C = percent_C,            # % of total R² UNIQUE to C
      percent_shared = percent_shared,  # % of total R² shared
      ss_resid_trend_only = ss_resid_trend_only,
      ss_total = ss_total,
      ss_resid = ss_resid,
      bingham = bingham,                # elliptical joint CI per harmonic
      vcov_full = Vfull,
      converged = TRUE,
      convergence = conv_status,
      convergence_detail = conv_detail,
      # AUDIT 2.3: a fit sitting ON a bound is not an estimate -- it is the
      # optimiser being stopped by the constraint, and the standard error is
      # meaningless there. Reported per PARAMETER rather than as one logical,
      # because "tau ran to its ceiling" and "the amplitude hit its cap" are
      # different problems, and because a bound that catches most of the sample
      # is a badly chosen bound rather than a sample full of odd subjects.
      # Whether these fits are excluded is the user's choice, not this
      # function's: it only reports what happened.
      bounds_hit = .bh,
      n_bounds_hit = length(.bh),
      boundary_hit = length(.bh) > 0,
      bounds_lower = lower_bounds,
      bounds_upper = upper_bounds,
      fitted = fitted_vals,
      residuals = y - fitted_vals,
      time = time,
      y = y,
      period = period,
      n_harmonics = n_harmonics,
      n = n
    )
  }, error = function(e) {
    list(success = FALSE, message = paste("Result extraction failed:", e$message))
  })
}

  # Predict from cosinor model
  predict_cosinor <- function(fit, newtime = NULL, component = "total", include_trend_in_pred = TRUE) {
    if(is.null(newtime)) newtime <- fit$time
    period <- fit$period
    n_harmonics <- fit$n_harmonics
    coefs <- fit$coefs
    trend_type <- if(!is.null(fit$trend_type)) fit$trend_type else "none"
    
    # Handle legacy format (include_trend boolean)
    if(is.null(fit$trend_type) && isTRUE(fit$include_trend)) {
      trend_type <- "linear"
    }
    
    pred <- rep(coefs[1], length(newtime))  # intercept
    
    # Calculate trend component based on type
    if(include_trend_in_pred && trend_type != "none") {
      t_offset <- if(!is.null(fit$t_offset)) fit$t_offset else min(newtime)
      
      trend_val <- switch(trend_type,
                          "linear" = coefs[2] * newtime,
                          "log" = coefs[2] * log(newtime - t_offset + 1),
                          "exp_sat" = {
                            A_sat <- coefs["A_sat"]
                            tau <- coefs["tau"]
                            t_shifted <- newtime - t_offset
                            A_sat * (1 - exp(-t_shifted / tau))
                          },
                          rep(0, length(newtime))
      )
      pred <- pred + trend_val
    }
    
    # Determine coefficient offset based on trend type
    n_trend_coefs <- switch(trend_type,
                            "none" = 0, "linear" = 1, "log" = 1, "exp_sat" = 0, 0)
    coef_offset <- 1 + n_trend_coefs

    if(component == "total" || component == "all") {
      for(h in seq_len(n_harmonics)) {
        omega <- 2 * pi * h / period
        if(trend_type == "exp_sat") {
          beta_cos <- coefs[paste0("b_cos", h)]
          beta_sin <- coefs[paste0("b_sin", h)]
        } else {
          cos_idx <- coef_offset + 2 * (h - 1) + 1
          sin_idx <- coef_offset + 2 * (h - 1) + 2
          beta_cos <- coefs[cos_idx]
          beta_sin <- coefs[sin_idx]
        }
        pred <- pred + beta_cos * cos(omega * newtime) + beta_sin * sin(omega * newtime)
      }
    } else if(is.numeric(component) && component >= 1 && component <= n_harmonics) {
      h <- component
      omega <- 2 * pi * h / period
      if(trend_type == "exp_sat") {
        beta_cos <- coefs[paste0("b_cos", h)]
        beta_sin <- coefs[paste0("b_sin", h)]
      } else {
        cos_idx <- coef_offset + 2 * (h - 1) + 1
        sin_idx <- coef_offset + 2 * (h - 1) + 2
        beta_cos <- coefs[cos_idx]
        beta_sin <- coefs[sin_idx]
      }
      pred <- coefs[1] + beta_cos * cos(omega * newtime) + beta_sin * sin(omega * newtime)
    }
    
    return(pred)
  }
  
  # Get harmonic components separately
  get_harmonic_components <- function(fit, newtime = NULL) {
    if(is.null(newtime)) newtime <- fit$time
    period <- fit$period
    n_harmonics <- fit$n_harmonics
    coefs <- fit$coefs
    trend_type <- if(!is.null(fit$trend_type)) fit$trend_type else "none"
    
    # Handle legacy format
    if(is.null(fit$trend_type) && isTRUE(fit$include_trend)) {
      trend_type <- "linear"
    }
    
    t_offset <- if(!is.null(fit$t_offset)) fit$t_offset else min(newtime)
    
    # Determine coefficient offset
    n_trend_coefs <- switch(trend_type,
                            "none" = 0, "linear" = 1, "log" = 1, "exp_sat" = 0, 0)
    coef_offset <- 1 + n_trend_coefs
    
    components <- list()
    components$mesor <- rep(coefs[1], length(newtime))
    components$trend_type <- trend_type
    
    if(trend_type != "none") {
      # Compute trend component
      trend_val <- switch(trend_type,
                          "linear" = coefs[2] * newtime,
                          "log" = coefs[2] * log(newtime - t_offset + 1),
                          "exp_sat" = {
                            A_sat <- coefs["A_sat"]
                            tau <- coefs["tau"]
                            A_sat * (1 - exp(-(newtime - t_offset) / tau))
                          },
                          rep(0, length(newtime))
      )
      components$trend <- trend_val
    }

    for(h in seq_len(n_harmonics)) {
      omega <- 2 * pi * h / period
      if(trend_type == "exp_sat") {
        beta_cos <- coefs[paste0("b_cos", h)]
        beta_sin <- coefs[paste0("b_sin", h)]
      } else {
        cos_idx <- coef_offset + 2 * (h - 1) + 1
        sin_idx <- coef_offset + 2 * (h - 1) + 2
        beta_cos <- coefs[cos_idx]
        beta_sin <- coefs[sin_idx]
      }
      components[[paste0("harmonic_", h)]] <- beta_cos * cos(omega * newtime) +
        beta_sin * sin(omega * newtime)
    }

    components$total <- predict_cosinor(fit, newtime)
    return(components)
  }
  
  # Predict curve from mean coefficients (for group/population means with all harmonics)
  predict_from_coefs <- function(coefs, time_vec, period, n_harmonics, trend_type = "none", 
                                 t_offset = 0, t_center = 0) {
    # Handle legacy boolean format
    if(is.logical(trend_type)) {
      trend_type <- if(trend_type) "linear" else "none"
    }
    
    # coefs format: c(mesor, [trend_coefs...], beta_cos_1, beta_sin_1, ...)
    pred <- rep(coefs[1], length(time_vec))  # intercept
    
    # Determine trend offset
    n_trend_coefs <- switch(as.character(trend_type),
                            "none" = 0, "linear" = 1, "log" = 1, "exp_sat" = 2, 0)
    coef_offset <- 1 + n_trend_coefs
    
    # Add trend based on type
    if(trend_type != "none" && trend_type != FALSE) {
      trend_val <- switch(as.character(trend_type),
                          "linear" = coefs[2] * time_vec,
                          "log" = coefs[2] * log(time_vec - t_offset + 1),
                          "exp_sat" = coefs[2] * (1 - exp(-(time_vec - t_offset) / coefs[3])),  # A_sat * (1 - exp(-t/tau))
                          rep(0, length(time_vec))
      )
      pred <- pred + trend_val
    }
    
    for(h in seq_len(n_harmonics)) {
      omega <- 2 * pi * h / period
      beta_cos <- coefs[coef_offset + 2 * h - 1]
      beta_sin <- coefs[coef_offset + 2 * h]
      pred <- pred + beta_cos * cos(omega * time_vec) + beta_sin * sin(omega * time_vec)
    }
    return(pred)
  }
  
  # Get trend value at a specific time point
  get_trend_value <- function(trend_type, trend_params, time_vec, t_offset = 0) {
    if(trend_type == "none" || is.null(trend_params) || length(trend_params) == 0) {
      return(rep(0, length(time_vec)))
    }
    
    switch(trend_type,
           "linear" = trend_params$trend_linear$coef * time_vec,
           "log" = trend_params$trend_log$coef * log(time_vec - t_offset + 1),
           "exp_sat" = {
             A_sat <- trend_params$A_sat$coef
             tau <- trend_params$tau$coef
             A_sat * (1 - exp(-(time_vec - t_offset) / tau))
           },
           rep(0, length(time_vec))
    )
  }
  
  # Get human-readable trend label
  get_trend_label <- function(trend_type, prefix = "") {
    label <- switch(trend_type,
                    "linear" = "Linear Trend",
                    "log" = "Log Trend",
                    "exp_sat" = "Exp. Saturation",
                    trend_type
    )
    if(nchar(prefix) > 0) paste(label, prefix) else label
  }
  
  # Helper: Get mean trend coefficients from individual parameters for building coef vectors
  # Returns a vector of trend coefficients to append to mesor for predict_from_coefs
  get_mean_trend_coefs <- function(params, trend_type) {
    if(trend_type == "none") return(numeric(0))
    
    if(trend_type == "linear" && "trend_linear" %in% names(params)) {
      return(mean(params$trend_linear, na.rm = TRUE))
    } else if(trend_type == "log" && "trend_log" %in% names(params)) {
      return(mean(params$trend_log, na.rm = TRUE))
    } else if(trend_type == "exp_sat") {
      coefs <- numeric(0)
      if("A_sat" %in% names(params)) coefs <- c(coefs, mean(params$A_sat, na.rm = TRUE))
      if("tau" %in% names(params)) coefs <- c(coefs, mean(params$tau, na.rm = TRUE))
      return(coefs)
    }
    return(numeric(0))
  }
  
  # Helper: Check if trend columns exist in params
  has_trend_params <- function(params, trend_type) {
    if(trend_type == "none") return(FALSE)
    if(trend_type == "linear") return("trend_linear" %in% names(params))
    if(trend_type == "log") return("trend_log" %in% names(params))
    if(trend_type == "exp_sat") return("A_sat" %in% names(params) || "tau" %in% names(params))
    return(FALSE)
  }
  
  # Helper: Get the primary trend column name for a given trend_type
  get_trend_col <- function(trend_type) {
    switch(trend_type,
           "linear" = "trend_linear",
           "log" = "trend_log",
           "exp_sat" = "A_sat",
           NULL)
  }
  
  # Helper: Compute trend line values for plotting
  compute_trend_line <- function(params, trend_type, time_vec, t_offset = 0) {
    if(trend_type == "none" || !has_trend_params(params, trend_type)) {
      return(NULL)
    }

    mesor <- mean(params$mesor, na.rm = TRUE)

    if(trend_type == "linear" && "trend_linear" %in% names(params)) {
      slope <- mean(params$trend_linear, na.rm = TRUE)
      return(mesor + slope * time_vec)
    } else if(trend_type == "log" && "trend_log" %in% names(params)) {
      slope <- mean(params$trend_log, na.rm = TRUE)
      return(mesor + slope * log(time_vec - t_offset + 1))
    } else if(trend_type == "exp_sat" && "A_sat" %in% names(params) && "tau" %in% names(params)) {
      A_sat <- mean(params$A_sat, na.rm = TRUE)
      tau <- mean(params$tau, na.rm = TRUE)
      return(mesor + A_sat * (1 - exp(-(time_vec - t_offset) / tau)))
    }
    return(NULL)
  }

  # ==============================================================================
  # MAIN HARMONIC REGRESSION EVENT HANDLER
  # ==============================================================================
  
  # AUDIT (P15.2). The help text under the nested-model checkbox was written by
  # hand and said "trend in {none, linear, saturating} x harmonics in {1,2,3} ...
  # 9 fits per subject". None of that survived P14: the set follows the harmonic
  # count, and the logarithmic trend was added. Rendering it from the same
  # function that builds the set is the only version that cannot go stale.
  output$harmonic_model_selection_help <- renderUI({
    # the candidate space reaches the slider's harmonic count even when the
    # model being run is trend-only (the run handler does the same)
    k  <- max(1L, suppressWarnings(as.integer(input$n_harmonics %||% 1L)))
    ms <- dance_cosinor_model_set(k)
    mixed <- identical(input$harmonic_approach %||% "mixed", "mixed")
    helpText(HTML(sprintf(
      paste0("Compares every <b>structure</b>: the intercept-only model, each trend alone ",
             "(linear, logarithmic, saturating), the rhythm alone and each trend with the ",
             "rhythm, with the <b>cumulative</b> harmonic sets up to the %d on the slider ",
             "&mdash; %s &mdash; and reports &Delta;AICc with Akaike weights. Harmonics are ",
             "cumulative, so H1&ndash;H2 contains harmonics 1 <i>and</i> 2. %s ",
             "<b>Slow:</b> %d candidate models."),
      k, paste(vapply(ms, function(m) m$label, character(1)), collapse = ", "),
      if (mixed) paste("Mixed-effects: each candidate is fitted by maximum likelihood (not REML,",
                       "whose likelihoods are not comparable across fixed effects), with its own",
                       "random-effects structure; a profiled tau counts as a parameter.")
      else "Two-stage: each candidate per participant, AICc averaged over the participants fitted by every one.",
      length(ms))))
  })

  observeEvent(input$run_harmonic, {
    req(values$data)
    
    showNotification("Running Harmonic Regression...", type = "message", duration = 2)
    
    tryCatch({
      # Check if smoothed data is available
      # ======================================================================
      # AUDIT 2.1: fitting on FDA-smoothed data invalidates the fit statistics
      #
      # This used to be an unconditional "use the smoothed matrix if one
      # exists". The user had no say, and the report said only that the data
      # were smoothed, without saying what that costs. Smoothing removes
      # independent noise and induces residual autocorrelation, so R² is
      # inflated, a held-out point is partly reconstructed from its neighbours
      # (making LOOCV optimistic), and the zero-amplitude F test is
      # anticonservative. The "95.3% significant rhythms" figure is an upper
      # bound, not an estimate.
      #
      # THE CHOICE IS GONE, AND IT ALWAYS RUNS ON RAW OBSERVATIONS.
      #
      # Cosinor is a regression on the observations: it handles missing and
      # unequally spaced data natively, so smoothing first buys nothing here and
      # costs a great deal. Interpolating removes independent noise and induces
      # residual autocorrelation, so R-squared is inflated, LOOCV is optimistic
      # (a held-out point is partly rebuilt from its neighbours) and the
      # zero-amplitude F test is anticonservative. The option existed with a
      # warning attached, which makes a reader responsible for not choosing the
      # wrong one; removing it is the honest version of that warning.
      # ======================================================================
      Y <- values$data
      # THE SCALE (server/08m_helpers_scale.R): the user's choice, applied here
      # once, so every fit, test, bound and table below is on that scale
      scale <- dance_scale_spec(input$harmonic_scale %||% "original", input$harmonic_log_offset %||% 0)
      sa <- dance_scale_apply(Y, scale)
      if (!isTRUE(sa$ok)) { showNotification(sa$message, type = "error", duration = 15); return() }
      Y <- sa$Y
      # WHICH ESTIMATOR. Everything downstream reads mod$approach and shows the
      # output of that estimator only. The per-participant fits below run under
      # both approaches: under mixed-effects they are not displayed, but they
      # are the same cheap OLS pass and keep the model object one shape for the
      # export and the report.
      approach <- input$harmonic_approach %||% "mixed"
      n_subjects <- nrow(Y)
      n_time <- ncol(Y)
      period <- input$harmonic_period
      # the model structure decides both: no trend for a rhythm-only model,
      # no harmonics for a trend-only model
      n_harmonics <- harmonic_eff_K()
      trend_type <- harmonic_eff_trend()
      
      # Calculate number of trend parameters
      n_trend_params <- switch(trend_type,
                               "none" = 0, "linear" = 1, "log" = 1, "exp_sat" = 2, 0)
      
      # Diagnostic: Check data type and dimensions
      cat(sprintf("Data diagnostics: %d subjects × %d time points, type=%s, trend=%s\n", 
                  n_subjects, n_time, typeof(Y), trend_type))
      
      # Check for NAs in the data
      na_counts <- apply(Y, 1, function(row) sum(is.na(row)))
      valid_counts <- n_time - na_counts
      subjects_with_nas <- sum(na_counts > 0)
      subjects_all_na <- sum(na_counts == n_time)
      
      if(subjects_all_na > 0) {
        all_na_subjects <- which(na_counts == n_time)
        showNotification(
          sprintf("ERROR: %d subjects have ALL missing values (subjects: %s). Check data selection!", 
                  subjects_all_na, paste(head(all_na_subjects, 10), collapse=", ")),
          type = "error", duration = 15)
        cat(sprintf("Subjects with all NA: %s\n", paste(all_na_subjects, collapse=", ")))
        
        # Show sample of data for first all-NA subject
        if(length(all_na_subjects) > 0) {
          cat(sprintf("First all-NA subject (%d) data sample: %s\n", 
                      all_na_subjects[1], 
                      paste(head(Y[all_na_subjects[1], ], 10), collapse=", ")))
        }
      } else if(subjects_with_nas > 0) {
        # NOT a reason to smooth first: the cosinor uses the observations that
        # are present, which is what makes interpolation unnecessary here.
        showNotification(
          sprintf("%d subjects have missing values. The cosinor uses the observations present for each subject.", 
                  subjects_with_nas),
          type = "message", duration = 8)
      }
      
      # Check if we have enough data points for the requested harmonics
      min_required <- 2 * n_harmonics + 2 + n_trend_params
      max_safe_harmonics <- floor((n_time - 2 - n_trend_params) / 2)
      
      if(n_time < min_required) {
        showNotification(
          sprintf("Error: %d harmonics require at least %d time points. You have %d. Maximum safe: %d harmonics.", 
                  n_harmonics, min_required, n_time, max_safe_harmonics),
          type = "error", duration = 10)
        return()
      }
      
      if(n_harmonics > max_safe_harmonics) {
        showNotification(
          sprintf("Warning: Using %d harmonics with only %d time points may cause overfitting. Consider reducing to %d harmonics.", 
                  n_harmonics, n_time, max_safe_harmonics),
          type = "warning", duration = 8)
      }
      
      # Determine time variable
      original_times <- NULL
      wrap_applied <- FALSE
      
      if(input$harmonic_time_var == "_shared_") {
        # MERGED APP: the shared import step already parsed real clock hours
        # from the column names into values$time_clock (03_helpers_clock.R).
        # Use those, so this tab and the manual-entry route agree.
        if(is.null(values$time_clock) || length(values$time_clock) != n_time) {
          showNotification(
            "No shared clock times available: the column names did not yield hours in [0, 24). Use 'Specify times manually'.",
            type = "error", duration = 10)
          return()
        }
        original_times <- as.numeric(values$time_clock)
        # parsed as hours of the day, so a midnight crossing is unwrapped here
        .uw <- dance_unwrap_clock(original_times)
        time_vec <- .uw$times
        wrap_applied <- .uw$wrapped
        if (wrap_applied)
          showNotification(paste0("Midnight crossing(s) in the clock times: each time earlier than ",
                                  "the one before it was moved 24 h later. Adjusted times: ",
                                  paste(round(time_vec, 1), collapse = ", ")),
                           type = "message", duration = 6)

      } else if(input$harmonic_time_var == "_index_") {
        # Use column indices scaled to period (assumes equal spacing!)
        time_vec <- seq(0, period * (n_time - 1) / n_time, length.out = n_time)
        original_times <- time_vec
        showNotification("Using equally-spaced time points. If your data has unequal spacing, use 'Specify times manually'.", 
                         type = "warning", duration = 5)
        
      } else if(input$harmonic_time_var == "_manual_") {
        # Parse manual time input
        manual_input <- input$harmonic_manual_times
        if(is.null(manual_input) || nchar(trimws(manual_input)) == 0) {
          showNotification("Please enter time values!", type = "error")
          return()
        }
        
        # Parse comma-separated values
        time_vec <- tryCatch({
          vals <- as.numeric(unlist(strsplit(gsub(" ", "", manual_input), ",")))
          if(any(is.na(vals))) stop("Non-numeric values")
          vals
        }, error = function(e) {
          showNotification("Could not parse time values. Use comma-separated numbers (e.g., 8,9,10,11,12,14,16,18,20).", 
                           type = "error")
          return(NULL)
        })
        
        if(is.null(time_vec)) return()
        
        if(length(time_vec) != n_time) {
          showNotification(paste0("Number of time values (", length(time_vec), 
                                  ") must match number of columns (", n_time, ")!"), 
                           type = "error")
          return()
        }
        
        # Detect wrap-around: a time smaller than the previous one is a midnight
        # crossing, 8,9,...,22,23,0,2,4,6 -> 8,9,...,22,23,24,26,28,30. 24 h,
        # not one period: these are clock times, and a 12 h period does not
        # make the clock wrap at noon.
        original_times <- time_vec
        .uw <- dance_unwrap_clock(time_vec)
        time_vec <- .uw$times
        wrap_applied <- .uw$wrapped
        if(wrap_applied) {
          showNotification(paste0("Detected wrap-around at midnight. Adjusted times: ", 
                                  paste(round(time_vec, 1), collapse=", ")), 
                           type = "message", duration = 5)
        } else {
          showNotification(paste("Using manual time points:", paste(round(time_vec, 1), collapse=", ")), 
                           type = "message", duration = 3)
        }
        
      } else {
        # Use selected covariate column
        time_vec <- values$covariates[[input$harmonic_time_var]]
        original_times <- time_vec
        wrap_applied <- FALSE
        if(length(time_vec) != n_time || any(!is.finite(time_vec))) {
          # REFUSED, not replaced: this used to fall back to equally spaced
          # times with a passing warning, so the fit ran on times nobody chose
          showNotification(sprintf(paste(
            "'%s' has %d value(s) for %d time columns%s, so it cannot be the time of",
            "each column. Choose the clock times parsed at import, or enter the times."),
            input$harmonic_time_var, length(time_vec), n_time,
            if (length(time_vec) == n_time) " (some missing)" else ""),
            type = "error", duration = 12)
          return()
        } else {
          # the same midnight rule as the other routes
          .uw <- dance_unwrap_clock(time_vec)
          time_vec <- .uw$times
          wrap_applied <- .uw$wrapped
          if(wrap_applied) {
            showNotification(paste0("Detected midnight crossing(s), unwrapped by 24 h. Adjusted times: ", 
                                    paste(round(time_vec, 1), collapse=", ")), 
                             type = "message", duration = 5)
          }
        }
      }
      
      # Check for potential issues with time values
      if(max(time_vec) > period * 1.5 && !wrap_applied) {
        # nothing is wrapped or folded: the times are used as elapsed hours
        showNotification(paste0("Note: the times run to ", round(max(time_vec), 1),
                                " h, more than 1.5 periods of ", period, " h. They are used as ",
                                "given, as elapsed hours; nothing is wrapped."),
                         type = "message", duration = 5)
      }
      
      # The per-participant fits, their parameter table and the inclusion rule
      # are dance_ts_fit_all() and dance_ts_gate() (server/08h), the functions
      # the exported script calls too.
      
      # ======================================================================
      # AUDIT 1.4.3 + 2.2: the time origin
      #
      # As shipped, the two halves of the model use DIFFERENT origins:
      # fit_cosinor_nonlinear() builds the trend on (t - min(t)) while the
      # harmonics run on raw t. The constant is therefore the intercept of a
      # model with two anchors and is interpretable as neither "the value at
      # midnight" nor "the value at the first observation".
      #
      # time_origin = "first_observation" shifts BOTH halves to the first
      # observation, which is what makes the intercept mean something and what
      # improves the conditioning: over t in [8, 30] the saturating term is
      # nearly collinear with the constant, and re-anchoring removes the part of
      # that collinearity which is pure offset.
      #
      # Default is "midnight" -- the current behaviour -- so nothing downstream
      # changes unless the user asks for it.
      # ======================================================================
      # ALWAYS the first observation. The midnight origin was kept "for
      # continuity with earlier runs"; it put the trend and the harmonics on two
      # different anchors and made the intercept the value at neither. There is
      # no analysis that needs it, so it is not offered.
      # Optionally a clock time BEFORE the first observation (e.g. wake time):
      # the intercept and the trend are then anchored there, and every window
      # quantity is still taken over the sampled window. dance_time_origin()
      # (server/08_helpers_cosinor.R), the function the exported script calls.
      origin_clock <- NULL
      if (identical(input$harmonic_origin %||% "first", "clock")) {
        origin_clock <- dance_parse_clock_hours(input$harmonic_origin_clock)
        if (!is.finite(origin_clock)) {
          showNotification(paste("The time origin must be a clock time such as 08:00",
                                 "(or decimal hours, 0 to 24)."), type = "error", duration = 10)
          return()
        }
      }
      .org <- dance_time_origin(time_vec, origin_clock)
      time_origin <- .org$mode
      origin_shift <- .org$shift
      time_vec_model <- time_vec - origin_shift

      # Store time offsets for prediction: the trend is anchored at model time
      # 0, the origin (the first observation unless an earlier origin was set)
      t_offset_global <- 0
      t_center_global <- mean(time_vec_model)

      # Read parameter bounding options from UI
      use_bounds <- isTRUE(input$harmonic_use_bounds)
      mesor_min <- if(use_bounds) input$harmonic_mesor_min else NA
      mesor_max <- if(use_bounds) input$harmonic_mesor_max else NA
      amplitude_min <- if(use_bounds) input$harmonic_amplitude_min else 0
      amplitude_max <- if(use_bounds) input$harmonic_amplitude_max else NA
      A_sat_min <- if(use_bounds) input$harmonic_A_sat_min else NA
      A_sat_max <- if(use_bounds) input$harmonic_A_sat_max else NA
      # TAU (saturating trend), set under Model Specification: a range every
      # estimate of tau stays inside, or one value every fit holds. It used to
      # be bounded only behind "Enable Parameter Bounding", which also bounds
      # the intercept and the amplitudes -- otherwise anywhere from 0.5 h to
      # five times the recording, and unbounded in the optimiser's last retry.
      tau_in <- harmonic_tau_inputs()
      if (identical(trend_type, "exp_sat")) {
        # the same check the inline message makes as the setting is typed
        .tp <- harmonic_tau_problem(tau_in, identical(approach, "mixed"))
        if (!is.null(.tp)) {
          showNotification(.tp, type = "error", duration = 10)
          return()
        }
      }
      tau_min <- if (tau_in$range_ok) tau_in$lo else 0.5
      tau_max <- if (tau_in$range_ok) tau_in$hi else NA
      tau_fixed <- if (identical(trend_type, "exp_sat") && identical(tau_in$mode, "fixed"))
        tau_in$value else NA

      if(use_bounds) {
        bounds_msg <- sprintf("Using parameter bounds: intercept [%.2f, %.2f], Amplitude [%.2f, %.2f]",
                              ifelse(is.na(mesor_min), -Inf, mesor_min),
                              ifelse(is.na(mesor_max), Inf, mesor_max),
                              amplitude_min,
                              ifelse(is.na(amplitude_max), Inf, amplitude_max))

        if(trend_type == "exp_sat") {
          bounds_msg <- paste0(bounds_msg,
                               sprintf(", A_sat [%.2f, %.2f], τ [%.2f, %.2f]",
                                       ifelse(is.na(A_sat_min), -Inf, A_sat_min),
                                       ifelse(is.na(A_sat_max), Inf, A_sat_max),
                                       tau_min,
                                       ifelse(is.na(tau_max), Inf, tau_max)))
        }

        showNotification(bounds_msg, type = "message", duration = 5)
      }

      .ts <- withProgress(message = 'Fitting individual cosinor models...', value = 0,
        dance_ts_fit_all(Y, time_vec_model, period = period, n_harmonics = n_harmonics,
                         trend_type = trend_type, use_bounds = use_bounds,
                         mesor_min = mesor_min, mesor_max = mesor_max,
                         amplitude_min = amplitude_min, amplitude_max = amplitude_max,
                         A_sat_min = A_sat_min, A_sat_max = A_sat_max,
                         tau_min = tau_min, tau_max = tau_max, tau_fixed = tau_fixed,
                         t_origin = 0, progress = function(i, n) setProgress(i / n)))
      individual_fits <- .ts$fits
      individual_params <- .ts$params
      failed_fits <- .ts$failed

      # Report failed fits
      if(length(failed_fits) > 0) {
        n_failed <- length(failed_fits)
        min_required <- 2 * n_harmonics + 1 + n_trend_params + 1
        
        failed_subjects <- sapply(failed_fits, function(x) x$subject)
        failed_nvalid <- sapply(failed_fits, function(x) x$n_valid)
        
        # the REASON for each, not a point count every one of them may meet
        msg <- dance_ts_failure_text(failed_fits, Y, min_required,
                                     mixed = identical(approach, "mixed"))
        
        showNotification(msg, type = "warning", duration = 10)
      }
      
      # Population-mean statistics (always calculated)
      pop_mean_fit <- NULL
      group_fits <- NULL

      # ========================================================================
      # AUDIT 2.3: convergence gate
      #
      # "Successfully fitted: 1305 / 1305" alongside an R² range starting at
      # 0.060 was not a coincidence: nls with warnOnly = TRUE RETURNS a fit at
      # the iteration limit instead of erroring, so every non-converged
      # optimisation was counted as a success and averaged into the population
      # parameters. The fitters now report convergence honestly; here we act on
      # it. Non-converged fits and fits pinned to a parameter bound are excluded
      # from every population summary, and the counts are carried into the
      # report so the exclusion is visible rather than silent.
      # ========================================================================
      # Non-converged fits never enter; fits on a bound do or do not, as the
      # user chose (default: they do, with the bounds tabled); fewer than 3
      # passing fits relaxes the gate, and the audit says so.
      all_params <- individual_params
      .gate <- dance_ts_gate(all_params, individual_fits, n_attempted = n_subjects,
                             include_boundary = isTRUE(input$harmonic_include_boundary %||% TRUE),
                             subject_ids = values$subject_ids)
      fit_audit <- .gate$fit_audit
      if (isTRUE(fit_audit$gate_relaxed))
        showNotification(
          sprintf("Only %d of %d fits pass the current gate; population summaries fall back to all returned fits. Treat them as provisional.",
                  fit_audit$n_passing, nrow(all_params)),
          type = "warning", duration = 15)
      individual_params <- all_params[.gate$keep, , drop = FALSE]

      # Always calculate population mean parameters (vector averaging for circular data)
      {
        # Calculate population mean parameters (vector averaging for circular data)
        mean_mesor <- mean(individual_params$mesor, na.rm = TRUE)
        
        # Vector average for amplitude and acrophase (first harmonic for primary
        # stats). A trend-only model has no harmonic: every rhythm summary is NA
        # and no circular statistic is computed.
        mean_amplitude <- mean_acrophase_rad <- mean_acrophase_time <- NA_real_
        rayleigh_z <- rayleigh_p <- r_bar <- circ_var <- circ_sd <- NA_real_
        r_bar_unweighted <- r_bar_weighted <- NA_real_
        n_valid <- nrow(individual_params)
        if (n_harmonics >= 1) {
          x_components <- individual_params$amplitude_1 * cos(individual_params$acrophase_rad_1)
          y_components <- individual_params$amplitude_1 * sin(individual_params$acrophase_rad_1)
        
          mean_x <- mean(x_components, na.rm = TRUE)
          mean_y <- mean(y_components, na.rm = TRUE)
        
          mean_amplitude <- sqrt(mean_x^2 + mean_y^2)
          mean_acrophase_rad <- atan2(mean_y, mean_x)
          if(mean_acrophase_rad < 0) mean_acrophase_rad <- mean_acrophase_rad + 2 * pi
          # MODEL-elapsed hours. phi_to_hours() is the single conversion; the
          # clock origin is added only at display, by dance_acrophase_label().
          mean_acrophase_time <- phi_to_hours(mean_acrophase_rad, period, 1)
        
          # ====================================================================
          # AUDIT 1.2: the Rayleigh test runs on UNIT vectors
          #
          # This block used to compute
          #     r_bar <- mean_amplitude / mean(amplitude_1)
          # which is |Sum A e^{i phi}| / Sum A -- the AMPLITUDE-WEIGHTED resultant
          # (0.824 in the reported output) -- and fed it to Z = n * r^2, giving
          # Z = 886.5. The Rayleigh test is defined on unit vectors (Mardia & Jupp
          # 2000; Berens 2009), whose resultant was 0.789 and whose Z is 812.3.
          # The same report printed both numbers, in different blocks, for the
          # same acrophases.
          #
          # dance_resultants() now returns both, under names that cannot be
          # confused, and only the unweighted one reaches dance_rayleigh(). The
          # amplitude-weighted vector mean stays the population estimator: that
          # part was always correct.
          # ====================================================================
          res1 <- dance_resultants(individual_params$acrophase_rad_1,
                                 individual_params$amplitude_1)
          n_valid <- res1$n
          r_bar_unweighted <- res1$r_unweighted
          r_bar_weighted   <- res1$r_weighted
          ray <- dance_rayleigh(r_bar_unweighted, n_valid)
          rayleigh_z <- ray$Z
          rayleigh_p <- ray$p

          # circular dispersion is defined on the unweighted resultant
          r_bar <- r_bar_unweighted        # kept for downstream compatibility
          circ_var <- 1 - r_bar_unweighted
          circ_sd <- res1$circ_sd_rad
        }

        # per-harmonic resultants, for the report
        resultants <- lapply(seq_len(n_harmonics), function(h) {
          rr <- dance_resultants(individual_params[[paste0("acrophase_rad_", h)]],
                               individual_params[[paste0("amplitude_", h)]])
          if(is.null(rr)) return(NULL)
          rr$rayleigh <- dance_rayleigh(rr$r_unweighted, rr$n)
          rr$harmonic <- h
          rr$circ_sd_hours <- phi_to_hours(rr$circ_sd_rad, period, h)
          rr
        })
        
        # Store mean coefficients for ALL harmonics (for proper multi-harmonic curve plotting)
        # Format: [mesor, (trend coefs if trend), beta_cos_1, beta_sin_1, ...]
        mean_coefs <- c(mean_mesor)
        
        # Add mean trend coefficient(s) based on trend type
        trend_coefs <- get_mean_trend_coefs(individual_params, trend_type)
        if(length(trend_coefs) > 0) {
          mean_coefs <- c(mean_coefs, trend_coefs)
        }
        
        mean_amplitudes <- numeric(n_harmonics)
        mean_acrophases_rad <- numeric(n_harmonics)
        mean_acrophases_time <- numeric(n_harmonics)
        
        for(h in seq_len(n_harmonics)) {
          beta_cos_col <- paste0("beta_cos_", h)
          beta_sin_col <- paste0("beta_sin_", h)
          amp_col <- paste0("amplitude_", h)
          acro_col <- paste0("acrophase_rad_", h)
          
          # Mean of raw coefficients (for curve reconstruction)
          mean_beta_cos <- mean(individual_params[[beta_cos_col]], na.rm = TRUE)
          mean_beta_sin <- mean(individual_params[[beta_sin_col]], na.rm = TRUE)
          mean_coefs <- c(mean_coefs, mean_beta_cos, mean_beta_sin)
          
          # Vector-averaged amplitude and acrophase
          x_h <- individual_params[[amp_col]] * cos(individual_params[[acro_col]])
          y_h <- individual_params[[amp_col]] * sin(individual_params[[acro_col]])
          mean_amplitudes[h] <- sqrt(mean(x_h, na.rm = TRUE)^2 + mean(y_h, na.rm = TRUE)^2)
          acro_h <- atan2(mean(y_h, na.rm = TRUE), mean(x_h, na.rm = TRUE))
          if(acro_h < 0) acro_h <- acro_h + 2 * pi
          mean_acrophases_rad[h] <- acro_h
          mean_acrophases_time[h] <- phi_to_hours(acro_h, period, h)   # model-elapsed
        }
        
        # Also compute arithmetic means of individual parameters
        indiv_means <- list(
          mesor = mean(individual_params$mesor, na.rm = TRUE),
          mesor_sd = sd(individual_params$mesor, na.rm = TRUE)
        )

        # ====================================================================
        # AUDIT 1.1 (root cause): the trend parameters were NEVER put in here
        #
        # The pooled fitted-equation builder read pop$indiv_means$A_sat / $tau /
        # $trend_linear / $trend_log. None of those keys was ever created, so the
        # trend branch was dead for EVERY trend type and the pooled equation
        # printed the model without its homeostatic term -- under-predicting by
        # about 20 units everywhere -- while the header, the symbolic equation
        # and all four group equations included it.
        #
        # The group builder read a different structure (g$trend_params), which
        # is why only the pooled line was wrong. Both call sites now go through
        # dance_format_equation(); this fills the gap the pooled one was reading
        # from, so the two agree by construction rather than by coincidence.
        # ====================================================================
        for(tc in c("trend_linear", "trend_log", "A_sat", "tau")) {
          if(tc %in% names(individual_params)) {
            indiv_means[[tc]] <- mean(individual_params[[tc]], na.rm = TRUE)
            indiv_means[[paste0(tc, "_sd")]] <- sd(individual_params[[tc]], na.rm = TRUE)
          }
        }
        for(h in seq_len(n_harmonics)) {
          indiv_means[[paste0("amplitude_", h)]] <- mean(individual_params[[paste0("amplitude_", h)]], na.rm = TRUE)
          indiv_means[[paste0("amplitude_", h, "_sd")]] <- sd(individual_params[[paste0("amplitude_", h)]], na.rm = TRUE)
          indiv_means[[paste0("acrophase_time_", h)]] <- mean(individual_params[[paste0("acrophase_time_", h)]], na.rm = TRUE)
          indiv_means[[paste0("acrophase_time_", h, "_sd")]] <- sd(individual_params[[paste0("acrophase_time_", h)]], na.rm = TRUE)
        }

        # Add model selection metrics (if columns exist)
        if("aic" %in% names(individual_params)) {
          indiv_means$aic <- mean(individual_params$aic, na.rm = TRUE)
          indiv_means$aic_sd <- sd(individual_params$aic, na.rm = TRUE)
          indiv_means$aicc <- mean(individual_params$aicc, na.rm = TRUE)
          indiv_means$aicc_sd <- sd(individual_params$aicc, na.rm = TRUE)
          indiv_means$bic <- mean(individual_params$bic, na.rm = TRUE)
          indiv_means$bic_sd <- sd(individual_params$bic, na.rm = TRUE)
          indiv_means$loocv_rmse <- mean(individual_params$loocv_rmse, na.rm = TRUE)
          indiv_means$loocv_rmse_sd <- sd(individual_params$loocv_rmse, na.rm = TRUE)
        }

        # Add variance decomposition statistics (if columns exist)
        if("r_squared_S" %in% names(individual_params) && "r_squared_C" %in% names(individual_params)) {
          indiv_means$r_squared_S <- mean(individual_params$r_squared_S, na.rm = TRUE)
          indiv_means$r_squared_S_sd <- sd(individual_params$r_squared_S, na.rm = TRUE)
          indiv_means$r_squared_C <- mean(individual_params$r_squared_C, na.rm = TRUE)
          indiv_means$r_squared_C_sd <- sd(individual_params$r_squared_C, na.rm = TRUE)
          indiv_means$percent_S <- mean(individual_params$percent_S, na.rm = TRUE)
          indiv_means$percent_S_sd <- sd(individual_params$percent_S, na.rm = TRUE)
          indiv_means$percent_C <- mean(individual_params$percent_C, na.rm = TRUE)
          indiv_means$percent_C_sd <- sd(individual_params$percent_C, na.rm = TRUE)
        }

        # AUDIT 1.3: the commonality partition, averaged across subjects. Because
        # each subject's three parts sum to that subject's total R², the means
        # also sum to the mean total R² -- which is the property the old
        # "proportions" (30.8% + 93.9% = 124.7%) could never have.
        for(cc in c("unique_S", "unique_C", "shared_SC",
                    "percent_S", "percent_C", "percent_shared")) {
          if(cc %in% names(individual_params)) {
            indiv_means[[cc]] <- mean(individual_params[[cc]], na.rm = TRUE)
            indiv_means[[paste0(cc, "_sd")]] <- sd(individual_params[[cc]], na.rm = TRUE)
          }
        }
        indiv_means$r_squared <- mean(individual_params$r_squared, na.rm = TRUE)
        
        # ====================================================================
        # AUDIT 1.4: what the report called the time-averaged midline level is not a MESOR
        #
        # mean_mesor is the arithmetic mean of the fitted CONSTANT term. In a
        # model with a trend that constant is not the rhythm-adjusted mean: it
        # is the intercept of a model whose trend is anchored at t_offset (the
        # first observation, because fit_cosinor_nonlinear builds the trend on
        # t - min(t)) while the harmonics are anchored at t = 0. Two origins,
        # one constant. Calling it "MESOR" made a 27.70 look like a central
        # value when the data over the window average near 44.
        #
        # The MESOR proper (Cornelissen 2014) is the rhythm-adjusted mean: the
        # time-average of the non-oscillating part across the observation
        # window. Computed by integration below, and reported under that name;
        # the constant is reported as the intercept, under ITS name.
        # ====================================================================
        # the window on the MODEL axis, where the trend is anchored (t = 0 at the
        # first observation). It was taken from the clock axis, so the trend was
        # integrated over [first clock hour, last clock hour] -- 8 to 33 instead
        # of 0 to 25 for a recording starting at 08:00 -- whenever the first
        # observation was not at midnight.
        t_lo <- min(time_vec_model, na.rm = TRUE); t_hi <- max(time_vec_model, na.rm = TRUE)
        pop_trend_coefs <- switch(as.character(trend_type),
          "linear"  = c(indiv_means$trend_linear %||% NA_real_),
          "log"     = c(indiv_means$trend_log %||% NA_real_),
          "exp_sat" = c(indiv_means$A_sat %||% NA_real_, indiv_means$tau %||% NA_real_),
          numeric(0))
        # THE MESOR OF THE SAMPLE is the mean of the participants' own time-averaged midline levels --
        # the population-mean cosinor's estimator, and the quantity the group
        # tests compare. The MESOR of the mean parameters is kept beside it: for
        # linear and log trends the two are equal, but the saturating trend is
        # nonlinear in tau, so plugging the mean tau into it is not the mean of
        # the participants' MESORs (1-2 response units apart on the simulated
        # design in tests/traj_levels_app_test.R).
        ram_of_mean_coefs <- dance_rhythm_adjusted_mean(
          mean_mesor, trend_type, pop_trend_coefs, t_lo, t_hi, t_offset_global)
        rhythm_adjusted_mean <- if (identical(as.character(trend_type), "none")) mean_mesor else {
          .m <- suppressWarnings(mean(individual_params$mesor_adj, na.rm = TRUE))
          if (is.finite(.m)) .m else ram_of_mean_coefs
        }
        trend_change_mean <- if (identical(as.character(trend_type), "none")) 0 else
          suppressWarnings(mean(individual_params$trend_change %||% NA_real_, na.rm = TRUE))
        # how much of the oscillation leaks into the window mean, which is only
        # exactly zero over a whole number of periods (here 22 h of a 24 h cycle)
        # (none without harmonics: the trend-only model has no oscillation)
        harmonic_leak <- if (n_harmonics < 1) 0 else dance_harmonic_window_mean(
          mean_coefs[seq(2 + length(pop_trend_coefs), length(mean_coefs), by = 2)],
          mean_coefs[seq(3 + length(pop_trend_coefs), length(mean_coefs), by = 2)],
          period, t_lo, t_hi)

        pop_mean_fit <- list(
          mean_mesor = mean_mesor,
          intercept = mean_mesor,                 # its correct name
          rhythm_adjusted_mean = rhythm_adjusted_mean,
          rhythm_adjusted_mean_of_mean_coefs = ram_of_mean_coefs,
          trend_change = trend_change_mean,
          harmonic_window_mean = harmonic_leak,
          window = c(t_lo, t_hi),
          t_offset = t_offset_global,
          trend_coefs = pop_trend_coefs,
          resultants = resultants,
          r_bar_unweighted = r_bar_unweighted,
          r_bar_weighted = r_bar_weighted,
          fit_audit = fit_audit,
          mean_amplitude = mean_amplitude,  # First harmonic (for backwards compatibility)
          mean_acrophase_rad = mean_acrophase_rad,
          mean_acrophase_time = mean_acrophase_time,
          mean_coefs = mean_coefs,  # All coefficients for curve reconstruction
          mean_amplitudes = mean_amplitudes,  # All harmonics
          mean_acrophases_rad = mean_acrophases_rad,
          mean_acrophases_time = mean_acrophases_time,
          indiv_means = indiv_means,  # Arithmetic means of individual params
          r_bar = r_bar,
          circ_var = circ_var,
          circ_sd = circ_sd,
          rayleigh_z = rayleigh_z,
          rayleigh_p = rayleigh_p,
          n = n_valid
        )
      }
      
      # Group comparison - calculate group-specific statistics
      if(!is.null(harmonic_group_var_eff()) && harmonic_group_var_eff() != "_none_") {
        group_var <- values$covariates[[harmonic_group_var_eff()]]

        # ====================================================================
        # AUDIT 1.5: 654 + 410 + 181 + 59 = 1304, not 1305
        #
        # The old code did
        #     groups <- unique(group_var)              # keeps NA as a level
        #     idx    <- which(group_var == g)          # NA == NA is NA -> empty
        #     if (nrow(grp_params) >= 3) { ... }       # so the level vanishes
        # A subject whose group label was missing or unmatched therefore entered
        # every pooled statistic and no group, with no message anywhere. Any
        # genuine group smaller than the n >= 3 guard disappeared the same way.
        #
        # Now the accounting is explicit and asserted: unassigned subjects get
        # their own UNASSIGNED row, and groups dropped for being too small are
        # named. sum(group_n) == n_fitted is checked, and a mismatch is a loud
        # warning rather than a silent subtraction.
        # ====================================================================
        group_audit <- dance_group_audit(group_var, individual_params$subject, min_n = 3)
        if(group_audit$n_unassigned > 0) {
          showNotification(
            sprintf("%d of %d fitted subject%s no usable '%s' label. They are pooled but not grouped, and appear as UNASSIGNED in the report.",
                    group_audit$n_unassigned, group_audit$n_total,
                    if(group_audit$n_unassigned == 1) " has" else "s have",
                    harmonic_group_var_eff()),
            type = "warning", duration = 15)
        }
        if(length(group_audit$dropped_small) > 0) {
          showNotification(
            sprintf("Group(s) %s have fewer than 3 fitted subjects and are not summarised separately.",
                    paste(group_audit$dropped_small, collapse = ", ")),
            type = "warning", duration = 15)
        }

        lab_all <- as.character(group_var)
        groups <- group_audit$levels
        group_fits <- list()

        # A subject with no usable group label is EXCLUDED from every group
        # analysis. An earlier version carried them as an "UNASSIGNED" row so
        # they could not disappear silently -- but a label-less group of one is
        # not a group: it has no circular mean, and every comparison built on it
        # produced NaN, which is what crashed the group-comparison plot
        # (circular_mean of an empty vector -> NaN -> `if (NaN < 0)`).
        #
        # Visibility is kept where it belongs: the count of excluded subjects is
        # carried in the audit and printed by the report and the comparison
        # panel, so the number still reconciles against n fitted. They are named,
        # not analysed.
        for(g in groups) {
          idx <- which(!is.na(lab_all) & nzchar(lab_all) & lab_all == g)
          grp_params <- individual_params[individual_params$subject %in% idx, ]

          if(nrow(grp_params) >= 3) {
            # Mean coefficients for curve reconstruction
            grp_coefs <- c(mean(grp_params$mesor, na.rm = TRUE))
            
            # Add trend coefficients based on type
            grp_trend_params <- list()
            if(trend_type == "linear" && "trend_linear" %in% names(grp_params)) {
              grp_coefs <- c(grp_coefs, mean(grp_params$trend_linear, na.rm = TRUE))
              grp_trend_params$trend_linear <- list(
                mean = mean(grp_params$trend_linear, na.rm = TRUE),
                sd = sd(grp_params$trend_linear, na.rm = TRUE)
              )
            } else if(trend_type == "log" && "trend_log" %in% names(grp_params)) {
              grp_coefs <- c(grp_coefs, mean(grp_params$trend_log, na.rm = TRUE))
              grp_trend_params$trend_log <- list(
                mean = mean(grp_params$trend_log, na.rm = TRUE),
                sd = sd(grp_params$trend_log, na.rm = TRUE)
              )
            } else if(trend_type == "exp_sat") {
              if("A_sat" %in% names(grp_params)) {
                # NA stays NA: a group with no usable A has no trend curve,
                # rather than a substituted rise of 0
                A_sat_mean <- mean(grp_params$A_sat, na.rm = TRUE)
                if(!is.finite(A_sat_mean)) A_sat_mean <- NA_real_
                grp_coefs <- c(grp_coefs, A_sat_mean)
                grp_trend_params$A_sat <- list(
                  mean = A_sat_mean,
                  sd = sd(grp_params$A_sat, na.rm = TRUE)
                )
              }
              if("tau" %in% names(grp_params)) {
                # likewise no substituted tau of 1 h
                tau_mean <- mean(grp_params$tau, na.rm = TRUE)
                if(!is.finite(tau_mean) || tau_mean <= 0) tau_mean <- NA_real_
                grp_coefs <- c(grp_coefs, tau_mean)
                grp_trend_params$tau <- list(
                  mean = tau_mean,
                  sd = sd(grp_params$tau, na.rm = TRUE)
                )
              }
            }
            
            grp_amplitudes <- numeric(n_harmonics)
            grp_acrophases_rad <- numeric(n_harmonics)
            grp_acrophases_time <- numeric(n_harmonics)
            grp_amp_sd <- numeric(n_harmonics)
            
            for(h in seq_len(n_harmonics)) {
              beta_cos_col <- paste0("beta_cos_", h)
              beta_sin_col <- paste0("beta_sin_", h)
              amp_col <- paste0("amplitude_", h)
              acro_col <- paste0("acrophase_rad_", h)

              grp_coefs <- c(grp_coefs,
                             mean(grp_params[[beta_cos_col]], na.rm = TRUE),
                             mean(grp_params[[beta_sin_col]], na.rm = TRUE))

              # Vector-averaged amplitude/acrophase
              x_h <- grp_params[[amp_col]] * cos(grp_params[[acro_col]])
              y_h <- grp_params[[amp_col]] * sin(grp_params[[acro_col]])
              grp_amplitudes[h] <- sqrt(mean(x_h, na.rm = TRUE)^2 + mean(y_h, na.rm = TRUE)^2)
              grp_amp_sd[h] <- sd(grp_params[[amp_col]], na.rm = TRUE)
              acro_h <- atan2(mean(y_h, na.rm = TRUE), mean(x_h, na.rm = TRUE))
              if(acro_h < 0) acro_h <- acro_h + 2 * pi
              grp_acrophases_rad[h] <- acro_h
              grp_acrophases_time[h] <- phi_to_hours(acro_h, period, h)  # model-elapsed
            }

            # Variance decomposition for this group (if columns exist)
            grp_variance_decomp <- NULL
            if("r_squared_S" %in% names(grp_params) && "r_squared_C" %in% names(grp_params)) {
              grp_variance_decomp <- list(
                r_squared_S = mean(grp_params$r_squared_S, na.rm = TRUE),
                r_squared_S_sd = sd(grp_params$r_squared_S, na.rm = TRUE),
                r_squared_C = mean(grp_params$r_squared_C, na.rm = TRUE),
                r_squared_C_sd = sd(grp_params$r_squared_C, na.rm = TRUE),
                percent_S = mean(grp_params$percent_S, na.rm = TRUE),
                percent_S_sd = sd(grp_params$percent_S, na.rm = TRUE),
                percent_C = mean(grp_params$percent_C, na.rm = TRUE),
                percent_C_sd = sd(grp_params$percent_C, na.rm = TRUE)
              )
            }

            # AUDIT 1.4: per group, the same distinction as the pooled block --
            # the fitted constant is the intercept; the time-averaged midline level is the
            # rhythm-adjusted mean over the observation window.
            grp_trend_coefs <- switch(as.character(trend_type),
              "linear"  = c(grp_trend_params$trend_linear$mean %||% NA_real_),
              "log"     = c(grp_trend_params$trend_log$mean %||% NA_real_),
              "exp_sat" = c(grp_trend_params$A_sat$mean %||% NA_real_,
                            grp_trend_params$tau$mean %||% NA_real_),
              numeric(0))
            grp_intercept <- mean(grp_params$mesor, na.rm = TRUE)
            # as for the whole sample: the mean of the members' own time-averaged midline levels, which
            # is what the between-group tests compare
            grp_ram_of_mean_coefs <- dance_rhythm_adjusted_mean(
              grp_intercept, trend_type, grp_trend_coefs,
              min(time_vec_model, na.rm = TRUE), max(time_vec_model, na.rm = TRUE),
              t_offset_global)
            grp_ram <- if (identical(as.character(trend_type), "none")) grp_intercept else {
              .m <- suppressWarnings(mean(grp_params$mesor_adj, na.rm = TRUE))
              if (is.finite(.m)) .m else grp_ram_of_mean_coefs
            }
            grp_change <- if (identical(as.character(trend_type), "none")) 0 else
              suppressWarnings(mean(grp_params$trend_change %||% NA_real_, na.rm = TRUE))

            # AUDIT 1.6: within a group, the intercept / A_sat / tau are
            # ARITHMETIC means while the amplitudes and acrophases are VECTOR
            # means -- and an SD was printed next to the vector-averaged
            # amplitude, implying arithmetic averaging of a quantity that had
            # not been averaged arithmetically. Both summaries are now carried
            # so the report can label each line with the estimator that produced
            # it, and the arithmetic amplitude mean sits next to its own SD.
            grp_amp_arith <- vapply(seq_len(n_harmonics), function(h)
              mean(grp_params[[paste0("amplitude_", h)]], na.rm = TRUE), numeric(1))
            grp_res <- lapply(seq_len(n_harmonics), function(h) {
              rr <- dance_resultants(grp_params[[paste0("acrophase_rad_", h)]],
                                   grp_params[[paste0("amplitude_", h)]])
              if(is.null(rr)) return(NULL)
              rr$rayleigh <- dance_rayleigh(rr$r_unweighted, rr$n)
              rr$circ_sd_hours <- phi_to_hours(rr$circ_sd_rad, period, h)
              rr
            })

            group_fits[[as.character(g)]] <- list(
              group = g,
              is_unassigned = FALSE,
              n = nrow(grp_params),
              mean_mesor = grp_intercept,             # legacy name, kept working
              intercept = grp_intercept,              # its correct name
              rhythm_adjusted_mean = grp_ram,
              rhythm_adjusted_mean_of_mean_coefs = grp_ram_of_mean_coefs,
              trend_change = grp_change,
              trend_coefs = grp_trend_coefs,
              amp_arithmetic = grp_amp_arith,
              resultants = grp_res,
              sd_mesor = sd(grp_params$mesor, na.rm = TRUE),
              mean_coefs = grp_coefs,  # All coefficients
              trend_params = grp_trend_params,
              mean_amplitudes = grp_amplitudes,
              sd_amplitudes = grp_amp_sd,
              mean_acrophases_rad = grp_acrophases_rad,
              mean_acrophases_time = grp_acrophases_time,
              # Keep first harmonic for backwards compatibility
              mean_amplitude = grp_amplitudes[1],
              sd_amplitude = grp_amp_sd[1],
              mean_acrophase_rad = grp_acrophases_rad[1],
              mean_acrophase_time = grp_acrophases_time[1],
              # Variance decomposition
              variance_decomp = grp_variance_decomp
            )
          }
        }

        # AUDIT 1.5: the assertion the brief asked for. It cannot fire now that
        # UNASSIGNED is a real row, which is exactly the point -- if it ever
        # does, something new is dropping subjects and the report says so
        # instead of printing group sizes that do not add up.
        .grp_total <- sum(vapply(group_fits, function(g) g$n, integer(1)))
        .excluded <- nrow(individual_params) - .grp_total
        if(length(group_fits) && .excluded > 0) {
          showNotification(
            sprintf("%d fitted subject%s excluded from the group analyses: %d with no usable '%s' label%s. They remain in every pooled statistic.",
                    .excluded, if(.excluded == 1) " is" else "s are",
                    group_audit$n_unassigned, harmonic_group_var_eff(),
                    if(length(group_audit$dropped_small))
                      sprintf(", and %d in group(s) with fewer than 3 fits (%s)",
                              group_audit$n_dropped_small,
                              paste(group_audit$dropped_small, collapse = ", ")) else ""),
            type = "warning", duration = 15)
        }
        attr(group_fits, "audit") <- group_audit
        attr(group_fits, "n_fitted") <- nrow(individual_params)
        attr(group_fits, "n_in_groups") <- .grp_total
      }
      
      # Bootstrap CIs if requested: dance_ts_bootstrap() (server/08h), seeded,
      # participants resampled with replacement, percentile intervals
      boot_results <- NULL
      if(isTRUE(input$harmonic_bootstrap) && identical(approach, "two_stage")) {
        B <- input$harmonic_n_boot
        showNotification(paste("Running", B, "bootstrap iterations..."), type = "message")
        boot_results <- withProgress(message = 'Bootstrap...', value = 0,
          dance_ts_bootstrap(individual_params, B, period,
                             progress = function(b, n) setProgress(b / n)))
      }
      
      # ======================================================================
      # AUDIT 2.4: information criteria against a NESTED MODEL SET
      #
      # AIC/AICc/BIC printed as means with SDs across subjects carry no
      # information: with no competing model they are constant offsets of one
      # another, which is exactly why the three SDs printed identically at
      # 16.21. What is interpretable is Delta-AICc across a nested set, with
      # Akaike weights.
      #
      # The set is the one the brief asked for: trend in {none, linear,
      # exp_sat} crossed with harmonics in {1, 2, 3}. Each cell is fitted with the
      # SAME time vector, and each candidate's AICc is averaged per participant
      # over the participants scorable under every candidate.
      #
      # Guarded behind a flag: 9 cells x n subjects x a nonlinear fit each is
      # minutes of compute on 1305 subjects, and it should not run unasked.
      # ======================================================================
      # dance_ts_model_set() (server/08h): every candidate averaged over the
      # participants scorable under every candidate
      model_selection <- NULL
      # the candidate space reaches the harmonic count on the slider even for a
      # trend-only run, so the rhythm is among the alternatives it is compared with
      ms_k_max <- max(1L, suppressWarnings(as.integer(input$n_harmonics %||% 1L)), n_harmonics)
      if(isTRUE(input$harmonic_model_selection) && identical(approach, "two_stage")) {
        model_selection <- withProgress(message = "Fitting the model comparison set...", value = 0,
          dance_ts_model_set(Y, time_vec_model, period = period, n_harmonics = n_harmonics,
                             trend_type = trend_type, tau_min = tau_min, tau_max = tau_max,
                             tau_fixed = tau_fixed, k_max = ms_k_max, t_origin = 0,
                             progress = function(j, n, label) setProgress(j / n, detail = label)))
      }

      # ======================================================================
      # AUDIT 2.2: A_sat and tau are weakly identified. Document the ridge.
      #
      # Over t in [8, 30] with tau ~ 13.9 the factor (1 - e^(-t/tau)) moves only
      # from 0.44 to 0.88 and is close to linear there, so it is strongly
      # collinear with the intercept and partly with the 24 h cosine. The
      # evidence was already in the output and unremarked: SD(tau) = 11.58 on a
      # mean of 13.92, SD(A_sat) = 22.05 on 32.30. That is a likelihood ridge,
      # not population heterogeneity, and the difference matters because the
      # second reading invites a between-group comparison of tau that the first
      # forbids.
      #
      # Three pieces of evidence are computed here:
      #   1. the mean within-subject parameter correlation matrix
      #   2. the design-matrix condition number at each time origin
      #   3. Delta-AIC of free-tau against tau fixed at a literature value
      #      (Daan, Beersma & Borbely 1984 give tau_rise ~ 18 h under extended
      #      wakefulness)
      # ======================================================================
      conditioning <- NULL
      # with tau HELD there is no A-tau ridge to diagnose: the checks below are
      # about whether a free tau is identified
      if(identical(approach, "two_stage") && trend_type == "exp_sat" && nrow(individual_params) > 0 &&
         !is.finite(tau_fixed)) {
        conditioning <- list()

        cors <- list()
        for(i in seq_len(nrow(individual_params))) {
          sid <- individual_params$subject[i]
          fi <- individual_fits[[sid]]
          if(is.null(fi) || is.null(fi$vcov_full)) next
          V <- fi$vcov_full
          d <- sqrt(diag(V))
          if(any(!is.finite(d)) || any(d <= 0)) next
          cors[[length(cors) + 1]] <- V / outer(d, d)
        }
        if(length(cors) > 0) {
          conditioning$mean_cor <- Reduce(`+`, cors) / length(cors)
          conditioning$n_cor <- length(cors)
        }

        # condition number of the linearised design at each origin
        kappa_at <- function(tv, tau_hat) {
          X <- cbind(1, 1 - exp(-(tv - t_anchor) / tau_hat))
          for(h in seq_len(n_harmonics)) {
            w <- 2 * pi * h / period
            X <- cbind(X, cos(w * tv), sin(w * tv))
          }
          sv <- svd(X)$d
          if(min(sv) <= 0) Inf else max(sv) / min(sv)
        }
        tau_hat <- mean(individual_params$tau, na.rm = TRUE)
        if(is.finite(tau_hat) && tau_hat > 0) {
          t_anchor <- 0
          conditioning$kappa_before <- tryCatch(kappa_at(time_vec, tau_hat), error = function(e) NA_real_)
          conditioning$kappa_after  <- tryCatch(kappa_at(time_vec_model, tau_hat),
                                                error = function(e) NA_real_)
        }

        # tau held at a literature value: is the extra parameter earning its keep?
        #
        # AUDIT (P15.3). A cleared numericInput yields NA, not NULL, so `%||%`
        # never fired and `is.finite(NA)` was FALSE: the whole free-vs-fixed
        # check was skipped, and because the readout only prints the line when
        # the result exists, it vanished with nothing said. "I left the box
        # empty" and "this comparison was run and found nothing" then looked
        # identical on screen. The skip is now recorded and reported.
        tau_raw <- input$harmonic_tau_fixed
        tau_fix <- suppressWarnings(as.numeric(if (is.null(tau_raw)) NA else tau_raw))
        if(!is.finite(tau_fix) || tau_fix <= 0) {
          conditioning$tau_fixed_skipped <- TRUE
        }
        if(is.finite(tau_fix) && tau_fix > 0) {
          # PAIRED: for each summarised participant, the free-tau AIC of their
          # own fit minus the AIC of the same series with tau held, on the same
          # observations, the same origin and the same likelihood. The two means
          # used to be taken over different participants (the free one over the
          # summarised fits, the fixed one over everyone with enough points).
          d_aic <- rep(NA_real_, nrow(individual_params))
          for(r in seq_len(nrow(individual_params))) {
            aic_free_r <- individual_params$aic[r]
            if(!is.finite(aic_free_r)) next
            y_i <- as.numeric(Y[individual_params$subject[r], ]); ok <- !is.na(y_i)
            if(sum(ok) < 2 * n_harmonics + 2 + 1) next
            tv <- time_vec_model[ok]; yv <- y_i[ok]
            X <- cbind(1, 1 - exp(-tv / tau_fix))
            for(h in seq_len(n_harmonics)) {
              w <- 2 * pi * h / period
              X <- cbind(X, cos(w * tv), sin(w * tv))
            }
            fitf <- tryCatch(lm.fit(X, yv), error = function(e) NULL)
            if(is.null(fitf)) next
            ssr <- sum(fitf$residuals^2)
            if(!is.finite(ssr)) next
            kk <- ncol(X) + 1                       # one fewer than free-tau
            ll <- dance_gaussian_loglik(ssr, length(yv), y_scale = stats::sd(yv))
            d_aic[r] <- aic_free_r - (-2 * ll + 2 * kk)
          }
          if(any(is.finite(d_aic))) {
            conditioning$tau_fixed_value <- tau_fix
            conditioning$tau_fixed_delta_aic <- mean(d_aic, na.rm = TRUE)
            conditioning$tau_fixed_n <- sum(is.finite(d_aic))
          }
        }
      }

      # ======================================================================
      # AUDIT 2.5: summarise the per-subject Bingham regions
      # ======================================================================
      bingham_summary <- NULL
      if(nrow(individual_params) > 0) {
        bingham_summary <- lapply(seq_len(n_harmonics), function(h) {
          amps <- c(); acros <- c(); n_id <- 0L; n_tot <- 0L
          for(i in seq_len(nrow(individual_params))) {
            fi <- individual_fits[[individual_params$subject[i]]]
            b <- if(!is.null(fi$bingham)) fi$bingham[[h]] else NULL
            if(is.null(b)) next
            n_tot <- n_tot + 1L
            amps <- c(amps, diff(b$amplitude) / 2)
            if(isTRUE(b$identified)) {
              n_id <- n_id + 1L
              d <- abs(((diff(b$acrophase_rad) + pi) %% (2 * pi)) - pi) / 2
              acros <- c(acros, phi_to_hours(d, period, h))
            }
          }
          if(n_tot == 0) return(NULL)
          list(n = n_tot, n_identified = n_id,
               median_amp_halfwidth = stats::median(amps, na.rm = TRUE),
               median_acro_halfwidth_h = if(length(acros)) stats::median(acros, na.rm = TRUE) else NA_real_)
        })
      }

      # Store results
      hm_new <- list(
        approach = approach,
        conditioning = conditioning,
        bingham_summary = bingham_summary,
        loocv_is_true_cv = {
          f1 <- individual_fits[[individual_params$subject[1]]]
          if(!is.null(f1$loocv_is_true_cv)) isTRUE(f1$loocv_is_true_cv) else TRUE
        },
        individual_fits = individual_fits,
        individual_params = individual_params,
        all_individual_params = all_params,   # AUDIT 2.3: before the convergence gate
        fit_audit = fit_audit,
        model_selection = model_selection,
        # the mixed comparison is fitted on demand (harmonic_traj_model_set());
        # what was asked for is recorded here
        model_selection_requested = isTRUE(input$harmonic_model_selection),
        model_selection_k_max = ms_k_max,
        # AUDIT 1.7: the dependent variable was never named anywhere
        dv_name  = if(nzchar(input$harmonic_dv_name %||% "")) input$harmonic_dv_name else NULL,
        dv_units = if(nzchar(input$harmonic_dv_units %||% "")) input$harmonic_dv_units else NULL,
        dv_min   = suppressWarnings(as.numeric(input$harmonic_dv_min %||% NA)),
        dv_max   = suppressWarnings(as.numeric(input$harmonic_dv_max %||% NA)),
        data_source = "raw",
        # where the times came from, for the assumptions the summary lists
        time_source = switch(input$harmonic_time_var,
                             "_shared_" = "shared", "_index_" = "index",
                             "_manual_" = "manual",
                             paste0("covariate:", input$harmonic_time_var)),
        time_origin = time_origin,
        origin_shift = origin_shift,
        # hours from the time origin to the first observation (0 by default)
        origin_lead = .org$lead,
        origin_clock = .org$clock,
        time_vec_clock = time_vec,           # display axis, always clock-linearised
        group_var_name = if(!is.null(harmonic_group_var_eff()) &&
                            harmonic_group_var_eff() != "_none_") harmonic_group_var_eff() else NULL,
        pop_mean_fit = pop_mean_fit,
        group_fits = group_fits,
        boot_results = boot_results,
        time_vec = time_vec_model,
        original_times = original_times,
        wrap_applied = wrap_applied,
        period = period,
        n_harmonics = n_harmonics,
        trend_type = trend_type,
        include_trend = trend_type != "none",  # For backwards compatibility
        # MERGED APP: the bounds this run actually used, for the code export.
        dance_settings = list(
          use_bounds = use_bounds, mesor_min = mesor_min, mesor_max = mesor_max,
          amplitude_min = amplitude_min, amplitude_max = amplitude_max,
          A_sat_min = A_sat_min, A_sat_max = A_sat_max,
          tau_min = tau_min, tau_max = tau_max, tau_fixed = tau_fixed,
          t_origin = 0, origin_clock = if (is.null(origin_clock)) NA_real_ else origin_clock),
        t_offset = t_offset_global,
        t_center = t_center_global,
        subjects_with_nas = subjects_with_nas,
        Y = Y,
        scale = scale,
        gap_h = suppressWarnings(as.numeric(input$harmonic_gap_h %||% NA)),
        # where nothing was sampled, in model time (time_vec)
        gaps = dance_unsampled_intervals(time_vec_model, Y,
                                         suppressWarnings(as.numeric(input$harmonic_gap_h %||% NA)),
                                         names = colnames(values$data)),
        # the tau setting this run used (Model Specification), for every reader
        tau_spec = if (identical(trend_type, "exp_sat")) tau_in else NULL,
        # the residual model of the mixed-effects fit (Model Specification)
        resid_model = if (identical(approach, "mixed") &&
                          identical(input$harmonic_traj_resid, "car1")) "car1" else "independent"
      )
      if (identical(approach, "mixed")) {
        # ONE fitted model for the whole module. Fitted here, once, when the
        # button is pressed, and carried on the model object -- so the fitted
        # curves, the polar dial, the individual table, the diagnostics and the
        # comparison tab are all views of the same object and cannot disagree.
        hm_new$traj <- fit_harmonic_traj(hm_new)
        if (!isTRUE(hm_new$traj$ok))
          showNotification(paste("Mixed-effects fit:", hm_new$traj$message),
                           type = "error", duration = 15)
      }
      values$harmonic_model <- hm_new

      showNotification(if (identical(approach, "mixed")) "Mixed-effects cosinor complete!"
                       else "Two-stage cosinor complete!", type = "message")
      
    }, error = function(e) {
      showNotification(paste("Error:", e$message), type = "error")
      print(e)
    })
  })
  
  # ==============================================================================
  # HARMONIC REGRESSION OUTPUTS
  # ==============================================================================
  
  # The scrollable wrapper around the summary. The height is a slider rather
  # than a fixed value because how much of this you want on screen depends
  # entirely on whether you are reading it or working past it.
  output$harmonic_summary_box <- renderUI({
    h <- suppressWarnings(as.numeric(input$harmonic_summary_height %||% 600))
    if(!is.finite(h) || h < 100) h <- 600
    tagList(
      div(style = sprintf("max-height:%dpx; overflow-y:auto; overflow-x:auto; border:1px solid #e5e5e5; border-radius:3px; padding:6px;", as.integer(h)),
          verbatimTextOutput("harmonic_summary")),
      hr(),
      uiOutput("harmonic_parameters_table")
    )
  })

  # The same text as a file. Both this and the on-screen panel call ONE
  # function, .print_harmonic_summary(), so the file cannot drift from what you
  # read -- which is the whole reason to have it.
  output$download_harmonic_summary <- downloadHandler(
    filename = function() sprintf("harmonic_summary_%s.txt", Sys.Date()),
    content = function(file) {
      writeLines(utils::capture.output(.print_harmonic_summary()), file)
    }
  )

  # ============================================================================
  # Summary output
  # ----------------------------------------------------------------------------
  # One text, two approaches. The panel reads the model object the Run button
  # stored and prints, in this order: the choices, the fit outcomes, the time
  # points, the model equation (symbolic, then with the fitted numbers per
  # group or per design cell), the information criteria of the fitted model,
  # the model comparison, and the diagnostics. What the old report also carried
  # -- Rayleigh tests, arithmetic-versus-vector means, the commonality
  # percentages, the correlation matrix -- lives on the tab that owns it (polar
  # plot, individual table, diagnostics) and is not repeated here.
  #
  # The report body is a plain function so the on-screen panel and the text
  # download share it verbatim.
  # ============================================================================
  .print_harmonic_summary <- function() {
    req(values$harmonic_model)
    mod <- values$harmonic_model
    mixed <- identical(mod$approach %||% "two_stage", "mixed")
    ff <- if (mixed) mod$traj else NULL
    period <- mod$period
    nh <- mod$n_harmonics
    trend_type <- mod$trend_type %||% "none"
    params <- mod$individual_params
    pop <- mod$pop_mean_fit
    dv <- mod$dv_name %||% "the dependent variable"
    dvu <- mod$dv_units
    clock_o <- dance_clock_origin(mod)
    dfm <- input$harmonic_df_method %||% "kr"

    hdr <- function(x) cat("\n--- ", x, " ---\n", sep = "")
    kv  <- function(k, v) cat(sprintf("%-20s %s\n", paste0(k, ":"), v))
    acro_clock <- function(rad, h)
      dance_acrophase_label(hours = (rad %% (2 * pi)) * (period / h) / (2 * pi),
                            period = period, harmonic = h, clock_origin = clock_o)
    t_first <- min(mod$time_vec, na.rm = TRUE)
    # the recording window on the clock, for the intercept, MESOR and change lines
    win_clock <- dance_window_clock(t_first, max(mod$time_vec, na.rm = TRUE), clock_o, period)
    uu <- if (!is.null(dvu) && nzchar(dvu)) dvu else "response units"

    cat("=== Cosinor (harmonic regression) results ===\n")

    # ---- 1. the choices -------------------------------------------------------
    hdr("Choices")
    kv("Approach", if (mixed)
         "MIXED-EFFECTS: one model over every observation; participants are random effects"
       else "TWO-STAGE: one cosinor per participant; the estimates are then compared")
    kv("Dependent variable", paste0(dv, if (!is.null(dvu)) paste0(" (", dvu, ")") else ""))
    kv("Admissible range", if (is.finite(mod$dv_min) || is.finite(mod$dv_max))
         sprintf("[%s, %s]", if (is.finite(mod$dv_min)) fmt2(mod$dv_min) else "-Inf",
                 if (is.finite(mod$dv_max)) fmt2(mod$dv_max) else "Inf")
       else "not specified (set one to have the fitted curves checked)")
    kv("Model structure", DANCE_STRUCTURE_LABEL[[dance_model_structure(trend_type, nh)]])
    if (nh >= 1)
      kv("Period", sprintf("%s h, %d harmonic%s (%s)", fmtn(period, 0), nh,
                           if (nh == 1) "" else "s", dance_harmonic_label(nh)))
    kv("Trend", switch(trend_type,
         none = "none (rhythm only)",
         linear = "linear, beta*t",
         log = "logarithmic, beta*log(t + 1)",
         exp_sat = paste0("saturating exponential, A_sat*(1 - e^(-t/tau))",
                          if (mixed && isTRUE(ff$ok)) paste0(". ", harmonic_tau_statement(ff))
                          else if (!mixed && identical(mod$tau_spec$mode, "fixed"))
                            sprintf("; tau held at %s h for every participant", fmt1(mod$tau_spec$value))
                          else if (!mixed && isTRUE(mod$tau_spec$range_ok))
                            sprintf("; tau estimated per participant within %s to %s h",
                                    fmtn(mod$tau_spec$lo, 1), fmtn(mod$tau_spec$hi, 1))
                          else ""),
         trend_type))
    if (mixed && isTRUE(ff$ok)) {
      cls <- ff$spec$classification
      des <- if (length(ff$spec$design_terms)) paste(vapply(ff$spec$design_terms, function(f) {
        r <- cls[cls$factor == f, ][1, ]
        sprintf("%s (%s, %d levels)", f, r$role, r$n_levels)
      }, character(1)), collapse = "; ") else "none -- one trajectory for the whole sample"
      kv("Design factors", des)
      kv("Residuals", if (isTRUE(ff$phi > 0) || !is.null(ff$residual_ar))
           sprintf("continuous-time AR(1) within each curve, phi = %s per hour",
                   fmt3(ff$residual_ar$phi %||% ff$phi))
         else "independent (no autocorrelation modelled)")
      kv("Denominator df", switch(dfm, kr = "Kenward-Roger", satterthwaite = "Satterthwaite", dfm))
    } else {
      kv("Grouping factor", mod$group_var_name %||% "none")
    }
    kv("Time origin", if (identical(dance_origin_phrase(mod), "the time origin"))
      sprintf("%s on the clock, %s h before the first time point; the intercept is extrapolated to it",
              dance_clock_label(clock_o, period, show_day = FALSE), fmtn(mod$origin_lead, 2))
      else sprintf("the recording's first time point; t = 0 is %s on the clock",
                   dance_clock_label(clock_o, period, show_day = FALSE)))
    kv("Data", paste0("raw observations",
                      if (isTRUE((mod$subjects_with_nas %||% 0) > 0))
                        sprintf(" (%d participant(s) have missing values; the fit uses the observations present)",
                                as.integer(mod$subjects_with_nas)) else ""))

    # ---- 1b. what the run assumed ---------------------------------------------
    # Everything the choices above do not say: defaults, conventions and rules of
    # the estimator, read off the fitted model -- what to report with the results.
    hdr("Assumptions and fixed settings")
    cat("Decided by the method or by a default, not by a setting above. Report them with\n")
    cat("the results.\n")
    cat(paste(dance_cosinor_assumptions_text(
      dance_cosinor_assumptions(mod, ff, dfm)), collapse = "\n"), "\n", sep = "")

    # ---- 2. fit outcomes ------------------------------------------------------
    hdr("Fit outcomes")
    if (mixed) {
      if (!isTRUE(ff$ok)) {
        cat("The mixed-effects model did not fit: ", ff$message, "\n", sep = "")
        cat("Nothing below this line is available for this run.\n")
        return(invisible(NULL))
      }
      cat(sprintf("Participants: %d   curves: %d   observations: %d   design cells: %d\n",
                  ff$spec$n_participants, ff$spec$n_curves, ff$spec$n_obs, nrow(ff$spec$cells)))
      cat(dance_traj_fit_report(ff), "\n", sep = "")
    } else {
      fa <- mod$fit_audit
      if (!is.null(fa)) {
        cat(sprintf("Participants attempted:     %d\n", fa$n_attempted))
        cat(sprintf("  converged, interior:      %d\n", fa$n_converged))
        cat(sprintf("  converged, on a bound:    %d  (%s)\n", fa$n_boundary,
                    if (isTRUE(fa$include_boundary)) "included" else "excluded by your choice"))
        cat(sprintf("  did not converge:         %d  (always excluded)\n", fa$n_nonconverged))
        cat(sprintf("  failed outright:          %d\n", fa$n_failed))
        cat(sprintf("Summaries below use %d participant(s).\n", nrow(params)))
        if (isTRUE(fa$gate_relaxed))
          cat("  ! Too few fits pass the gate; ALL returned fits are included. Provisional.\n")
        bs <- if (isTRUE(fa$include_boundary)) fa$bounds_kept else fa$bounds
        if (!is.null(bs) && isTRUE(bs$n_any > 0)) {
          cat(sprintf("Parameter bounds hit by %d of %d summarised fit(s)%s:\n", bs$n_any, bs$n,
                      if (isTRUE(fa$include_boundary)) " (INCLUDED: their SEs are meaningless and they pull the mean toward the bound)"
                      else " (excluded)"))
          if (!is.null(bs$per_bound))
            for (i in seq_len(nrow(bs$per_bound)))
              cat(sprintf("  %-26s %5d  (%s%%)\n", bs$per_bound$bound[i],
                          bs$per_bound$n[i], fmt1(bs$per_bound$pct[i])))
          if (!is.null(bs$multi))
            cat(sprintf("  %d fit(s) sit on more than one bound (a likelihood ridge; see the parameter CSV).\n",
                        nrow(bs$multi)))
        }
      } else {
        cat(sprintf("Participants summarised: %d\n", nrow(params)))
      }
    }

    # ---- 3. time points -------------------------------------------------------
    hdr("Time points")
    cat("Number of time points: ", length(mod$time_vec), "\n", sep = "")
    if (length(mod$time_vec) <= 24) {
      if (isTRUE(mod$wrap_applied) && !is.null(mod$original_times)) {
        cat("Original times (clock):  ", paste(fmtn(mod$original_times, 1), collapse = ", "), "\n", sep = "")
        cat("Adjusted times (linear): ", paste(fmtn(mod$time_vec_clock %||% mod$time_vec, 1), collapse = ", "), "\n", sep = "")
        cat("(Times after midnight were adjusted for chronological order.)\n")
      } else {
        cat("Clock times: ", paste(fmtn(mod$time_vec_clock %||% mod$time_vec, 2), collapse = ", "), "\n", sep = "")
      }
      if (isTRUE(clock_o > 0))
        cat("Model times (t = 0 at ", dance_origin_phrase(mod), "): ",
            paste(fmtn(mod$time_vec, 2), collapse = ", "), "\n", sep = "")
    }
    diffs <- diff(mod$time_vec)
    if (length(unique(round(diffs, 2))) > 1)
      cat("Spacing: UNEQUAL (", paste(unique(fmtn(diffs, 2)), collapse = ", "), " h)\n", sep = "")
    else
      cat("Spacing: equal (", fmt2(diffs[1]), " h)\n", sep = "")

    # ---- 4. the model equation, symbolic --------------------------------------
    hdr("Model equation (symbolic)")
    sym <- "Y(t) = beta_0"
    if (trend_type == "linear")       sym <- paste0(sym, " + beta*t")
    else if (trend_type == "log")     sym <- paste0(sym, " + beta*log(t+1)")
    else if (trend_type == "exp_sat") sym <- paste0(sym, " + A_sat*(1 - e^(-t/tau))")
    for (h in seq_len(nh))
      sym <- paste0(sym, sprintf(" + A%d*cos(2pi*%d*t/%s - phi%d)", h, h, fmtn(period, 0), h))
    if (mixed) {
      cat(sym, " + b_i(t) + e\n", sep = "")
      cat(sprintf("  beta_0%s%s: fixed effects, one set per design cell\n",
                  switch(trend_type, linear = , log = ", beta", exp_sat = ", A_sat", ""),
                  if (nh >= 1) ", A_h, phi_h" else ""))
      cat("  b_i(t): participant i's deviation from its cell's curve (random effects on the same basis)\n")
      cat(if (isTRUE(ff$phi > 0) || !is.null(ff$residual_ar))
            "  e: residual error, continuous-time AR(1) within each curve: corr(e(t), e(t')) = phi^|t - t'|\n"
          else "  e: residual error, independent\n")
      cat("  Fixed effects:  ", ff$spec$fixed_formula, "\n", sep = "")
      cat("  Random effects: ", ff$re_formula, "\n", sep = "")
    } else {
      cat(sym, " + e,   fitted separately to each participant's series\n", sep = "")
    }
    cat("  beta_0 = the intercept: the midline at ", dance_origin_phrase(mod), " (t = 0)\n", sep = "")
    if (trend_type != "none")
      cat("  Time-averaged midline level = the midline beta_0 + trend averaged over the window (beta_0 itself without a trend)\n")
    if (nh >= 1)
      cat("  A_h, phi_h = amplitude and acrophase of harmonic h; t in hours from ", dance_origin_phrase(mod), "\n", sep = "")
    else
      cat("  t in hours from ", dance_origin_phrase(mod), "; no harmonics (trend-only model)\n", sep = "")
    if (trend_type == "linear") cat(sprintf("  beta = slope, in %s per hour\n", uu))
    if (trend_type == "log")
      cat(sprintf("  beta = log-trend coefficient, in %s per unit of log(1 + hours)\n", uu))
    if (trend_type == "exp_sat")
      cat(sprintf("  A_sat = the rise above beta_0 the trend approaches, in %s; tau = its time constant, %s\n",
                  uu, if (mixed && isTRUE(is.finite(ff$spec$tau)))
                    sprintf("held at %s h", fmt1(ff$spec$tau)) else "in hours, estimated per participant"))

    # The per-cell nonlinear model's block: A, tau and A/tau per cell with their
    # intervals, whether one tau is enough, and where A and tau are not
    # separately identified.
    print_sat_block <- function(sf, dvu) {
      if (is.null(sf)) return(invisible(NULL))
      hdr("Saturating trend per cell (nonlinear mixed model)")
      if (!isTRUE(sf$ok)) { cat("  Not available: ", sf$message, "\n", sep = ""); return(invisible(NULL)) }
      un <- if (!is.null(dvu) && nzchar(dvu)) dvu else "response units"
      cat(sprintf("  nlme, maximum likelihood; every parameter per cell, %s.\n",
                  if (!is.null(sf$tau_range)) sprintf("tau searched only within %s to %s h",
                                                      fmtn(sf$tau_range[1], 1), fmtn(sf$tau_range[2], 1))
                  else "tau on the log scale"))
      cat(sprintf("  Random structure: %s. Intervals on %d df.\n", sf$re_label, sf$df))
      for (i in seq_len(nrow(sf$table))) {
        r <- sf$table[i, ]
        cat(sprintf("  %-14s A %s [%s, %s] %s   tau %s [%s, %s] h   A/tau %s [%s, %s] %s/h   corr(A, log tau) %.2f\n",
                    r$cell, fmt2(r$A), fmt2(r$A_lo), fmt2(r$A_hi), un,
                    fmt2(r$tau), fmt2(r$tau_lo), fmt2(r$tau_hi),
                    fmt3(r$init_slope), fmt3(r$init_slope_lo), fmt3(r$init_slope_hi), un,
                    r$corr_A_logtau))
      }
      if (isTRUE(sf$lrt$ok))
        cat(sprintf("  One tau for all cells? Likelihood-ratio chi2(%d) = %.2f, p %s (one tau = %s h).\n",
                    sf$lrt$df, sf$lrt$statistic, dance_fmt_p(sf$lrt$p), fmt2(sf$lrt$tau_common)))
      for (f in dance_traj_sat_flags(sf)) cat("  ! ", f, "\n", sep = "")
      invisible(NULL)
    }

    # ---- 5. the fitted equations ---------------------------------------------
    # The level of a curve, beside its harmonics: the intercept, the time-averaged midline level (one
    # midline per curve, which every harmonic oscillates about) and the change
    # the trend makes over the recording.
    show_levels <- function(intercept, mesor = NA_real_, change = NA_real_) {
      un <- if (!is.null(dvu) && nzchar(dvu)) paste0(" ", dvu) else ""
      if (trend_type == "none") {
        if (is.finite(intercept))
          cat(sprintf("  Intercept = time-averaged midline level (no trend): %s%s\n", fmt3(intercept), un))
        return(invisible(NULL))
      }
      if (is.finite(intercept))
        cat(sprintf("  Intercept (midline at %s): %s%s\n", win_clock$start, fmt3(intercept), un))
      if (is.finite(mesor))
        cat(sprintf("  Time-averaged midline level (over %s): %s%s\n", win_clock$text, fmt3(mesor), un))
      if (is.finite(change))
        cat(sprintf("  Non-periodic change, %s: %s%s%s\n", win_clock$text,
                    if (change >= 0) "+" else "", fmt3(change), un))
    }
    show_curve <- function(label, b0, trend_coefs, amps, acros_rad, n_txt, coefs_for_peak = NULL,
                           peak = NULL, lev = NULL) {
      cat("\n", label, if (!is.null(n_txt)) paste0(" (", n_txt, ")") else "", ":\n", sep = "")
      cat("  ", dance_format_equation(b0, trend_type, trend_coefs, amps, acros_rad,
                                     period, mod$t_offset %||% 0), "\n", sep = "")
      if (!is.null(lev)) show_levels(lev$intercept %||% b0, lev$mesor %||% NA_real_,
                                     lev$change %||% NA_real_)
      for (h in seq_len(nh))
        cat(sprintf("  H%d: amplitude %s, acrophase %s%s\n", h, fmt3(amps[h]),
                    acro_clock(acros_rad[h], h),
                    if (h > 1) sprintf(" (%d maxima per day, all shown)", h) else ""))
      if (!is.null(peak)) {
        # on a log-scale run the value is also read back; a turning point where
        # nothing was sampled is the model's form, not an observation
        sc <- mod$scale %||% dance_scale_spec()
        v <- function(x) if (dance_scale_is_log(sc)) sprintf("%s (original scale %s)", fmt2(x), fmt2(dance_scale_back(x, sc)))
                         else fmt2(x)
        gp <- mod$gaps
        g <- function(t) if (!is.null(gp) && is.finite(t %||% NA_real_) && dance_in_gap(t, gp))
          " [in an unsampled interval: extrapolated, not observed]" else ""
        cat(sprintf("  Complete fitted curve: maximum %s at %s%s, minimum %s at %s%s%s\n",
                    v(peak$max_value), dance_clock_label(peak$max_clock, period, show_day = FALSE), g(peak$max_t),
                    v(peak$min_value), dance_clock_label(peak$min_clock, period, show_day = FALSE), g(peak$min_t),
                    if (isTRUE(peak$edge)) " [maximum on the window edge: not a turning point]" else ""))
      }
    }
    check_range <- function(yy, what) {
      if (!(is.finite(mod$dv_min) || is.finite(mod$dv_max))) return(invisible(NULL))
      # the admissible range is on the original scale: a log-scale fit is read back first
      lg <- dance_scale_is_log(mod$scale %||% list())
      bc <- dance_check_bounds(dance_scale_back(yy, mod$scale %||% list()), mod$dv_min, mod$dv_max)
      if (lg) what <- paste(what, "(read back on the original scale)")
      if (!bc$ok)
        cat(sprintf("  ! %s leaves the admissible range: fitted min %s, max %s. A model that predicts\n    impossible values is misspecified, not merely imprecise.\n",
                    what, fmt2(bc$min), fmt2(bc$max)))
      else
        cat(sprintf("  Fitted range over the window [%s, %s]: within the admissible range.\n",
                    fmt2(bc$min), fmt2(bc$max)))
    }

    if (mixed) {
      hdr("Fitted equations (fixed effects, per design cell)")
      cat("These are the curves drawn on the fitted-curves tab and on the comparison tab:\n")
      cat("the same fixed effects of the same model, with no participant deviation.\n")
      ce <- dance_traj_cell_equations(ff)
      # the helper returns list(ok, table, ...): the rows are its $table (reading
      # the list as the table meant no mixed summary ever printed the extremes)
      pk <- tryCatch(dance_traj_curve_peaks(ff, "full")$table, error = function(e) NULL)
      pr_full <- tryCatch(dance_traj_predict(ff, component = "full", n_time = 200), error = function(e) NULL)
      for (i in seq_len(nrow(ce$table))) {
        r <- ce$table[i, ]; cname <- r$cell
        amps <- vapply(seq_len(nh), function(h) r[[paste0("amplitude_", h)]], numeric(1))
        acr  <- vapply(seq_len(nh), function(h) r[[paste0("acrophase_rad_", h)]], numeric(1))
        n_txt <- if (is.finite(r$n_participants)) sprintf("%d participant(s), %d observations",
                                                         r$n_participants, r$n_obs) else NULL
        peak <- if (!is.null(pk) && cname %in% pk$cell) {
          q <- pk[pk$cell == cname, ][1, ]
          list(max_value = q$peak_fit, max_clock = q$peak_clock, max_t = q$peak_t,
               min_value = q$trough_fit, min_clock = q$trough_clock, min_t = q$trough_t,
               edge = !isTRUE(q$peak_interior))
        } else NULL
        show_curve(if (identical(cname, "(all)")) "Whole sample" else paste0("Cell ", cname),
                   r$intercept, ce$trend_coefs[[i]], amps, acr, n_txt, peak = peak,
                   lev = list(intercept = r$intercept, mesor = r$mesor %||% NA_real_,
                              change = r$change %||% NA_real_))
        if (!is.null(pr_full) && isTRUE(pr_full$ok))
          check_range(pr_full$table$fit[pr_full$table$cell == cname], "This cell's curve")
      }
      cat(if (nh >= 1) "\nAmplitude and acrophase are read off the cell's (cos, sin) fixed effects; their\n"
          else "\nThe level and trend quantities are linear functions of the cell's fixed effects; their\n")
      cat("intervals and the between-cell tests are on the comparison tab. Participant-level\n")
      cat("(shrunken) estimates are in the individual table.\n")
      if (identical(trend_type, "exp_sat")) print_sat_block(ff$sat, dvu)
    } else {
      if (is.null(pop)) return(invisible(NULL))
      hdr("Fitted equations (per-participant estimates, averaged)")
      cat("The intercept and the trend are arithmetic means of the per-participant fits, and\n")
      cat("the time-averaged midline level and the change are the means of the participants' own time-averaged midline levels and changes --\n")
      if (nh >= 1) {
        cat("the numbers the group tests compare. Amplitude and acrophase are amplitude-weighted\n")
        cat("VECTOR means of the per-participant (amplitude, acrophase) pairs, the population\n")
        cat("estimator for a circular quantity.\n")
      } else cat("the numbers the group tests compare.\n")
      peak_of <- function(coefs) {
        cpk <- dance_curve_peak_clock(coefs, mod)
        if (is.null(cpk)) return(NULL)
        list(max_value = cpk$peak_value, max_clock = cpk$peak_clock, max_t = cpk$peak_model,
             min_value = cpk$trough_value, min_clock = cpk$trough_clock, min_t = cpk$trough_model,
             edge = isTRUE(cpk$peak_at_edge))
      }
      show_curve("Pooled", pop$intercept, pop$trend_coefs, pop$mean_amplitudes,
                 pop$mean_acrophases_rad, sprintf("%d participants", nrow(params)),
                 peak = peak_of(pop$mean_coefs),
                 lev = list(intercept = pop$intercept,
                            mesor = pop$rhythm_adjusted_mean %||% NA_real_,
                            change = pop$trend_change %||%
                              mean(params$trend_change %||% NA_real_, na.rm = TRUE)))
      tt <- seq(min(mod$time_vec), max(mod$time_vec), length.out = 400)
      check_range(predict_from_coefs(pop$mean_coefs, tt, period, nh, trend_type,
                                     pop$t_offset %||% 0, 0), "The pooled curve")

      if (!is.null(mod$group_fits) && length(mod$group_fits) >= 1) {
        ga <- attr(mod$group_fits, "audit")
        n_in <- attr(mod$group_fits, "n_in_groups") %||% NA
        n_fit <- attr(mod$group_fits, "n_fitted") %||% nrow(params)
        cat(sprintf("\nBy %s: group sizes sum to %s of %s fitted participants%s.\n",
                    mod$group_var_name %||% "group", fmtn(n_in, 0), fmtn(n_fit, 0),
                    if (!is.null(ga) && ga$n_unassigned > 0)
                      sprintf("; %d without a usable label appear as UNASSIGNED", ga$n_unassigned) else ""))
        if (!is.null(ga) && length(ga$dropped_small) > 0)
          cat(sprintf("  Not summarised (fewer than 3 fitted participants): %s\n",
                      paste(ga$dropped_small, collapse = ", ")))
        for (g_name in names(mod$group_fits)) {
          g <- mod$group_fits[[g_name]]
          show_curve(paste0("Group '", g_name, "'"), g$intercept, g$trend_coefs,
                     g$mean_amplitudes, g$mean_acrophases_rad, sprintf("n = %d", g$n),
                     peak = peak_of(g$mean_coefs),
                     lev = list(intercept = g$intercept,
                                mesor = g$rhythm_adjusted_mean %||% NA_real_,
                                change = g$trend_change %||% NA_real_))
        }
        cat("\nGroup differences are tested on the comparison tab, on the per-participant\n")
        cat(if (nh >= 1) "estimates (MANOVA, population-mean cosinor, Watson-Williams).\n"
            else "estimates (MANOVA and Welch tests).\n")
      }
      if (identical(trend_type, "exp_sat")) {
        gv <- harmonic_group_var_eff()
        gvals <- if (!is.null(gv) && !identical(gv, "_none_")) values$covariates[[gv]] else NULL
        tsf <- dance_ts_frame(mod, gvals)
        sm <- if (!is.null(tsf)) dance_ts_sat_summary(tsf, mod) else NULL
        if (isTRUE(sm$ok)) {
          hdr("Saturating trend per group (means of the per-participant fits)")
          un <- if (!is.null(dvu) && nzchar(dvu)) dvu else "response units"
          held <- identical(mod$tau_spec$mode, "fixed")
          for (cl in unique(sm$table$cell)) {
            r <- function(q) sm$table[sm$table$quantity == q & sm$table$cell == cl, ]
            a <- r("A_sat"); s0 <- r("init_slope")
            tau_txt <- if (held) sprintf("tau held at %s h", fmt1(mod$tau_spec$value)) else {
              tq <- r("tau"); sprintf("tau %s [%s, %s] h", fmt2(tq$estimate), fmt2(tq$lo), fmt2(tq$hi)) }
            cat(sprintf("  %-14s A %s [%s, %s] %s   %s   A/tau %s [%s, %s] %s/h  (n = %d)\n",
                        cl, fmt2(a$estimate), fmt2(a$lo), fmt2(a$hi), un, tau_txt,
                        fmt3(s0$estimate), fmt3(s0$lo), fmt3(s0$hi), un, as.integer(a$n)))
          }
          cat("  95% t intervals across participants. Each participant's fit estimates A and tau\n")
          cat("  jointly; over a short recording they trade off, so A/tau and the change over the\n")
          cat("  recording are steadier than A or tau alone.\n")
        }
      }
    }

    # ---- 6. information criteria of the fitted model ---------------------------
    hdr("Information criteria of the fitted model")
    if (mixed) {
      m <- ff$model
      # the data's log-likelihood: for AR(1) residuals the whitened fit's plus
      # log|det W|, with phi counted as a parameter
      ll <- dance_traj_loglik(ff)
      if (!is.null(ll)) {
        cat(sprintf("  logLik %s (%s, %d parameters%s)   AIC %s   BIC %s\n",
                    fmt2(ll$logLik), if (isTRUE(ll$REML)) "REML" else "ML", as.integer(ll$df),
                    if (isTRUE(ff$phi > 0)) ", phi included" else "",
                    fmt2(ll$AIC), fmt2(ll$BIC)))
        if (isTRUE(ff$REML))
          cat("  REML criteria compare models with the SAME fixed effects only (different random\n",
              "  structures); to compare fixed effects, the comparison tab refits by ML.\n", sep = "")
        if (isTRUE(ff$tau_estimated))
          cat("  tau was estimated (counted as a parameter): another run's REML criteria at a different\n",
              "  tau have a different fixed-effect design and are not comparable with these.\n", sep = "")
        # INDEPENDENT AGAINST AR(1) RESIDUALS: the one pair of fitted models the
        # likelihood ratio, AIC and BIC all come from
        ct <- ff$residual_ar$comparison
        if (!is.null(ct)) {
          cat(sprintf("\n  Residual model comparison (%s; same observations, fixed effects and random structure %s):\n",
                      ct$likelihood[1], ct$random_effects[1]))
          for (i in seq_len(nrow(ct)))
            cat(sprintf("    %-22s phi %-6s %s logLik %s  k %d  AIC %s  BIC %s\n", ct$residuals[i],
                        fmt3(ct$phi[i]), if (is.finite(ct$tau[i])) sprintf("tau %-6s", fmt2(ct$tau[i])) else "",
                        fmt2(ct$logLik[i]), as.integer(ct$df[i]), fmt2(ct$AIC[i]), fmt2(ct$BIC[i])))
          lr <- ff$residual_ar$lrt
          cat(sprintf("    likelihood ratio %s on 1 df, p %s (half the chi-square(1) tail: phi = 0 is on the boundary)\n",
                      fmt2(lr$statistic), if (lr$p < 0.001) "< .001" else sprintf("= %.3f", lr$p)))
        }
      } else cat("  not available for this fit\n")
    } else if (any(c("aic", "aicc", "bic") %in% names(params))) {
      k_par <- dance_model_npar(trend_type, nh) + 1L
      cat(sprintf("  Specification %s, fitted per participant on n = %s observations, k = %s parameters\n",
                  dance_model_label(trend_type, nh), fmtn(length(mod$time_vec), 0), fmtn(k_par, 0)))
      for (nmi in c("aic", "aicc", "bic")) {
        if (!nmi %in% names(params)) next
        v <- suppressWarnings(as.numeric(params[[nmi]])); v <- v[is.finite(v)]
        if (!length(v)) next
        cat(sprintf("    mean %-4s = %s  (SD %s over %s participants)\n",
                    toupper(nmi), fmt2(mean(v)), fmt2(stats::sd(v)), fmtn(length(v), 0)))
      }
      cat("  Means over participants of a per-participant criterion, not the criterion of one\n")
      cat("  pooled fit. Compare them only against the same quantity from another specification,\n")
      cat("  which is what the Delta-AICc table does.\n")
    } else cat("  not available\n")

    # ---- 7. model comparison -----------------------------------------------------
    hdr("Model comparison")
    if (mixed) {
      cat("Random-effects ladder (the fullest structure that converged is the one used):\n")
      if (length(ff$attempts)) {
        for (at in ff$attempts)
          cat(sprintf("  %d. %-52s %s\n", at$rung, at$formula,
                      if (isTRUE(at$skipped)) "not refitted (structure carried over)"
                      else if (!isTRUE(at$fitted)) "did not fit"
                      else if (!isTRUE(at$converged)) "did not converge"
                      else if (isTRUE(at$singular)) "singular"
                      else "accepted"))
      } else cat(sprintf("  rung %d of %d: %s\n", ff$re_rung, ff$n_rungs, ff$re_label))
      if (isTRUE(ff$singular))
        cat("  A singular fit is a converged fit at a boundary (a variance at zero); the fixed-effect\n",
            "  tests stand and the term is kept.\n", sep = "")
      cal <- dance_traj_calibration(ff, dfm, "full")
      cat("\nCalibration of the omnibus tests: ", if (isTRUE(cal$validated)) "provisional" else "NOT validated", "\n", sep = "")
      cat("  ", cal$calibration, "\n", sep = "")
      cat("The design-factor tests (whole trajectory, shape, circadian, trend, level) and the\n")
      cat("pairwise comparisons are on the comparison tab.\n")
      ms <- tryCatch(harmonic_traj_model_set(), error = function(e) NULL)
      if (!is.null(ms)) { cat("\n"); print_model_set(ms) }
      else if (!isTRUE(mod$model_selection_requested))
        cat("Model comparison not run (enable 'Compare nested models' under Advanced).\n")
    } else {
      if (!is.null(mod$model_selection)) {
        print_model_set(mod$model_selection)
      } else {
        cat("Nested-model comparison not run (enable 'Compare nested models' under Advanced).\n")
      }
      cn <- mod$conditioning
      if (!is.null(cn) && !is.null(cn$tau_fixed_delta_aic)) {
        cat(sprintf("Free tau vs tau held at %s h: Delta-AIC = %s (%s)\n",
                    fmt1(cn$tau_fixed_value), fmt2(cn$tau_fixed_delta_aic),
                    if (cn$tau_fixed_delta_aic > 0)
                      "the free-tau fit is NOT better by AIC: tau is not identified by these data"
                    else "the free-tau fit is preferred"))
        cat(sprintf("  AIC(free) - AIC(fixed), averaged over the %s participant(s) scorable in both fits.\n",
                    fmtn(cn$tau_fixed_n %||% NA, 0)))
      } else if (!is.null(cn) && isTRUE(cn$tau_fixed_skipped)) {
        cat("Free-tau vs fixed-tau check: NOT RUN -- enter a value in 'tau held at (h)'.\n")
      } else if (identical(mod$tau_spec$mode, "fixed") && identical(trend_type, "exp_sat")) {
        cat(sprintf("Free-tau vs fixed-tau check: not applicable -- tau was held at %s h for every participant.\n",
                    fmt1(mod$tau_spec$value)))
      }
    }

    # ---- 8. diagnostics ----------------------------------------------------------
    td <- tryCatch(harmonic_tau_diag(), error = function(e) NULL)
    if (!is.null(td) && isTRUE(td$ok)) {
      hdr("Is tau identified?")
      for (i in seq_len(nrow(td$rows))) cat(sprintf("  %-22s %s\n", td$rows$check[i], td$rows$value[i]))
      cat("  Verdict: ", td$status, ". ", strwrap(td$message, 86, prefix = "  ", initial = ""), sep = "\n")
    }
    hdr("Diagnostics")
    if (mixed) {
      m <- ff$model
      cat(sprintf("  Residual SD (sigma): %s\n", fmt4(stats::sigma(m))))
      r2 <- dance_traj_r2(ff)
      if (!is.null(r2))
        cat(sprintf("  R-squared: marginal %s (fixed effects), conditional %s (fixed + random)\n    [%s]\n",
                    fmt3(r2$marginal), fmt3(r2$conditional), r2$method))
      cat(sprintf("  Convergence %s; singular %s; fixed-effect rank %s.\n",
                  if (isTRUE(ff$converged)) "ok" else "FAILED",
                  if (isTRUE(ff$singular)) "yes (boundary, kept)" else "no",
                  if (isTRUE(ff$rank_deficient)) "DEFICIENT" else "full"))
      # THE RESIDUAL AUTOCORRELATION: what the AR(1) estimated, or -- for an
      # independent-residual fit -- whether independence holds
      car1_fit <- isTRUE(ff$phi > 0) || !is.null(ff$residual_ar)
      cat(paste(strwrap(dance_traj_residual_statement(ff), 88, initial = "  ", prefix = "    "),
                collapse = "\n"), "\n", sep = "")
      lg <- tryCatch(dance_traj_resid_lag1(ff, if (car1_fit) "normalized" else "raw"),
                     error = function(e) NULL)
      if (!is.null(lg)) {
        cat(sprintf("  %s residuals of a curve: consecutive ones correlate r = %s (%d pairs, median gap %s h).\n",
                    if (car1_fit) "Normalized" else "Conditional", fmt2(lg$r), lg$n_pairs,
                    fmtn(lg$median_gap, 1)))
        # no threshold is applied to r: the AR(1) model's likelihood-ratio test
        # is the test of independence
        if (!car1_fit)
          cat("  Independence is assumed. The AR(1) residual model (Model Specification) estimates\n",
              "  the autocorrelation and tests it against independence.\n", sep = "")
      }
      cat("  Residual normality and the residual plots are on the diagnostics tab.\n")
    } else {
      cat(sprintf("  R-squared per participant: mean %s, range [%s, %s]\n",
                  fmt3(mean(params$r_squared, na.rm = TRUE)),
                  fmt3(min(params$r_squared, na.rm = TRUE)),
                  fmt3(max(params$r_squared, na.rm = TRUE))))
      n_sig <- sum(params$p_value < 0.05, na.rm = TRUE)
      if (nh >= 1)
        cat(sprintf("  Detectable rhythms (zero-amplitude F test, harmonics given the trend, p < .05): %d / %d (%s%%)\n",
                    n_sig, nrow(params), fmt1(100 * n_sig / nrow(params))))
      if (!is.null(mod$bingham_summary)) {
        for (h in seq_len(nh)) {
          b <- mod$bingham_summary[[h]]; if (is.null(b)) next
          cat(sprintf("  H%d acrophase identified (joint region excludes the origin) in %d / %d participants (%s%%)\n",
                      h, b$n_identified, b$n, fmt1(100 * b$n_identified / b$n)))
        }
      }
      if (!is.null(mod$boot_results)) {
        br <- mod$boot_results
        cat(sprintf("  Bootstrap 95%% %s CIs (B = %d, %s resampling%s): intercept [%s, %s]; H1 amplitude [%s, %s]; H1 acrophase [%s, %s]\n",
                    br$ci_method %||% "percentile", br$B, br$resample_unit %||% "participant",
                    if (!is.null(br$seed)) sprintf(", seed %d", as.integer(br$seed)) else "",
                    fmt3(br$mesor_ci[1]), fmt3(br$mesor_ci[2]),
                    fmt3(br$amplitude_ci[1]), fmt3(br$amplitude_ci[2]),
                    dance_acrophase_label(hours = br$acrophase_ci[1], period = period, harmonic = 1,
                                          clock_origin = clock_o, all = FALSE),
                    dance_acrophase_label(hours = br$acrophase_ci[2], period = period, harmonic = 1,
                                          clock_origin = clock_o, all = FALSE)))
        if (!is.null(br$acrophase_ci_circular) && isTRUE(br$acrophase_ci_circular$wraps))
          cat("    (the acrophase interval wraps past the origin, so its endpoints run high to low)\n")
      }
      im <- pop$indiv_means
      if (!is.null(im) && !is.null(im$unique_S) && is.finite(im$unique_S))
        cat(sprintf("  Variance shares (commonality): trend %s%%, rhythm %s%%, shared %s%% of the total R-squared\n",
                    fmt1(im$percent_S), fmt1(im$percent_C), fmt1(im$percent_shared)))
      cat("  Residual normality and the residual plots are on the diagnostics tab.\n")
    }

    invisible(NULL)
  }

  output$harmonic_summary <- renderPrint({ .print_harmonic_summary() })

  # The table under the text: a spread of the per-participant quantities. Under
  # the two-stage approach these are the independent per-participant fits;
  # under the mixed-effects approach they are the conditional (shrunken)
  # participant estimates of the one model, and the heading says which.
  output$harmonic_parameters_table <- renderUI({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    .co <- dance_clock_origin(mod)
    .to_clock <- function(v) (v + .co) %% mod$period
    rows <- list()
    push <- function(name, x, clock = FALSE, key = NA_character_) {
      x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
      if (!length(x)) return(invisible(NULL))
      rows[[length(rows) + 1L]] <<- data.frame(
        key = key, Parameter = name,
        Mean = round(if (clock) .to_clock(mean(x)) else mean(x), 3),
        SD = round(stats::sd(x), 3),
        Min = round(if (clock) .to_clock(min(x)) else min(x), 3),
        Max = round(if (clock) .to_clock(max(x)) else max(x), 3),
        stringsAsFactors = FALSE)
    }
    if (harmonic_is_mixed()) {
      ff <- harmonic_traj(); req(isTRUE(ff$ok))
      pt <- dance_traj_participant_table(ff); req(isTRUE(pt$ok))
      tb <- pt$table
      has_tr <- !identical(ff$spec$trend %||% "none", "none")
      push(if (has_tr) paste0("Intercept (midline at ", dance_origin_phrase(ff), ")") else "Intercept = time-averaged midline level (no trend)",
           tb$intercept, key = "intercept")
      if (has_tr) {
        push("Time-averaged midline level", tb$mesor, key = "mesor")
        push("Non-periodic change over the recording", tb$change, key = "change")
      }
      for (tm in ff$spec$trend_terms)
        push(paste0("Trend: ", dance_traj_trend_coef_label(ff$spec$trend, ff$spec$tau, ff$dv_units,
                                                 estimated = isTRUE(ff$tau_estimated))),
             tb[[tm]], key = "trend")
      for (h in seq_len(ff$spec$n_harmonics)) {
        push(paste0("Amplitude H", h), tb[[paste0("amplitude_", h)]], key = sprintf("amplitude%d", h))
        push(paste0("Acrophase H", h, " (clock h)"), tb[[paste0("acrophase_time_", h)]], clock = TRUE, key = sprintf("phase%d", h))
      }
      title <- sprintf("Participant estimates (conditional modes of the one model, %d curves)", nrow(tb))
      note <- pt$note
    } else {
      params <- mod$individual_params
      tr2 <- mod$trend_type %||% "none"
      lab2 <- function(w) dance_ts_pair_label(w, mod$period %||% 24, tr2, mod$dv_units)
      push(lab2("intercept"), params$mesor, key = "intercept")
      if (!identical(tr2, "none")) {
        push(lab2("mesor"), params$mesor_adj, key = "mesor")
        push(lab2("change"), params$trend_change %||%
               dance_ts_trend_change(mod, params), key = "change")
        for (tc in switch(tr2, linear = "trend_linear", log = "trend_log",
                          exp_sat = c("A_sat", "tau", "init_slope"), character(0)))
          push(paste0("Trend: ", lab2(tc)),
               params[[tc]] %||% if (identical(tc, "init_slope")) params$A_sat / params$tau, key = tc)
      }
      for (h in seq_len(mod$n_harmonics)) {
        push(paste0("Amplitude H", h), params[[paste0("amplitude_", h)]], key = sprintf("amplitude%d", h))
        push(paste0("Acrophase H", h, " (clock h)"), params[[paste0("acrophase_time_", h)]], clock = TRUE, key = sprintf("phase%d", h))
      }
      push("R\u00b2", params$r_squared, key = "r_squared")
      push("% Rhythm", params$percent_rhythm, key = "pct_rhythm")
      title <- sprintf("Per-participant fits (%d participants)", nrow(params))
      note <- paste("Arithmetic spread of the independent per-participant estimates. The",
                    "acrophase mean here is arithmetic; the circular (vector) mean is in",
                    "the summary above.")
    }
    summary_df <- do.call(rbind, rows)
    # the table with each row's equation one click away
    cell <- function(x, mono = TRUE) tags$td(style = paste0("padding:4px 12px;border:1px solid #ddd;", if (mono) "font-family:monospace;" else ""), x)
    tagList(
      h4(title),
      tags$table(style = "border-collapse:collapse;margin-bottom:6px",
        tags$thead(tags$tr(lapply(c("Parameter", "Mean", "SD", "Min", "Max"), function(h)
          tags$th(style = "padding:4px 12px;border:1px solid #ddd;background:#f5f5f5", h)))),
        tags$tbody(lapply(seq_len(nrow(summary_df)), function(i) { r <- summary_df[i, ]
          tags$tr(cell(tagList(r$Parameter, if (!is.na(r$key)) dance_eq_link(r$key)), mono = FALSE),
                  cell(format(r$Mean)), cell(format(r$SD)), cell(format(r$Min)), cell(format(r$Max))) }))),
      helpText(note)
    )
  })
  
  # Fitted curves plot
  harmonic_fit_plot_build <- function() {
    req(values$harmonic_model)
    mod <- values$harmonic_model
    
    # from the time origin when the curves are drawn back to it (display only)
    fo <- harmonic_traj_from_origin()
    time_fine <- seq(if (fo) 0 else min(mod$time_vec), max(mod$time_vec), length.out = 200)
    subject_select <- input$harmonic_subject_select
    if(is.null(subject_select)) subject_select <- "mean"
    
    p <- plot_ly()

    if (harmonic_is_mixed()) {
      # ======================================================================
      # MIXED-EFFECTS: the cell curves ARE the ones tab 6 draws -- the same
      # dance_traj_predict() call on the same fit -- so the two tabs cannot
      # show different trajectories. Participants are conditional predictions.
      # ======================================================================
      ff <- harmonic_traj(); req(isTRUE(ff$ok))
      pr <- dance_traj_predict(ff, conf = 0.95, band = "pointwise",
                               component = "full", times = time_fine)
      req(isTRUE(pr$ok))
      cols <- dance_group_colors(pr$cells)
      sel <- subject_select
      one <- !(sel %in% c("all", "mean"))
      if (identical(sel, "all") || one) {
        pp <- dance_traj_participant_predict(ff, times = pr$times)
        if (isTRUE(pp$ok)) {
          keep <- if (one) sel else unique(pp$table$curve)
          for (cl in keep) {
            dcl <- pp$table[pp$table$curve == cl, , drop = FALSE]
            if (!nrow(dcl)) next
            col <- if (dcl$cell[1] %in% names(cols)) cols[[dcl$cell[1]]] else "#777777"
            p <- p %>% add_lines(
              x = dcl$t, y = dcl$fit,
              name = if (one) sprintf("Participant %s (shrunken)", dcl$subject[1])
                     else sprintf("%s participant", dcl$cell[1]),
              legendgroup = if (one) "participant" else paste0("pp_", dcl$cell[1]),
              showlegend = one, meta = if (one) "dance_fg" else "dance_bg",
              line = list(color = dance_group_rgba(col, if (one) 0.95 else 0.30),
                          width = if (one) 2.2 else 1))
          }
        }
      }
      for (cl in pr$cells) {
        d <- pr$table[pr$table$cell == cl, , drop = FALSE]
        if (isTRUE(input$harmonic_show_ci))
          p <- p %>% add_ribbons(x = d$t, ymin = d$lo, ymax = d$hi, name = cl,
                                 legendgroup = cl, line = list(width = 0),
                                 fillcolor = dance_group_rgba(cols[[cl]], 0.16),
                                 showlegend = FALSE, hoverinfo = "skip")
        p <- p %>% add_lines(x = d$t, y = d$fit, name = cl, legendgroup = cl,
                             line = list(color = cols[[cl]], width = 2.6,
                                         dash = if (one) "dot" else "solid"))
      }
      if (isTRUE(input$harmonic_show_data)) {
        dd <- ff$spec$data
        dts <- ff$spec$design_terms
        key <- if (length(dts))
          do.call(paste, c(lapply(dts, function(f) as.character(dd[[f]])), list(sep = " x ")))
          else rep(pr$cells[1], nrow(dd))
        cvn <- if ("curve" %in% names(dd)) "curve" else "subject"
        for (cl in pr$cells) {
          i <- key == cl
          if (one) i <- i & as.character(dd[[cvn]]) == sel
          if (!any(i)) next
          # ONE PARTICIPANT: their data belong to THEIR legend entry, not to the
          # group's -- hiding the group's curve must not hide this person's data
          p <- dance_add_raw(p, dd$t[i], dd$y[i], dd[[cvn]][i], cols[[cl]],
                             style = input$harmonic_raw_style %||% "points",
                             legendgroup = if (one) "participant" else cl,
                             name = if (one) sprintf("Participant %s data", sel) else cl,
                             grid = sort(unique(dd$t)), showlegend = one)
        }
      }
      # 4: THE COMPONENTS per cell from the one model: each harmonic around the
      # cell's intercept, and the midline (intercept + trend, counted from the
      # time origin) -- each its own legend entry, so each can be switched off
      if (isTRUE(input$harmonic_show_components) && !one) {
        K <- as.integer(ff$spec$n_harmonics %||% 0L)
        has_tr <- !identical(ff$spec$trend %||% "none", "none")
        pv <- function(cmp, ref = NULL) {
          r <- tryCatch(dance_traj_predict(ff, times = time_fine, component = cmp, ref_time = ref),
                        error = function(e) NULL)
          if (isTRUE(r$ok)) r$table else NULL
        }
        ph <- if (K >= 1L) pv("harmonics") else NULL
        pt <- if (has_tr) pv("trend", ref = ff$spec$t0) else NULL
        hh <- if (K > 1L) lapply(seq_len(K), function(h) pv(sprintf("harmonic%d", h))) else list(ph)
        for (cl in pr$cells) {
          dfull <- pr$table$fit[pr$table$cell == cl]
          icpt <- dfull - (if (!is.null(ph)) ph$fit[ph$cell == cl] else 0) -
                          (if (!is.null(pt)) pt$fit[pt$cell == cl] else 0)
          for (h in seq_len(K)) {
            dh <- hh[[h]]; if (is.null(dh)) next
            p <- p %>% add_lines(x = time_fine, y = icpt + dh$fit[dh$cell == cl],
                                 name = sprintf("%s: H%d (%s h)", cl, h, fmtn(mod$period / h, 1)),
                                 legendgroup = paste0("cmp_", cl, "_h", h),
                                 line = list(color = cols[[cl]], width = 1.4, dash = c("dot", "dashdot", "longdashdot")[(h - 1) %% 3 + 1]))
          }
          if (!is.null(pt))
            p <- p %>% add_lines(x = time_fine, y = icpt + pt$fit[pt$cell == cl],
                                 name = sprintf("%s: %s", cl, get_trend_label(mod$trend_type)),
                                 legendgroup = paste0("cmp_", cl, "_trend"),
                                 line = list(color = cols[[cl]], width = 1.4, dash = "dash"))
        }
      }
    } else {
      # ======================================================================
      # TWO-STAGE: one OLS cosinor per participant. The group (or pooled) line
      # and its band come from dance_ts_group_curves() -- the SAME call the
      # comparison tab makes -- so the two tabs draw the same curve: the
      # group's mean-coefficient curve with a pointwise band from the spread
      # of the participants' own fitted curves. Participants are their own
      # fits. (The band this replaces scaled the whole curve by the SE of the
      # first-harmonic amplitude, which is not an interval for anything.)
      # ======================================================================
      gv <- harmonic_group_var_eff()
      grouped <- !is.null(mod$group_fits) && length(mod$group_fits) >= 1 &&
        !is.null(gv) && !identical(gv, "_none_")
      gvals <- if (grouped) values$covariates[[gv]] else NULL
      one <- !(subject_select %in% c("all", "mean"))
      # the components of a mean-coefficient curve, on the layout
      # c(constant, trend coefficients..., cos_1, sin_1, ...) predict_from_coefs() uses
      comp_from_coefs <- function(coefs) {
        nh <- mod$n_harmonics; K <- length(coefs) - 1L - 2L * nh
        mesor <- unname(coefs[1]); tr <- if (K > 0) unname(coefs[1 + seq_len(K)]) else numeric(0)
        toff <- mod$t_offset %||% 0
        trend <- switch(mod$trend_type %||% "none",
          linear  = if (K >= 1) tr[1] * time_fine,
          log     = if (K >= 1) tr[1] * log(time_fine - toff + 1),
          exp_sat = if (K >= 2 && is.finite(tr[2]) && tr[2] > 0)
                      tr[1] * (1 - exp(-(time_fine - toff) / tr[2])),
          NULL)
        harm <- lapply(seq_len(nh), function(h) {
          a <- unname(coefs[1 + K + 2 * h - 1]); b <- unname(coefs[1 + K + 2 * h])
          w <- 2 * pi * h / mod$period
          mesor + a * cos(w * time_fine) + b * sin(w * time_fine)
        })
        list(mesor = mesor, trend = if (is.null(trend)) NULL else mesor + trend, harm = harm)
      }

      if (one) {
        i <- as.integer(subject_select)
        fit_i <- mod$individual_fits[[i]]
        if (!is.null(fit_i) && isTRUE(fit_i$success)) {
          p <- p %>% add_lines(x = time_fine, y = predict_cosinor(fit_i, time_fine),
                               line = list(color = DANCE_SERIES1, width = 2),
                               name = paste("Subject", i))
          if (isTRUE(input$harmonic_show_data)) {
            if (identical(input$harmonic_raw_style %||% "points", "lines")) {
              pth <- dance_raw_paths(fit_i$time, fit_i$y, rep("one", length(fit_i$time)),
                                     grid = sort(unique(mod$time_vec)))
              p <- p %>% add_lines(x = pth$x, y = pth$y, connectgaps = FALSE,
                                   line = list(color = DANCE_SERIES1, width = 1.2),
                                   name = "Observed data")
            } else
              p <- p %>% add_markers(x = fit_i$time, y = fit_i$y,
                                     marker = list(color = DANCE_SERIES1, size = 9),
                                     name = "Observed data")
          }
          if (isTRUE(input$harmonic_show_components) && mod$n_harmonics >= 1) {
            components <- get_harmonic_components(fit_i, time_fine)
            ccol <- dance_component_colors(max(mod$n_harmonics, 1))
            for (h in seq_len(mod$n_harmonics))
              p <- p %>% add_lines(x = time_fine, y = components$mesor[1] + components[[paste0("harmonic_", h)]],
                                   line = list(color = ccol[h], width = 1.5, dash = "dot"),
                                   name = sprintf("H%d (%s h)", h, fmtn(mod$period / h, 1)))
            if (!is.null(components$trend) && mod$trend_type != "none")
              p <- p %>% add_lines(x = time_fine, y = components$mesor[1] + components$trend,
                                   line = list(color = "black", width = 1.5, dash = "dash"),
                                   name = get_trend_label(mod$trend_type))
          }
        } else {
          fail_msg <- paste("Subject", i, "fit failed")
          if (!is.null(fit_i) && !is.null(fit_i$n_valid))
            fail_msg <- paste0(fail_msg, "\n(", fit_i$n_valid, " valid points, need ", fit_i$n_required, "+)")
          if (!is.null(fit_i) && !is.null(fit_i$message))
            fail_msg <- paste0(fail_msg, "\nReason: ", fit_i$message)
          p <- p %>% add_annotations(x = 0.5, y = 0.5, text = fail_msg, showarrow = FALSE,
                                     xref = "paper", yref = "paper",
                                     font = list(size = 14, color = DANCE_ALERT))
        }
      } else {
        gc <- dance_ts_group_curves(mod, gvals, time_fine, include_trend = TRUE, conf = 0.95)
        cells <- if (!is.null(gc)) gc$cells else character(0)
        cols <- if (grouped) dance_group_colors(cells)
                else stats::setNames(as.list(rep(DANCE_EMPHASIS, length(cells))), cells)
        pcol <- function(cl) if (cl %in% names(cols)) cols[[cl]] else "#777777"
        cell_of <- function(i) {
          if (!grouped) return("(all)")
          cl <- as.character(gvals[i]); if (is.na(cl) || !nzchar(cl)) NA_character_ else cl
        }
        if (identical(subject_select, "all")) {
          for (i in seq_along(mod$individual_fits)) {
            fit_i <- mod$individual_fits[[i]]
            if (is.null(fit_i) || !isTRUE(fit_i$success)) next
            cl <- cell_of(i); if (is.na(cl)) next
            p <- p %>% add_lines(x = time_fine, y = predict_cosinor(fit_i, time_fine),
                                 name = if (grouped) sprintf("%s participant", cl) else "participant",
                                 legendgroup = paste0("pp_", cl), showlegend = FALSE, meta = "dance_bg",
                                 line = list(color = dance_group_rgba(pcol(cl), 0.35), width = 1))
          }
        }
        for (cl in cells) {
          d <- gc$table[gc$table$cell == cl, , drop = FALSE]
          if (!any(is.finite(d$fit))) next
          if (isTRUE(input$harmonic_show_ci))
            p <- p %>% add_ribbons(x = d$t, ymin = d$lo, ymax = d$hi, name = cl, legendgroup = cl,
                                   line = list(width = 0),
                                   fillcolor = dance_group_rgba(pcol(cl), 0.16),
                                   showlegend = FALSE, hoverinfo = "skip")
          p <- p %>% add_lines(x = d$t, y = d$fit, legendgroup = cl,
                               name = if (grouped) paste("Group:", cl) else "Population mean",
                               line = list(color = pcol(cl), width = 2.6))
        }
        if (isTRUE(input$harmonic_show_components) && mod$n_harmonics >= 1) {
          ccol <- dance_component_colors(max(mod$n_harmonics, 1))
          for (cl in cells) {
            coefs <- if (grouped) mod$group_fits[[cl]]$mean_coefs else mod$pop_mean_fit$mean_coefs
            if (is.null(coefs)) next
            cp <- comp_from_coefs(coefs)
            for (h in seq_len(mod$n_harmonics))
              p <- p %>% add_lines(x = time_fine, y = cp$harm[[h]], legendgroup = cl,
                                   name = if (grouped) sprintf("H%d (%s)", h, cl)
                                          else sprintf("H%d (%s h)", h, fmtn(mod$period / h, 1)),
                                   line = list(color = if (grouped) pcol(cl) else ccol[h],
                                               width = 1.5, dash = "dot"))
            if (!is.null(cp$trend))
              p <- p %>% add_lines(x = time_fine, y = cp$trend, legendgroup = cl,
                                   name = if (grouped) sprintf("%s (%s)", get_trend_label(mod$trend_type), cl)
                                          else get_trend_label(mod$trend_type),
                                   line = list(color = if (grouped) pcol(cl) else "black",
                                               width = 1.5, dash = "dash"))
          }
        }
        if (isTRUE(input$harmonic_show_data)) {
          # one trace per group: points, or one faint line per participant
          # broken at their missing values
          grid_t <- sort(unique(mod$time_vec))
          by_cell <- list()
          for (i in seq_along(mod$individual_fits)) {
            fit_i <- mod$individual_fits[[i]]
            if (is.null(fit_i) || !isTRUE(fit_i$success)) next
            cl <- cell_of(i); if (is.na(cl)) next
            by_cell[[cl]] <- rbind(by_cell[[cl]],
                                   data.frame(t = fit_i$time, y = fit_i$y, curve = i))
          }
          for (cl in names(by_cell)) {
            b <- by_cell[[cl]]
            p <- dance_add_raw(p, b$t, b$y, b$curve, pcol(cl),
                               style = input$harmonic_raw_style %||% "points",
                               legendgroup = cl, name = cl, grid = grid_t)
          }
        }
      }
    }
    
    # ========================================================================
    # X AXIS: linear time underneath, CLOCK TIME on the labels and the hover
    #
    # The model is fitted on unwrapped linear time (8, 9, ... 30) and has to be:
    # the harmonics would not care -- cos(2*pi*h*t/T) gives the same value at
    # t = 3 and t = 27 -- but the TREND is not periodic, so 08:00 on day one and
    # 08:00 on day two must be different values of t or the two days collapse
    # onto one point and the homeostatic rise cannot be estimated at all.
    #
    # So linear time stays the computational axis and clock time is purely a
    # display transform, applied here and in the hover text. Nothing in this
    # block feeds a fit.
    #
    # What was wrong before: labels appeared only when the recording happened to
    # wrap past the period, so a within-day recording got bare numbers; the
    # label was built as paste0(t %% period, ":00"), which renders a half-past
    # tick as "8.5:00"; there was no zero padding and no day marker, so 08:00 on
    # the first day and on the second were indistinguishable; and the HOVER was
    # never converted at all, which is why pointing at the curve reported
    # 27.01508 instead of 03:01.
    # ========================================================================
    # The plot's x coordinates are MODEL time. Under
    # time_origin = "first_observation" that starts at 0 while the recording
    # started at 08:00, so the labels must add the shift back or the axis reads
    # eight hours early -- which is exactly what it did: the fit appeared to
    # start at midnight, and flipping the toggle looked like it inverted the
    # setting. The shift is applied to the TICK TEXT and the hover only; the
    # tick POSITIONS stay on the model's own axis, because that is where the
    # data are drawn.
    shift <- mod$origin_shift %||% 0
    time_range <- range(c(mod$time_vec, if (fo) 0), na.rm = TRUE)
    ticks <- dance_clock_ticks(time_range + shift, mod$period)

    x_axis <- list(
      title = if (mod$period == 24) "Clock time" else sprintf("Time (period = %g)", mod$period)
    )
    if (!is.null(ticks)) {
      x_axis$tickmode <- "array"
      x_axis$tickvals <- ticks$vals - shift      # back onto the model axis
      x_axis$ticktext <- ticks$text
    }
    # A recording that crosses midnight has two 08:00s on the same axis. Mark
    # each period boundary so the reader can see which day a point belongs to.
    day_lines <- list()
    if (diff(time_range) > mod$period * 0.5) {
      cr <- time_range + shift                   # midnight is a CLOCK event
      bnds <- seq(ceiling(cr[1] / mod$period) * mod$period, cr[2], by = mod$period)
      bnds <- bnds[bnds > cr[1] & bnds < cr[2]] - shift
      day_lines <- lapply(bnds, function(b) list(
        type = "line", x0 = b, x1 = b, yref = "paper", y0 = 0, y1 = 1,
        line = list(color = "rgba(11,11,11,0.25)", width = 1, dash = "dot")))
    }

    # Convert the hover on EVERY trace that carries an x in model time. Traces
    # already carrying their own text (the CI band, annotations) are left alone.
    for (i in seq_along(p$x$attrs)) {
      a <- p$x$attrs[[i]]
      if (is.null(a$x)) next
      xv <- tryCatch(as.numeric(a$x), warning = function(w) NULL, error = function(e) NULL)
      if (is.null(xv) || !any(is.finite(xv))) next
      # The whole hover string goes in `text` with hoverinfo = "text", rather
      # than a hovertemplate: plotly recycles a scalar template to one copy per
      # point (I() does not prevent it), and `text` is an array we need anyway.
      yv <- tryCatch(as.numeric(a$y), warning = function(w) NULL, error = function(e) NULL)
      nm <- if (!is.null(a$name)) as.character(a$name) else "fit"
      dvl <- if (!is.null(mod$dv_name)) mod$dv_name else "Response"
      xc <- xv + shift                           # model time -> clock time
      p$x$attrs[[i]]$text <- if (is.null(yv) || length(yv) != length(xv))
        sprintf("%s<br>%s", dance_clock_label(xc, mod$period), nm)
      else
        sprintf("%s<br>%s: %s<br>%s", dance_clock_label(xc, mod$period), dvl, fmt2(yv), nm)
      p$x$attrs[[i]]$hoverinfo <- "text"
    }

    p %>% layout(
      title = "Harmonic Regression Fit",
      xaxis = x_axis,
      yaxis = list(title = if (!is.null(mod$dv_name))
        paste0(mod$dv_name, if (!is.null(mod$dv_units)) paste0(" (", mod$dv_units, ")") else "")
        else "Response"),
      shapes = day_lines,
      hovermode = "closest",
      showlegend = TRUE
    )
  }
  output$harmonic_fit_plot <- renderPlotly(
    harmonic_plot_finish(harmonic_fit_plot_build(), isTRUE(input$harmonic_show_original %||% TRUE),
                         pre_sample = harmonic_traj_from_origin()))
  
  # Polar plot for acrophase
  # ---------------------------------------------------------------------------
  # THE MIXED-EFFECTS CELL VECTORS, for the polar dial
  # ---------------------------------------------------------------------------
  # The dial drew group means of the PER-PARTICIPANT cosinor fits -- a two-stage
  # estimator -- while tab 6 reported the mixed-effects cell estimates for the
  # same groups, and nothing on screen said which was which. They are close on
  # balanced data with many participants (the two-stage group vector is the
  # amplitude of the MEAN (cos, sin) pair, which is what the mixed model also
  # estimates), close enough to agree to several figures and hide the fact that
  # they are different estimators. They are not close when a group is small,
  # unbalanced, or has participants with few observations -- exactly where it
  # matters -- because only the mixed model shrinks and weights them.
  #
  # Returns ok = FALSE WITH A REASON rather than silently falling back: the dial
  # says which estimator it drew.
  harmonic_polar_mixed <- function(h) {
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok))
      return(list(ok = FALSE, why = ff$message %||% "the mixed-effects model is unavailable"))
    if (h > (ff$spec$n_harmonics %||% 1L))
      return(list(ok = FALSE, why = sprintf("the model fits %d harmonic(s)",
                                            ff$spec$n_harmonics %||% 1L)))
    co <- dance_traj_cell_coefs(ff, h)
    if (!isTRUE(co$ok)) return(list(ok = FALSE, why = co$message))
    ap <- dance_traj_amp_phase_ci(co, method = "joint", n_draw = 6000)
    if (!isTRUE(ap$ok)) return(list(ok = FALSE, why = ap$message))
    list(ok = TRUE, table = ap$table, co = co, fit = ff)
  }

  output$harmonic_polar_plot <- renderPlotly({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    validate(need((mod$n_harmonics %||% 0L) >= 1L,
                  "This model has no rhythmic component (non-periodic trend only): there is no acrophase to plot."))
    params <- mod$individual_params
    
    # Get selected harmonic (default to 1)
    h <- if(!is.null(input$selected_harmonic_polar)) as.integer(input$selected_harmonic_polar) else 1
    h <- min(h, mod$n_harmonics)  # Safety check
    
    # Get amplitude and acrophase for selected harmonic
    amp_col <- paste0("amplitude_", h)
    acro_rad_col <- paste0("acrophase_rad_", h)
    
    # Convert to degrees for polar plot
    theta_deg <- phi_to_degrees(params[[acro_rad_col]])
    r <- params[[amp_col]]

    clock_o0 <- dance_clock_origin(mod)
    hov <- function(td) dance_polar_hover_clock(td, mod$period, h,
                                                clock_origin = clock_o0)
    HT <- paste0("amplitude %{r:.3f}<br>acrophase %{text}",
                 "<br><span style='font-size:10px'>%{theta:.1f}&deg; on the H",
                 h, " dial</span><extra>%{fullData.name}</extra>")

    want_mixed <- identical(mod$approach %||% "two_stage", "mixed")
    mx <- if (want_mixed) harmonic_polar_mixed(h) else list(ok = FALSE, why = NULL)
    use_mixed <- isTRUE(mx$ok)

    p <- plot_ly(type = 'scatterpolar', mode = 'markers')
    
    # a 95% joint region for one (cos, sin) pair, as a dotted ring
    ell_trace <- function(mx_, my_, V, nm, col) {
      V <- (V + t(V)) / 2
      ev <- eigen(V, symmetric = TRUE)
      if (any(!is.finite(ev$values)) || any(ev$values <= 0)) return(NULL)
      chi_sq <- stats::qchisq(0.95, df = 2)
      a <- sqrt(chi_sq * ev$values[1]); b <- sqrt(chi_sq * ev$values[2])
      ang <- atan2(ev$vectors[2, 1], ev$vectors[1, 1])
      tt <- seq(0, 2 * pi, length.out = 100)
      ex <- mx_ + a * cos(tt) * cos(ang) - b * sin(tt) * sin(ang)
      ey <- my_ + a * cos(tt) * sin(ang) + b * sin(tt) * cos(ang)
      th <- phi_to_degrees(atan2(ey, ex)); th[th < 0] <- th[th < 0] + 360
      list(r = sqrt(ex^2 + ey^2), theta = th, name = nm, col = col)
    }

    if (use_mixed) {
      # ======================================================================
      # MIXED-EFFECTS. The bold vectors are the model's cell estimates; the
      # cloud is each participant's SHRUNKEN rhythm (their cell's vector plus
      # their conditional modes); the dotted ring is the cell's 95% joint
      # region for its (cos, sin) pair -- Bingham's region, from the fixed-
      # effect covariance. Nothing on this dial comes from a per-participant fit.
      # ======================================================================
      cells <- mx$table$cell
      group_colors <- dance_group_colors(cells)
      pc <- dance_traj_participant_curves(mx$fit, h)
      for (g_name in cells) {
        col <- unname(group_colors[[g_name]])
        if (isTRUE(pc$ok)) {
          sub <- pc$table[pc$table$cell == g_name, , drop = FALSE]
          if (nrow(sub)) {
            td <- phi_to_degrees(sub$acrophase_rad)
            p <- p %>% add_trace(
              r = sub$amplitude, theta = td, type = 'scatterpolar', mode = 'markers',
              marker = list(size = 7, color = col, opacity = 0.55),
              # their own legend entry: the participants can be hidden and the
              # cell's vector kept (and the other way round)
              name = paste("Participants (shrunken):", g_name), legendgroup = paste0("pp_", g_name),
              text = hov(td), hovertemplate = HT)
          }
        }
        i_mx <- match(g_name, mx$table$cell)
        acro_deg <- phi_to_degrees(mx$table$acrophase_rad[i_mx])
        if (acro_deg < 0) acro_deg <- acro_deg + 360
        p <- p %>% add_trace(
          r = c(0, mx$table$amplitude[i_mx]), theta = c(0, acro_deg),
          type = 'scatterpolar', mode = 'lines+markers',
          line = list(color = col, width = 3),
          marker = list(size = 12, color = col, symbol = 'diamond'),
          name = paste("Cell:", g_name), legendgroup = g_name,
          text = c(hov(0), hov(acro_deg)), hovertemplate = HT)
        if (isTRUE(input$polar_show_ellipse) && !is.null(mx$co$joint)) {
          ic <- match(g_name, mx$co$cells)
          el <- if (!is.na(ic)) ell_trace(mx$co$a[ic], mx$co$b[ic], mx$co$joint[[ic]],
                                          paste("95% region:", g_name), col) else NULL
          if (!is.null(el))
            p <- p %>% add_trace(r = el$r, theta = el$theta, type = 'scatterpolar',
                                 mode = 'lines', line = list(color = col, width = 1.5, dash = 'dot'),
                                 name = el$name, legendgroup = g_name, showlegend = FALSE,
                                 hoverinfo = "skip")
        }
      }
    } else if(!is.null(mod$group_fits) && length(mod$group_fits) >= 1 &&
       !is.null(harmonic_group_var_eff()) && harmonic_group_var_eff() != "_none_") {

      group_var <- values$covariates[[harmonic_group_var_eff()]]
      group_colors <- dance_group_colors(names(mod$group_fits))

      groups <- names(mod$group_fits)
      for(g_idx in seq_along(groups)) {
        g_name <- groups[g_idx]
        g_mask <- !is.na(group_var[params$subject]) & group_var[params$subject] == g_name

        if(sum(g_mask) > 0) {
          p <- p %>% add_trace(
            r = r[g_mask], theta = theta_deg[g_mask],
            type = 'scatterpolar', mode = 'markers',
            marker = list(size = 8, color = unname(group_colors[[g_name]]), opacity = 0.7),
            name = paste("Group:", g_name),
            text = hov(theta_deg[g_mask]), hovertemplate = HT
          )
        }

        # Add group mean vector for selected harmonic, from whichever estimator
        # the reader asked for. Both use atan2(beta_sin, beta_cos) on a
        # zero-based model axis, so the angle means the same thing either way
        # and only the ESTIMATE changes -- no rotation, no reconversion.
        g_fit <- mod$group_fits[[g_name]]
        g_amp <- g_fit$mean_amplitudes[h]
        g_rad <- g_fit$mean_acrophases_rad[h]
        if (use_mixed) {
          i_mx <- match(g_name, mx$table$cell)
          if (!is.na(i_mx)) {
            g_amp <- mx$table$amplitude[i_mx]
            g_rad <- mx$table$acrophase_rad[i_mx]
          }
        }
        acro_deg <- phi_to_degrees(g_rad)
        if(acro_deg < 0) acro_deg <- acro_deg + 360

        p <- p %>% add_trace(
          r = c(0, g_amp),
          theta = c(0, acro_deg),
          type = 'scatterpolar', mode = 'lines+markers',
          line = list(color = unname(group_colors[[g_name]]), width = 3),
          marker = list(size = 12, color = unname(group_colors[[g_name]]), symbol = 'diamond'),
          name = paste(if (use_mixed) "Mixed:" else "Mean:", g_name),
          text = c(hov(0), hov(acro_deg)), hovertemplate = HT
        )
      }

      # Add population mean vector if requested (even when groups present)
      if(isTRUE(input$polar_show_mean) && !is.null(mod$pop_mean_fit)) {
        pop <- mod$pop_mean_fit
        acro_deg <- phi_to_degrees(pop$mean_acrophases_rad[h])
        if(acro_deg < 0) acro_deg <- acro_deg + 360

        p <- p %>% add_trace(
          r = c(0, pop$mean_amplitudes[h]),
          theta = c(0, acro_deg),
          mode = 'lines+markers',
          line = list(color = 'black', width = 4, dash = 'dash'),
          marker = list(size = 14, color = 'black', symbol = 'star'),
          name = "Overall Population Mean",
          text = c(hov(0), hov(acro_deg)), hovertemplate = HT
        )
      }

    } else {
      # No groups - show all points same color
      p <- p %>% add_trace(
        r = r, theta = theta_deg,
        marker = list(size = 8, color = DANCE_SERIES1, opacity = 0.7),
        name = "Individual",
        text = hov(theta_deg), hovertemplate = HT
      )

      # Add mean vector if requested
      if(isTRUE(input$polar_show_mean) && !is.null(mod$pop_mean_fit)) {
        pop <- mod$pop_mean_fit
        acro_deg <- phi_to_degrees(pop$mean_acrophases_rad[h])
        if(acro_deg < 0) acro_deg <- acro_deg + 360

        p <- p %>% add_trace(
          r = c(0, pop$mean_amplitudes[h]),
          theta = c(0, acro_deg),
          mode = 'lines+markers',
          line = list(color = DANCE_EMPHASIS, width = 3),
          marker = list(size = 12, color = DANCE_EMPHASIS, symbol = 'diamond'),
          name = "Population Mean",
          text = c(hov(0), hov(acro_deg)), hovertemplate = HT
        )
      }
    }

    # Add confidence ellipse if requested (for all data, regardless of groups).
    # Two-stage only: it is the sample ellipse of the per-participant points,
    # and under the mixed approach each cell already carries its own region.
    if(!use_mixed && isTRUE(input$polar_show_ellipse) && length(r) >= 3) {
      # Convert polar to Cartesian for ellipse calculation
      theta_rad <- theta_deg * pi / 180
      x <- r * cos(theta_rad)
      y <- r * sin(theta_rad)

      # Remove NAs
      valid <- !is.na(x) & !is.na(y)
      x <- x[valid]
      y <- y[valid]

      if(length(x) >= 3) {
        # Calculate 95% confidence ellipse
        mx <- mean(x)
        my <- mean(y)

        # Covariance matrix
        cov_mat <- cov(cbind(x, y))

        # Eigenvalues and eigenvectors
        eig <- eigen(cov_mat)

        # Chi-square value for 95% confidence (2 degrees of freedom)
        chi_sq <- qchisq(0.95, df = 2)

        # Ellipse parameters
        a <- sqrt(chi_sq * eig$values[1])  # Semi-major axis
        b <- sqrt(chi_sq * eig$values[2])  # Semi-minor axis
        angle <- atan2(eig$vectors[2, 1], eig$vectors[1, 1])  # Rotation angle

        # Generate ellipse points
        t <- seq(0, 2*pi, length.out = 100)
        ellipse_x <- mx + a * cos(t) * cos(angle) - b * sin(t) * sin(angle)
        ellipse_y <- my + a * cos(t) * sin(angle) + b * sin(t) * cos(angle)

        # Convert back to polar coordinates
        ellipse_r <- sqrt(ellipse_x^2 + ellipse_y^2)
        ellipse_theta_rad <- atan2(ellipse_y, ellipse_x)
        ellipse_theta_deg <- phi_to_degrees(ellipse_theta_rad)
        ellipse_theta_deg[ellipse_theta_deg < 0] <- ellipse_theta_deg[ellipse_theta_deg < 0] + 360

        # Add ellipse as a trace
        p <- p %>% add_trace(
          r = ellipse_r,
          theta = ellipse_theta_deg,
          type = 'scatterpolar',
          mode = 'lines',
          line = list(color = dance_group_rgba(DANCE_NEUTRAL, 0.75), width = 2, dash = 'dot'),
          name = "95% Confidence Ellipse",
          showlegend = TRUE
        )
      }
    }
    
    # Adjust angular axis based on harmonic
    # For H2 (12h period), show 12 hours; for H3, show 8 hours, etc.
    # AUDIT: the angular positions are MODEL phase, and the point cloud, the
    # group vectors and the ellipse all share that frame -- so the geometry is
    # right and nothing here is moved. Only the axis LABELS were wrong: they
    # read elapsed hours as if they were clock times. Relabelled through the
    # same origin the rest of the app uses.
    #
    # A dial for harmonic h spans period/h, so every angle on it corresponds to
    # h different clock times. The labels show the first and the subtitle says
    # how often it recurs, rather than silently picking one.
    clock_o <- dance_clock_origin(mod)
    effective_period <- mod$period / h
    n_ticks <- min(12, effective_period)
    tick_step <- effective_period / n_ticks
    tick_vals <- seq(0, 360 - 360/n_ticks, by = 360/n_ticks)
    tick_elapsed <- seq(0, effective_period - tick_step, by = tick_step)
    tick_labels <- vapply(tick_elapsed, function(e)
      dance_clock_label((e + clock_o) %% mod$period, mod$period, show_day = FALSE),
      character(1))

    # The title sat on top of the dial: a polar trace fills its plotting area
    # edge to edge, so a centred title with no reserved space lands on the 11-13
    # o'clock labels. The subtitle is moved out to a paper-anchored annotation
    # under the title and the polar domain is pulled down to leave room, rather
    # than shrinking the font until it stops colliding.
    #
    # AUDIT (second pass): three things were still stacked at 12 o'clock. The
    # radial axis was pinned at angle = 90 -- the top of the dial, once
    # rotation = 90 and a clockwise direction are applied -- so its "Amplitude"
    # title and its tick labels were drawn straight through the topmost angular
    # label and up into the subtitle. The 12 angular ticks sit at 30 deg steps,
    # so the radial axis moves to 45 deg: exactly midway between two of them,
    # where nothing else is ever drawn. The legend was on plotly's default right
    # edge, where a long group name eats into the dial; it goes underneath, as
    # on the density tab, and the bottom margin makes room for it instead of the
    # dial giving up width. uirevision keeps the reader's zoom and legend state
    # across a re-render, as on the density tab.
    polar_sub <- if(h > 1)
        sprintf("clock times; each angle recurs every %s h", fmt1(effective_period))
      else if(clock_o != 0)
        sprintf("clock times; the model origin is %s",
                dance_clock_label(clock_o, mod$period, show_day = FALSE))
      else "clock times"
    # WHICH ESTIMATOR DREW THE BOLD VECTORS. Not a footnote: the point cloud and
    # the group vectors come from different places, and a dial that does not say
    # so is how a figure quietly disagrees with the table beside it.
    polar_sub <- paste0(polar_sub, " &middot; group vectors: ",
      if (use_mixed) "mixed-effects model"
      else if (want_mixed && !is.null(mx$why))
        sprintf("two-stage (mixed-effects unavailable -- %s)", mx$why)
      else "two-stage, mean of participant fits")

    p %>% layout(
      uirevision = "fck-acrophase-polar",
      # The subtitle is a second line of the TITLE, not a free-floating
      # annotation. As an annotation at a paper y it had no idea where the dial
      # ended, and the topmost angular label -- which plotly draws OUTSIDE the
      # polar domain -- was written straight through it. As part of the title
      # plotly stacks and reserves both lines itself.
      title = list(
        text = sprintf("Acrophase polar plot - H%d (effective period %s h)<br><sub>%s</sub>",
                       h, fmt1(effective_period), polar_sub),
        x = 0.5, xanchor = "center", y = 0.97, yanchor = "top",
        font = list(size = 15)),
      polar = list(
        # Top edge clears the two title lines AND the angular labels drawn
        # outside the dial; bottom edge clears the legend under it.
        domain = list(y = c(0.10, 0.83)),
        radialaxis = list(title = list(text = "Amplitude", font = list(size = 11)),
                          tickangle = 0, angle = 45, tickfont = list(size = 10)),
        angularaxis = list(
          direction = "clockwise",
          rotation = 90,
          tickmode = "array",
          tickvals = tick_vals,
          ticktext = tick_labels
        )
      ),
      legend = list(orientation = "h", x = 0.5, xanchor = "center",
                    y = -0.02, yanchor = "top", font = list(size = 11),
                    uirevision = "fck-acrophase-polar-legend"),
      margin = list(t = 88, b = 78),
      showlegend = TRUE
    )
  })
  
  
  
  
  
  # Individual results table
  # The mixed model's per-participant rows, shaped like the two-stage table so
  # the two approaches read alike: one row per curve, the cell it belongs to,
  # level and trend, and each harmonic's amplitude and clock acrophase. A column
  # with no random effect in the fitted structure is the CELL value for every
  # participant and its header says so.
  harmonic_mixed_participant_display <- function() {
    ff <- harmonic_traj(); if (!isTRUE(ff$ok)) return(NULL)
    pt <- dance_traj_participant_table(ff); if (!isTRUE(pt$ok)) return(NULL)
    tb <- pt$table; sp <- ff$spec
    disp <- data.frame(Subject = tb$subject, stringsAsFactors = FALSE)
    if (any(tb$curve != tb$subject)) disp$Curve <- tb$curve
    disp$Cell <- tb$cell
    tag <- function(nm, ok) if (isTRUE(ok)) nm else paste0(nm, " (cell)")
    disp[[tag("Intercept", pt$varies[["intercept"]])]] <- round(tb$intercept, 3)
    if (!identical(sp$trend %||% "none", "none")) {
      tr_var <- any(unlist(pt$varies[sp$trend_terms]))
      disp[[tag("Midline level (time-averaged)", isTRUE(pt$varies[["intercept"]]) || tr_var)]] <- round(tb$mesor, 3)
      disp[[tag("Change", tr_var)]] <- round(tb$change, 3)
    }
    # the trend's own coefficient under a readable name: the basis column
    # names (trend_lin / trend_log / trend_sat) say nothing about units
    tr_name <- c(trend_lin = "Slope_per_h", trend_log = "LogTrend_beta", trend_sat = "Rise_A")
    for (tm in sp$trend_terms)
      disp[[tag(if (tm %in% names(tr_name)) tr_name[[tm]] else tm, pt$varies[[tm]])]] <-
        round(tb[[tm]], 4)
    for (h in seq_len(sp$n_harmonics)) {
      ok_h <- pt$varies[[paste0("H", h)]]
      disp[[tag(paste0("Amp_H", h), ok_h)]] <- round(tb[[paste0("amplitude_", h)]], 3)
      disp[[tag(paste0("Acro_H", h, "_clock"), ok_h)]] <- dance_clock_label(
        dance_acrophase_clock(hours = tb[[paste0("acrophase_time_", h)]],
                              period = sp$period, harmonic = h,
                              clock_origin = ff$clock_origin %||% 0)$hours,
        sp$period, show_day = FALSE)
    }
    list(display = disp, raw = tb, note = pt$note, re_label = pt$re_label)
  }

  # THE EQUATION OF EACH COLUMN of the individual table, in the table's order
  output$harmonic_individual_eq <- renderUI({
    mod <- values$harmonic_model
    if (is.null(mod)) return(NULL)
    K <- as.integer(mod$n_harmonics %||% 0L); tr <- mod$trend_type %||% "none"
    ks <- c(c("Intercept" = "intercept"),
            if (tr != "none") c("Midline level (time-averaged)" = "mesor", "Change" = "change"),
            switch(tr, linear = c("Trend (linear)" = "trend_linear"), log = c("Trend (log)" = "trend_log"),
                   exp_sat = c("A" = "A_sat", "\u03c4" = "tau", "A/\u03c4" = "init_slope"), NULL),
            unlist(lapply(seq_len(K), function(h) stats::setNames(c(sprintf("amplitude%d", h), sprintf("phase%d", h)),
                                                                 c(sprintf("Amp H%d", h), sprintf("Acro H%d", h))))),
            if (!harmonic_is_mixed()) c("R\u00b2" = "r_squared", "% variance" = "pct_rhythm", "p (no rhythm)" = "zero_amp"))
    tags$div(style = "margin:4px 0 8px 0;color:#555", "Equations:",
             lapply(seq_along(ks), function(i) tags$span(style = "margin-right:10px", dance_eq_link(ks[[i]], names(ks)[i]))),
             if (harmonic_is_mixed()) tags$span(style = "color:#777;font-size:12px",
               " (participant values are the model's shrunken predictions: the cell's fixed effects plus the participant's random deviation)"))
  })

  output$harmonic_individual_table <- DT::renderDataTable({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    if (harmonic_is_mixed()) {
      md <- harmonic_mixed_participant_display(); req(!is.null(md))
      return(DT::datatable(
        md$display, rownames = FALSE,
        caption = tags$caption(style = "caption-side:top;text-align:left;font-size:12px;color:#555",
          sprintf("Each participant's values, as the mixed model estimates them (random effects: %s)",
                  md$re_label %||% ""),
          dance_help(md$note, title = "Each participant's values in the mixed model")),
        options = list(pageLength = 15, scrollX = TRUE)))
    }
    params <- mod$individual_params
    
    # Create a cleaner display table
    display_df <- data.frame(
      Subject = params$subject,
      Intercept = round(params$mesor, 3),
      # AUDIT: which bounds this fit sits on, so the CSV carries the same
      # caveat the report shows rather than losing it on export.
      bounds_hit = vapply(params$subject, function(sid) {
        f <- mod$individual_fits[[sid]]
        if (is.null(f) || is.null(f$bounds_hit) || !length(f$bounds_hit)) ""
        else paste(f$bounds_hit, collapse = "; ")
      }, character(1)),
      # P19.19: the amplitude minimum is reported, not imposed. It was stored
      # on each fit (amplitude_below_min) and shown nowhere.
      amplitude_below_min = vapply(params$subject, function(sid) {
        f <- mod$individual_fits[[sid]]
        b <- if (is.null(f)) integer(0) else f$amplitude_below_min
        if (!length(b)) "" else paste0("H", b, collapse = ", ")
      }, character(1)),
      n_bounds_hit = vapply(params$subject, function(sid) {
        f <- mod$individual_fits[[sid]]
        if (is.null(f) || is.null(f$bounds_hit)) 0L else length(f$bounds_hit)
      }, integer(1)),
      R_squared = round(params$r_squared, 3),
      Pct_Rhythm = round(params$percent_rhythm, 1),
      p_value = format(params$p_value, digits = 3, scientific = TRUE)
    )
    
    # the midline summaries, then the trend's own parameters
    if (!identical(mod$trend_type %||% "none", "none")) {
      if ("mesor_adj" %in% names(params)) display_df$`Midline level (time-averaged)` <- round(params$mesor_adj, 3)
      display_df$Change <- round(params$trend_change %||% dance_ts_trend_change(mod, params), 3)
    }
    if(mod$trend_type == "linear" && "trend_linear" %in% names(params)) {
      display_df$Trend_Linear <- round(params$trend_linear, 4)
    } else if(mod$trend_type == "log" && "trend_log" %in% names(params)) {
      display_df$Trend_Log <- round(params$trend_log, 4)
    } else if(mod$trend_type == "exp_sat") {
      if("A_sat" %in% names(params)) {
        display_df$A_sat <- round(params$A_sat, 3)
      }
      if("tau" %in% names(params)) {
        display_df$Tau_hrs <- round(params$tau, 2)
      }
      if (all(c("A_sat", "tau") %in% names(params)))
        display_df$Init_slope_A_per_tau <- round(params$init_slope %||% (params$A_sat / params$tau), 3)
    }
    
    # Add columns for each harmonic
    for(h in seq_len(mod$n_harmonics)) {
      display_df[[paste0("Amp_H", h)]] <- round(params[[paste0("amplitude_", h)]], 3)
      display_df[[paste0("Acro_H", h, "_hrs")]] <- round(params[[paste0("acrophase_time_", h)]], 2)
    }
    
    # Add group if available
    if(!is.null(harmonic_group_var_eff()) && harmonic_group_var_eff() != "_none_") {
      group_var <- values$covariates[[harmonic_group_var_eff()]]
      display_df$Group <- group_var[params$subject]
      # Move Group to second column
      display_df <- display_df[, c("Subject", "Group", setdiff(names(display_df), c("Subject", "Group")))]
    }
    
    DT::datatable(display_df, 
                  options = list(pageLength = 15, scrollX = TRUE),
                  rownames = FALSE) %>%
      DT::formatStyle('R_squared', 
                      backgroundColor = DT::styleInterval(c(0.5, 0.8), c('#ffcccc', '#ffffcc', '#ccffcc')))
  })
  
  # Export individual parameters
  output$export_harmonic_individual <- downloadHandler(
    filename = function() paste0("harmonic_individual_params_", Sys.Date(), ".csv"),
    content = function(file) {
      req(values$harmonic_model)
      mod <- values$harmonic_model
      if (harmonic_is_mixed()) {
        md <- harmonic_mixed_participant_display(); req(!is.null(md))
        out <- md$raw
        out$estimator <- "mixed-effects conditional modes (shrunken)"
        write.csv(dance_public_frame(out), file, row.names = FALSE)
        return(invisible(NULL))
      }
      params <- mod$individual_params
      
      # Add group variable if available
      if(!is.null(harmonic_group_var_eff()) && harmonic_group_var_eff() != "_none_") {
        group_var <- values$covariates[[harmonic_group_var_eff()]]
        params$group <- group_var[params$subject]
      }
      
      write.csv(dance_public_frame(params), file, row.names = FALSE)
    }
  )
  
  # Residual plot
  # The residuals of whichever model was fitted: the one mixed model's, or the
  # pooled per-participant ones. The two are not comparable -- a mixed-model
  # residual is measured from a participant's OWN conditional curve, so it is
  # smaller than a two-stage residual by construction -- and the panel names
  # which it is showing.
  harmonic_residuals <- function() {
    mod <- values$harmonic_model
    if (harmonic_is_mixed()) {
      ff <- harmonic_traj(); if (!isTRUE(ff$ok)) return(NULL)
      # fitted values on the data's scale; with AR(1) residuals the residuals
      # shown are the NORMALIZED ones, which should look independent
      rs <- dance_traj_residuals(ff)
      return(list(fitted = rs$fitted, resid = rs$normalized,
                  source = if (rs$car1)
                    "the mixed-effects model with AR(1) residuals (normalized residuals)"
                  else "the mixed-effects model (conditional residuals)"))
    }
    all_fitted <- c(); all_resid <- c()
    for(fit_i in mod$individual_fits) {
      if(!is.null(fit_i) && fit_i$success) {
        all_fitted <- c(all_fitted, fit_i$fitted)
        all_resid <- c(all_resid, fit_i$residuals)
      }
    }
    list(fitted = all_fitted, resid = all_resid,
         source = "the per-participant fits, pooled")
  }

  output$harmonic_residual_plot <- renderPlotly({
    req(values$harmonic_model)
    rs <- harmonic_residuals(); req(!is.null(rs))
    all_fitted <- rs$fitted; all_resid <- rs$resid
    
    plot_ly(x = all_fitted, y = all_resid, type = 'scatter', mode = 'markers',
            marker = list(color = DANCE_SERIES1, opacity = 0.5, size = 4)) %>%
      add_segments(x = min(all_fitted), xend = max(all_fitted), y = 0, yend = 0,
                   line = list(color = DANCE_NEUTRAL, dash = 'dash')) %>%
      layout(title = "Residuals vs Fitted",
             xaxis = list(title = "Fitted Values"),
             yaxis = list(title = "Residuals"))
  })
  
  # QQ plot
  output$harmonic_qq_plot <- renderPlotly({
    req(values$harmonic_model)
    rs <- harmonic_residuals(); req(!is.null(rs))
    all_resid <- rs$resid
    
    qq <- qqnorm(all_resid, plot.it = FALSE)
    
    plot_ly(x = qq$x, y = qq$y, type = 'scatter', mode = 'markers',
            marker = list(color = DANCE_SERIES1, size = 4)) %>%
      add_lines(x = range(qq$x), y = range(qq$x) * sd(all_resid) + mean(all_resid),
                line = list(color = DANCE_NEUTRAL, dash = 'dash'), name = "Reference") %>%
      layout(title = "Q-Q Plot of Residuals",
             xaxis = list(title = "Theoretical Quantiles"),
             yaxis = list(title = "Sample Quantiles"))
  })
  
  # Goodness of fit statistics
  output$harmonic_gof_stats <- renderPrint({
    req(values$harmonic_model)
    mod <- values$harmonic_model
    rs <- harmonic_residuals(); req(!is.null(rs))
    all_resid <- rs$resid

    cat("=== Residual Diagnostics ===\n")
    cat("Residuals from ", rs$source, ".\n\n", sep = "")
    if (harmonic_is_mixed()) {
      ff <- harmonic_traj()
      m <- ff$model
      cat(sprintf("Observations: %d   participants: %d   curves: %d\n",
                  length(all_resid), ff$spec$n_participants, ff$spec$n_curves))
      cat(sprintf("Random structure: %s (rung %d of %d)\n", ff$re_label, ff$re_rung, ff$n_rungs))
      cat(sprintf("Convergence: %s; singular: %s; fixed-effect rank: %s\n",
                  if (isTRUE(ff$converged)) "converged" else "DID NOT CONVERGE",
                  if (isTRUE(ff$singular)) "yes (boundary, kept)" else "no",
                  if (isTRUE(ff$rank_deficient)) "DEFICIENT" else "full"))
      cat(sprintf("Residual SD (sigma): %.4f\n", stats::sigma(m)))
      cat(paste(strwrap(dance_traj_residual_statement(ff), 90), collapse = "\n"), "\n", sep = "")
      r2 <- dance_traj_r2(ff)
      if (!is.null(r2))
        cat(sprintf("R-squared: marginal %.3f (fixed effects), conditional %.3f (fixed + random)\n  [%s]\n",
                    r2$marginal, r2$conditional, r2$method))
      ll <- tryCatch(stats::logLik(m), error = function(e) NULL)
      if (!is.null(ll))
        cat(sprintf("logLik %.2f (%s, df = %d)   AIC %.2f   BIC %.2f\n",
                    as.numeric(ll), if (isTRUE(ff$REML)) "REML" else "ML", attr(ll, "df"),
                    stats::AIC(m), stats::BIC(m)))
      cat("\n")
    }
    cat(sprintf("Total residuals: %d\n", length(all_resid)))
    cat(sprintf("Mean residual: %.4f\n", mean(all_resid)))
    cat(sprintf("SD of residuals: %.4f\n", sd(all_resid)))
    cat(sprintf("Skewness: %.3f\n", mean((all_resid - mean(all_resid))^3) / sd(all_resid)^3))
    cat(sprintf("Kurtosis: %.3f\n", mean((all_resid - mean(all_resid))^4) / sd(all_resid)^4 - 3))
    
    # Shapiro-Wilk test (on sample if too many observations)
    if(length(all_resid) > 5000) {
      samp_resid <- sample(all_resid, 5000)
    } else {
      samp_resid <- all_resid
    }
    sw <- shapiro.test(samp_resid)
    cat(sprintf("\nShapiro-Wilk test: W = %.4f, p = %.4f\n", sw$statistic, sw$p.value))
    if(sw$p.value < 0.05) {
      cat("  (Significant departure from normality)\n")
    } else {
      cat("  (No significant departure from normality)\n")
    }
  })
  
  # Group comparison plot

  # ==========================================================================
  # TAB 6: THE MIXED-EFFECTS TRAJECTORY COMPARISON (P21 phase 4)
  # ==========================================================================
  # ONE fit, in one reactive, feeding every panel below it. That is the point of
  # the redesign: the omnibus, the component table, the curves, the difference
  # curve and the pairwise contrasts are all views of the SAME fitted model, so
  # they cannot disagree with each other the way separate procedures can.
  #
  # It is an eventReactive on the Run button, not a plain reactive: refitting a
  # mixed model on every keystroke in the design panel would be unusable.
  # IT DEPENDS ON THE FITTED MODEL, NOT ON THE BUTTON.
  # ------------------------------------------------------------------------
  # The first version keyed off input$run_harmonic and rebuilt the model frame
  # from scratch -- including the time vector, which it read from a
  # `values$time_points` that DOES NOT EXIST anywhere in this app. It was a name
  # I invented, so it was always NULL, and the fallback quietly used COLUMN
  # INDICES as the time variable. Every acrophase, amplitude and contrast in tab
  # 6 was then computed against 1..ncol(Y) while the period said 24, which is
  # not a display problem: it is a different analysis, and it looked plausible
  # because a 24 h period over a 16-point index range just draws a monotone arc.
  #
  # Keying off values$harmonic_model instead makes the module have ONE model.
  # The time vector, period, harmonic count, trend and clock origin all come
  # from the object the rest of the app already built and reports, so tab 6
  # cannot describe a different fit from tab 1.
  # THE FITTER, as a function: called once from the Run button under the
  # mixed-effects approach and stored on the model object. A design with no
  # factor is allowed -- one trajectory for the whole sample is a legitimate
  # mixed model; only the comparison panels need two cells.
  fit_harmonic_traj <- function(mod) {
    if (is.null(mod)) return(list(ok = FALSE, message = "Press Run Harmonic Regression first."))
    dt <- harmonic_design_terms()
    chosen <- c(dt$between, dt$within)
    # the data on the run's scale (log when chosen), as the run stored them
    Y <- mod$Y %||% values$data
    if (is.null(Y)) return(list(ok = FALSE, message = "No data."))
    # the model-elapsed axis the fit was built on, and the offset back to clock
    tv <- mod$time_vec
    if (is.null(tv) || length(tv) != ncol(Y))
      return(list(ok = FALSE, message = sprintf(
        "The model's time vector has %s values for %d columns -- re-run the fit.",
        if (is.null(tv)) "no" else length(tv), ncol(Y))))
    subj <- values$subject_ids %||% rownames(Y) %||% as.character(seq_len(nrow(Y)))

    fl <- list()
    for (f in chosen) {
      v <- values$covariates[[f]]
      if (is.null(v) || length(v) != nrow(Y))
        return(list(ok = FALSE, message = sprintf(
          "'%s' has %s values for %d curves -- it cannot be used as a design factor.",
          f, if (is.null(v)) "no" else length(v), nrow(Y))))
      fl[[f]] <- v
    }
    # The roles the USER chose are passed as an override, so a deliberate choice
    # wins over the data-derived guess -- and dance_traj_classify records it as
    # an override rather than pretending the data said it.
    roles <- c(stats::setNames(rep("between", length(dt$between)), dt$between),
               stats::setNames(rep("within",  length(dt$within)),  dt$within))

    d <- try(dance_traj_long(Y, tv, subj, fl), silent = TRUE)
    if (inherits(d, "try-error"))
      return(list(ok = FALSE, message = paste("Could not build the model frame:",
                                              conditionMessage(attr(d, "condition")))))
    trend <- mod$trend_type %||% "none"
    # the settings this run was started with (Model Specification)
    ti <- mod$tau_spec %||% harmonic_tau_inputs()
    # THE FIT ITSELF is dance_traj_run() (server/08e), the function the exported
    # script calls too: tau held, or profiled within the range (a flat profile
    # holds the held value), and on request A and tau per cell. t = 0 is the
    # time origin (the first time point of the recording unless an earlier
    # origin was set) -- the origin of the model axis, the same instant the
    # two-stage fits and the clock conversion use, even when nobody was
    # observed at it.
    ff <- withProgress(message = "Fitting the mixed-effects cosinor...", value = 0,
      dance_traj_run(d, period = mod$period %||% 24, n_harmonics = mod$n_harmonics %||% 1,
                     trend = trend, roles = roles, t0 = 0,
                     tau_mode = if (identical(ti$mode, "estimate")) "estimate" else "fixed",
                     tau_value = ti$value %||% NA_real_, tau_lo = ti$lo %||% NA_real_,
                     tau_hi = ti$hi %||% NA_real_, sat_cells = isTRUE(ti$sat_cells),
                     hierarchical_tau = isTRUE(ti$sat_cells) && isTRUE(ti$hierarchical_tau),
                     residuals = mod$resid_model %||% "independent",
                     progress = function(msg, value) setProgress(value, detail = msg)))
    if (!isTRUE(ff$ok)) return(list(ok = FALSE, message = ff$message))
    # the offset that turns this model's elapsed axis back into clock time,
    # carried on the fit so every panel converts the same way
    ff$clock_origin <- dance_clock_origin(mod)
    ff$origin_lead <- as.numeric(mod$origin_lead %||% 0)
    ff$dv_units <- mod$dv_units
    # the frame and roles, so the model comparison refits exactly these data
    ff$long_frame <- d; ff$roles <- roles
    # what the long frame was built from, so the exported script rebuilds the
    # same frame from the fit rather than from whatever the inputs say later
    ff$design_input <- list(subject = subj, factors = fl, roles = roles)
    ff
  }

  # THE TAU SETTINGS, read in one place. Mixed: hold one value, or estimate one
  # tau for all cells inside a range (plus, on request, a tau per cell inside the
  # same range). Two-stage: estimate each participant's tau inside the range, or
  # hold one value for every participant.
  harmonic_tau_inputs <- function() {
    mixed <- identical(input$harmonic_approach %||% "mixed", "mixed")
    mode <- if (mixed) (input$harmonic_traj_tau_mode %||% "fixed")
            else (input$harmonic_ts_tau_mode %||% "estimate")
    if (identical(mode, "profile")) mode <- "estimate"
    num <- function(x) suppressWarnings(as.numeric(if (is.null(x)) NA else x))[1]
    value <- num(input$harmonic_traj_tau)
    lo <- num(input$harmonic_tau_lo); hi <- num(input$harmonic_tau_hi)
    value_ok <- is.finite(value) && value > 0
    range_ok <- is.finite(lo) && is.finite(hi) && lo > 0 && hi > lo
    list(mode = mode, value = value, lo = lo, hi = hi,
         value_ok = value_ok, range_ok = range_ok,
         # mixed, estimated: the value is what a FLAT profile holds tau at, so it
         # must lie inside the range like any other value tau can take
         fallback_ok = value_ok && range_ok && value >= lo && value <= hi,
         sat_cells = mixed && isTRUE(input$harmonic_traj_sat_cells),
         hierarchical_tau = mixed && isTRUE(input$harmonic_traj_sat_cells) &&
           isTRUE(input$harmonic_traj_sat_hier))
  }

  # What is wrong with the tau setting, said as it is typed rather than at Run.
  # Silent when the setting is usable or tau is not in the model.
  harmonic_tau_problem <- function(ti, mixed) {
    est <- identical(ti$mode, "estimate")
    if ((est || isTRUE(ti$sat_cells)) && !isTRUE(ti$range_ok))
      return(sprintf(paste("The range is not usable (from %s to %s h): both ends must be",
                           "positive and the first below the second."),
                     format(ti$lo), format(ti$hi)))
    if (!est && !isTRUE(ti$value_ok))
      return("Set the value tau is held at: a positive number of hours.")
    if (mixed && est && !isTRUE(ti$fallback_ok))
      return(sprintf(paste("The held value (%s h) lies outside the range (%s to %s h). A flat",
                           "profile would hold tau there, so set it inside the range."),
                     format(ti$value), format(ti$lo), format(ti$hi)))
    NULL
  }
  output$harmonic_tau_check <- renderUI({
    if (!identical(harmonic_eff_trend(), "exp_sat")) return(NULL)
    msg <- harmonic_tau_problem(harmonic_tau_inputs(),
                                identical(input$harmonic_approach %||% "mixed", "mixed"))
    if (is.null(msg)) return(NULL)
    div(style = "color:#b00; font-size:0.9em; margin:-4px 0 8px 0;",
        icon("exclamation-triangle"), " ", msg, " Run will refuse this setting.")
  })

  # Where the trajectory model's tau came from, in one sentence: held at a value,
  # estimated by profile likelihood (with its interval), or held because the
  # profile was flat. Said wherever tau is reported, so no reader has to guess.
  harmonic_tau_statement <- function(ff) {
    sp <- ff$spec
    if (!identical(sp$trend, "exp_sat")) return("")
    pr <- ff$tau_profile
    f3 <- function(x) format(signif(x, 3))
    # grid points left out of the profile because their fit did not converge
    nf <- as.integer(pr$n_grid_failed %||% 0L)
    failed <- if (nf > 0L) sprintf(" %d of the %d grid points did not converge and are not in the profile.",
                                   nf, length(pr$grid %||% integer(0))) else ""
    switch(ff$tau_mode %||% "fixed",
      profile = {
        lo <- if (isTRUE(pr$ci_open[["lower"]])) paste("below", f3(pr$ci[1])) else f3(pr$ci[1])
        hi <- if (isTRUE(pr$ci_open[["upper"]])) paste("above", f3(pr$ci[2])) else f3(pr$ci[2])
        rg <- ff$tau_range %||% range(pr$grid %||% pr$profile$tau)
        paste0(sprintf(paste("The trajectory model's \u03c4 was estimated for all cells by profile",
                      "likelihood within %s to %s h: %s h (95%% profile interval %s to %s h)%s.",
                      "Its tests are conditional on that value."),
                f3(rg[1]), f3(rg[2]), f3(sp$tau), lo, hi,
                if (isTRUE(pr$at_edge)) paste(
                  "; it sits at the END of the search range, so it is a bound, not an",
                  "estimate -- widen the range, or hold \u03c4 at a value") else ""), failed,
               if (!is.null(ff$residual_ar) && !identical(ff$residual_ar$method, "REML"))
                 paste(" \u03c4 and the residual autocorrelation were estimated together, by",
                       "maximum likelihood; this profile is computed at the autocorrelation's",
                       "estimate.") else "")
      },
      fixed_after_flat = paste0(sprintf(paste(
        "\u03c4 is not identified by these data: the profile likelihood varies by only %.2f",
        "over the search grid (less than the 1.92 a 95%% interval needs), so the trajectory",
        "model holds \u03c4 at the held value set under Model Specification, %s h, instead of",
        "quoting an arbitrary point of a flat profile."), pr$logLik_range %||% NA_real_, f3(sp$tau)),
        failed),
      sprintf("The trajectory model holds \u03c4 at %s h, set under Model Specification.", f3(sp$tau)))
  }

  # What every mixed-effects panel reads. Under the two-stage approach there is
  # no trajectory model and the panels say so; nothing here fits anything.
  harmonic_traj <- reactive({
    mod <- values$harmonic_model
    if (is.null(mod)) return(list(ok = FALSE, message = "Press Run Harmonic Regression first."))
    if (!identical(mod$approach %||% "two_stage", "mixed"))
      return(list(ok = FALSE, message = paste(
        "The two-stage approach was run. The mixed-effects trajectory model is",
        "not fitted under it -- choose 'Mixed-effects cosinor' under Approach",
        "and run again.")))
    mod$traj %||% list(ok = FALSE, message = "The mixed-effects model was not fitted.")
  })

  # TRUE when the fitted model is the mixed-effects one
  harmonic_is_mixed <- reactive({
    identical(values$harmonic_model$approach %||% "two_stage", "mixed")
  })

  # ==========================================================================
  # TAB 6 UNDER THE TWO-STAGE APPROACH
  # ==========================================================================
  # The same panels, the same questions, answered from the per-participant
  # estimates: MANOVA on the coefficient vectors for "do they differ at all",
  # ANOVA / Bingham / Watson-Williams for the components, Welch and
  # Watson-Williams pairwise. Every renderer below starts by asking which
  # approach was run and hands off to these when it was two-stage, so the tab
  # never mixes estimators.
  harmonic_ts <- reactive({
    mod <- values$harmonic_model
    if (is.null(mod) || harmonic_is_mixed()) return(NULL)
    gv <- harmonic_group_var_eff()
    gvals <- if (!is.null(gv) && !identical(gv, "_none_")) values$covariates[[gv]] else NULL
    df <- dance_ts_frame(mod, gvals)
    if (is.null(df)) return(list(ok = FALSE, message = "No converged per-participant fits to compare."))
    dt <- harmonic_design_terms()
    list(ok = TRUE, mod = mod, df = df, gv = gv, gvals = gvals,
         groups = levels(df$group), n_groups = nlevels(df$group),
         design = dt$design, pairing_ignored = !identical(dt$design %||% "between", "between"))
  })

  ts_stat_td <- function(r) {
    if (!isTRUE(r$ok)) return(tags$td(style = "padding:3px 12px 3px 0;color:#8a5a12;font-size:12px", r$message))
    tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
            sprintf("F(%g, %.1f) = %.2f", r$df1, r$df2, r$F))
  }

  ts_header <- function() {
    ts <- harmonic_ts(); if (is.null(ts)) return(NULL)
    if (!isTRUE(ts$ok)) return(div(class = "alert alert-warning", ts$message))
    mod <- ts$mod; fa <- mod$fit_audit
    div(style = "background:#f7f7f7;border:1px solid #e3e3e3;border-radius:3px;padding:8px 10px;margin-bottom:10px",
        tags$div(style = "font-family:monospace;font-size:11px;color:#555",
                 sprintf("two-stage: y_i(t) = %s, one fit per curve", dance_model_label(mod$trend_type %||% "none", mod$n_harmonics %||% 1L))),
        tags$div(style = "font-size:12px;color:#555;margin-top:4px",
                 sprintf("%d curve(s) compared (%s converged of %s attempted), %s.",
                         nrow(ts$df), fmtn(fa$n_converged %||% nrow(ts$df), 0),
                         fmtn(fa$n_attempted %||% nrow(mod$individual_params), 0),
                         if (ts$n_groups >= 2) sprintf("%d groups by %s", ts$n_groups, ts$gv)
                         else "no grouping factor -- nothing to compare")),
        tags$div(style = "font-size:11px;color:#8a5a12;margin-top:6px",
                 paste("Each participant's cosinor is fitted independently and the POINT",
                       "ESTIMATES are compared; every estimate is treated as exact, so a",
                       "participant whose rhythm is poorly determined counts as much as one",
                       "whose rhythm is precise.",
                       if (isTRUE(ts$pairing_ignored))
                         "This design has a within-participant factor: two-stage cannot respect the pairing, and a participant's curves enter as if independent. Use the mixed-effects approach for that design."
                       else "")))
  }

  ts_primary <- function() {
    ts <- harmonic_ts(); if (is.null(ts)) return(NULL)
    if (!isTRUE(ts$ok) || ts$n_groups < 2)
      return(dance_status("Select a design factor with two or more levels to compare groups."))
    r <- dance_ts_manova(ts$df, dance_ts_coef_cols(ts$mod))
    tagList(tags$table(style = "margin:4px 0 6px 0", tags$tbody(tags$tr(
      tags$td(style = "padding:4px 12px 4px 0;font-weight:600", ts$gv),
      ts_stat_td(r),
      if (isTRUE(r$ok)) tags$td(style = "padding:4px 0;font-family:monospace",
                                sprintf("p %s", dance_fmt_p(r$p)))))),
      dance_help(
               if (isTRUE(r$ok)) sprintf(paste("%s on the %d per-participant coefficients (constant, trend, and",
                                              "each harmonic's cosine and sine); Wilks' lambda = %.3f. The",
                                              "two-stage analogue of the full-trajectory test."),
                                        r$method, r$n_par, r$wilks)
               else "The joint test could not be run."))
  }

  ts_components <- function() {
    ts <- harmonic_ts(); if (is.null(ts)) return(NULL)
    if (!isTRUE(ts$ok) || ts$n_groups < 2) return(NULL)
    mod <- ts$mod; period <- mod$period %||% 24
    comps <- dance_ts_components(ts$df, mod)
    rows <- lapply(comps, function(r) tags$tr(
      tags$td(style = "padding:3px 12px 3px 0", r$label),
      tags$td(style = "padding:3px 12px 3px 0;color:#777;font-size:11px", r$method %||% ""),
      ts_stat_td(r),
      tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
              if (isTRUE(r$ok)) dance_fmt_p(r$p) else ""),
      tags$td(style = "padding:3px 0;font-size:11px;color:#8a5a12", r$note %||% "")))
    # derived per group, per harmonic: the vector-mean rhythm, in clock time
    drows <- list()
    for (h in seq_len(mod$n_harmonics %||% 1L)) {
      gr <- dance_ts_group_rhythm(ts$df, mod, h)
      if (is.null(gr)) next
      for (i in seq_len(nrow(gr))) {
        drows[[length(drows) + 1L]] <- tags$tr(
          tags$td(style = "padding:3px 12px 3px 0", sprintf("H%d amplitude — %s", h, gr$cell[i])),
          tags$td(style = "padding:3px 12px 3px 0;color:#777", "vector mean"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace", sprintf("%.3f", gr$amplitude[i])),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;color:#777", sprintf("n = %d", gr$n[i])),
          tags$td(""))
        drows[[length(drows) + 1L]] <- tags$tr(
          tags$td(style = "padding:3px 12px 3px 0", sprintf("H%d acrophase — %s", h, gr$cell[i])),
          tags$td(style = "padding:3px 12px 3px 0;color:#777", "circular"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  dance_clock_label(dance_acrophase_clock(hours = gr$acrophase_time[i], period = period,
                                                          harmonic = h, clock_origin = dance_clock_origin(mod))$hours,
                                    period, show_day = FALSE)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;color:#777",
                  if (is.finite(gr$r_bar[i])) sprintf("r-bar %.2f", gr$r_bar[i]) else ""),
          tags$td(""))
      }
    }
    for (gn in ts$groups) {
      gf <- mod$group_fits[[gn]]
      if (is.null(gf) || is.null(gf$mean_coefs)) next
      pk <- dance_curve_peak_clock(gf$mean_coefs, mod)
      if (is.null(pk)) next
      drows[[length(drows) + 1L]] <- tags$tr(
        tags$td(style = "padding:3px 12px 3px 0", sprintf("Fitted curve peak — %s", gn)),
        tags$td(style = "padding:3px 12px 3px 0;color:#777", "plotted"),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                dance_clock_label(pk$peak_clock, period, show_day = FALSE)),
        tags$td(style = sprintf("padding:3px 12px 3px 0;font-family:monospace;color:%s",
                                if (isTRUE(pk$peak_at_edge)) "#c0392b" else "#777"),
                sprintf("value %.2f%s", pk$peak_value,
                        if (isTRUE(pk$peak_at_edge)) " — at the window edge, not a peak" else "")),
        tags$td(""))
    }
    tagList(tags$table(style = "margin:4px 0", tags$tbody(rows, drows)),
            dance_help(HTML(paste(
              "Component tests on the per-participant estimates: one-way ANOVA for the",
              "scalars, Bingham et al.'s (1982) population-mean cosinor for each harmonic's",
              "amplitude and acrophase (with the joint MANOVA on the (cos, sin) vector, which",
              "has no half-cycle blind spot), and Watson-Williams on the unweighted phases.",
              "Derived rows are the amplitude-weighted vector means per group, the same",
              "estimator as the polar dial. <b>An H1 acrophase is not the peak of the drawn",
              "curve</b>; the fitted-curve-peak rows give that."))))
  }

  # the band setting of the Estimated trajectories plot: pointwise,
  # simultaneous, or none (the curves without their bands)
  harmonic_band_show <- function() !identical(input$harmonic_traj_band, "none")
  harmonic_band_kind <- function() {
    b <- input$harmonic_traj_band %||% "pointwise"
    if (b %in% c("pointwise", "simultaneous")) b else "pointwise"
  }
  ts_group_curves <- function(component = "full", band = harmonic_band_kind()) {
    ts <- harmonic_ts(); if (is.null(ts) || !isTRUE(ts$ok)) return(NULL)
    mod <- ts$mod
    tv <- mod$time_vec
    fo <- harmonic_traj_from_origin()
    times <- seq(if (fo) 0 else min(tv, na.rm = TRUE), max(tv, na.rm = TRUE), length.out = 160)
    dance_ts_group_curves(mod, ts$gvals, times, component = component, band = band,
                          ref_time = if (fo) 0 else NULL)
  }

  # DRAWN FROM THE TIME ORIGIN: when an origin before the first observation was
  # set, the curves can be drawn back to it, so the non-periodic change is
  # f(t) - f(0) from the origin. Display only: the part before the first
  # observation is an extrapolation, drawn dotted over a shaded interval, and no
  # estimate or test changes.
  harmonic_origin_lead <- function() {
    l <- suppressWarnings(as.numeric(values$harmonic_model$origin_lead %||% 0))
    if (length(l) == 1L && is.finite(l)) l else 0
  }
  # one display setting for every fitted-curve plot, set beside the origin
  harmonic_traj_from_origin <- function() harmonic_origin_lead() > 1e-9 && isTRUE(input$harmonic_draw_from_origin %||% TRUE)

  # ---- THE ANNOTATIONS OF THE THREE GRAPHS ---------------------------------------
  # Every number drawn here is read off harmonic_outcomes(), the table the "By
  # question" panel, its CSV and the report print -- so a line on the plot and a
  # row in the table cannot disagree. Which annotations: the ones ticked, plus
  # the one belonging to the quantity chosen under Pairwise comparisons.
  harmonic_traj_annot_set <- function() {
    a <- input$harmonic_traj_annot %||% character(0)
    w <- input$harmonic_traj_what %||% ""
    cl <- harmonic_outcome_selected() %||% ""
    wc <- if (nzchar(cl)) (if (cl %in% c("intercept", "full")) "mesor" else harmonic_outcome_target(cl)$what) else ""
    implied_of <- function(w) if (w %in% c("fitted_mean", "mesor")) "mean"
      else if (w %in% c("change", "avg_rate", "sat_change", "sat_avg_rate", "trend")) "change"
      else if (w %in% c("rate0", "init_slope")) "tangent"
      else if (w %in% c("A_sat", "tau")) "asymptote"
      else if (grepl("^(amplitude|phase)", w)) "acro" else character(0)
    unique(c(a, implied_of(w), implied_of(wc %||% "")))
  }
  # t0, t_end: the SAMPLED window (first to last observation). curves: the
  # drawn table (t, fit, cell), so a trend annotation starts on the drawn curve
  # wherever its zero is (the first observation, or the time origin).
  harmonic_annotate <- function(p, cmp, cells, cols, t0, t_end, period, curves = NULL) {
    ann <- harmonic_traj_annot_set()
    if (!length(ann)) return(p)
    o <- tryCatch(harmonic_outcomes(), error = function(e) NULL)
    if (is.null(o) || !isTRUE(o$ok) || is.null(o$estimates)) return(p)
    es <- o$estimates
    val <- function(q, cl) { r <- es$estimate[es$outcome %in% q & es$cell == cl]; if (length(r)) r[1] else NA_real_ }
    dash <- function(cl, a = 0.9) list(color = dance_group_rgba(cols[[cl]], a), width = 1.4, dash = "dash")
    Tw <- t_end - t0
    for (cl in cells) {
      if (identical(cmp, "full") && "mean" %in% ann) {
        m <- val(c("fitted_mean"), cl); if (!is.finite(m)) m <- val("mesor", cl)
        if (is.finite(m))
          p <- p %>% add_lines(x = c(t0, t_end), y = c(m, m), legendgroup = cl, showlegend = FALSE,
                               line = dash(cl), name = sprintf("%s: time-averaged fitted response", cl),
                               hovertemplate = sprintf("%s time-averaged fitted response %.3f<extra></extra>", cl, m))
      }
      if (identical(cmp, "trend")) {
        # y0: the drawn curve at the first observation -- 0 when the view is
        # zero there, f(t1) - f(0) when it is drawn from the time origin
        y0 <- 0; x_lo <- t0
        if (!is.null(curves)) {
          dc <- curves[curves$cell == cl, , drop = FALSE]
          if (nrow(dc) > 1) {
            y0 <- stats::approx(dc$t, dc$fit, xout = t0, rule = 2)$y
            x_lo <- min(dc$t, na.rm = TRUE)
          }
        }
        ch <- val(c("sat_change", "change"), cl)
        if ("change" %in% ann && is.finite(ch))
          p <- p %>%
            add_lines(x = c(t0, t_end), y = c(y0, y0 + ch), legendgroup = cl, showlegend = FALSE, line = dash(cl, 0.7),
                      hovertemplate = sprintf("%s average trend rate %.4g per hour<extra></extra>", cl, ch / Tw)) %>%
            add_markers(x = t_end, y = y0 + ch, legendgroup = cl, showlegend = FALSE,
                        marker = list(color = cols[[cl]], size = 9, symbol = "diamond"),
                        hovertemplate = sprintf("%s total trend change over the recording %.3f<extra></extra>", cl, ch))
        # A: the per-cell model's or the per-participant mean, else (tau shared
        # and held) the saturating trend's own coefficient
        A <- if (identical(o$trend, "exp_sat")) val(c("A_sat", "trend"), cl) else NA_real_
        tau <- val("tau", cl)
        # the slope at the first observation: rate0 is that slope; A/tau is the
        # slope at the time origin, carried to the first observation by e^(-t1/tau)
        r0 <- val(c("rate0", "avg_rate", "sat_avg_rate"), cl)
        if (!is.finite(r0)) {
          r0 <- val("init_slope", cl)
          if (is.finite(r0) && is.finite(tau) && t0 > 0) r0 <- r0 * exp(-t0 / tau)
        }
        if ("tangent" %in% ann && is.finite(r0)) {
          # the tangent at the first observation, drawn over the first quarter of
          # the window (or until it would leave the range of the change)
          tl <- Tw / 4
          if (is.finite(ch) && ch != 0 && r0 != 0) tl <- min(tl, abs(ch / r0) * 1.2)
          p <- p %>% add_lines(x = c(t0, t0 + tl), y = c(y0, y0 + r0 * tl), legendgroup = cl, showlegend = FALSE,
                               line = list(color = cols[[cl]], width = 2, dash = "dot"),
                               hovertemplate = sprintf("%s initial trend rate %.4g per hour<extra></extra>", cl, r0))
        }
        if ("asymptote" %in% ann && is.finite(A) && is.finite(tau)) {
          # on the drawn scale: f counts from the time origin (model time 0), so
          # the asymptote is A - f(ref) and the 63.2% point is at t = tau
          f_t0 <- A * (1 - exp(-t0 / tau))
          yA <- A - f_t0 + y0
          y63 <- A * (1 - exp(-1)) - f_t0 + y0
          p <- p %>%
            add_lines(x = c(x_lo, t_end), y = c(yA, yA), legendgroup = cl, showlegend = FALSE,
                      line = list(color = dance_group_rgba(cols[[cl]], 0.5), width = 1, dash = "longdash"),
                      hovertemplate = sprintf("%s asymptote A = %.3f (where the trend is heading)<extra></extra>", cl, A))
          if (tau >= x_lo && tau <= t_end + Tw * 0.5)
            p <- p %>% add_markers(x = tau, y = y63, legendgroup = cl, showlegend = FALSE,
                                   marker = list(color = cols[[cl]], size = 8, symbol = "circle-open"),
                                   hovertemplate = sprintf("%s t = tau = %.2f h after the time origin: 63.2%% of A<extra></extra>", cl, tau))
        }
      }
      kh <- dance_traj_component_harmonic(cmp)
      if ("acro" %in% ann && (cmp %in% c("harmonics", "baseline_harm") || !is.na(kh))) {
        hs <- if (!is.na(kh)) kh else 1L
        for (h in hs) {
          amp <- val(sprintf("amplitude%d", h), cl); ph <- val(sprintf("phase%d", h), cl)
          if (!is.finite(amp) || !is.finite(ph)) next
          eff <- period / h
          tt <- t0 + ph + eff * seq(-1, ceiling(Tw / eff) + 1)
          tt <- tt[tt >= t0 & tt <= t_end]
          base <- if (identical(cmp, "baseline_harm")) val("intercept", cl) else 0
          if (!is.finite(base)) base <- 0
          if (length(tt))
            p <- p %>% add_markers(x = tt, y = rep(base + amp, length(tt)), legendgroup = cl, showlegend = FALSE,
                                   marker = list(color = cols[[cl]], size = 9, symbol = "triangle-down"),
                                   hovertemplate = sprintf("%s H%d acrophase, amplitude %.3f<extra></extra>", cl, h, amp))
        }
      }
    }
    p
  }

  output$harmonic_traj_annot_note <- renderUI({
    ann <- harmonic_traj_annot_set(); cmp <- harmonic_traj_component()
    want <- c(mean = "full", change = "trend", tangent = "trend", asymptote = "trend", acro = "harmonics")
    off <- ann[!vapply(ann, function(a) identical(want[[a]], cmp) ||
                         (a == "acro" && (cmp == "baseline_harm" || grepl("^harmonic[0-9]", cmp))), logical(1))]
    if (!length(off)) return(NULL)
    lab <- c(mean = "the time-averaged fitted response", change = "the total change and average rate",
             tangent = "the initial trend rate", asymptote = "the asymptote and tau",
             acro = "the acrophase and amplitude")
    view <- c(full = "the full fitted trajectory", trend = "the non-periodic change", harmonics = "a rhythm view")
    tags$div(style = "font-size:11px;color:#777;margin:2px 0 6px 0",
             paste0("Not drawn in this view: ", paste(sprintf("%s (choose %s)", lab[off], view[want[off]]),
                                                      collapse = "; "), "."))
  })

  ts_curves_plot <- function() {
    ts <- harmonic_ts(); if (is.null(ts)) return(NULL)
    if (!isTRUE(ts$ok)) return(plotly_empty() %>% layout(title = list(text = ts$message, font = list(size = 12))))
    gc <- ts_group_curves(harmonic_traj_component())
    if (is.null(gc)) return(plotly_empty() %>% layout(title = list(text = "Fewer than two converged fits in every group.", font = list(size = 12))))
    mod <- ts$mod
    cols <- dance_group_colors(gc$cells)
    p <- plot_ly()
    for (cl in gc$cells) {
      d <- gc$table[gc$table$cell == cl, , drop = FALSE]
      if (harmonic_band_show())
        p <- p %>%
          add_ribbons(x = d$t, ymin = d$lo, ymax = d$hi, name = cl, legendgroup = cl,
                      line = list(width = 0), fillcolor = dance_group_rgba(cols[[cl]], 0.16),
                      showlegend = FALSE, hoverinfo = "skip")
      p <- p %>%
        add_lines(x = d$t, y = d$fit, name = cl, legendgroup = cl,
                  line = list(color = cols[[cl]], width = 2.4))
    }
    if (isTRUE(input$harmonic_traj_raw) && identical(harmonic_traj_component(), "full")) {
      Y <- mod$Y; g <- ts$df$group; sub <- ts$df$subject
      for (cl in gc$cells) {
        rows <- sub[g == cl]
        if (!length(rows)) next
        yy <- as.numeric(t(Y[rows, , drop = FALSE])); xx <- rep(mod$time_vec, length(rows))
        cv <- rep(rows, each = length(mod$time_vec))
        p <- dance_add_raw(p, xx, yy, cv, cols[[cl]],
                           style = input$harmonic_traj_raw_style %||% "points",
                           legendgroup = cl, name = cl, grid = sort(unique(mod$time_vec)))
      }
    }
    co <- dance_clock_origin(mod); P <- mod$period %||% 24
    p <- harmonic_annotate(p, harmonic_traj_component(), gc$cells, cols,
                           min(mod$time_vec, na.rm = TRUE), max(mod$time_vec, na.rm = TRUE), P,
                           curves = gc$table)
    brk <- pretty(range(gc$times), n = 8); brk <- brk[brk >= min(gc$times) & brk <= max(gc$times)]
    p %>% layout(
      xaxis = list(title = if (co != 0) "Clock time" else "Time", tickmode = "array", tickvals = brk,
                   ticktext = dance_clock_label(brk + co, P, show_day = TRUE, with_minutes = FALSE)),
      yaxis = list(title = if (identical(harmonic_traj_component(), "trend") && harmonic_traj_from_origin())
                     "Non-periodic change from the time origin"
                   else if (!identical(harmonic_traj_component(), "full"))
                     dance_traj_component_label(harmonic_traj_component(), P)
                   else if (!is.null(mod$dv_name)) paste0(mod$dv_name, if (!is.null(mod$dv_units)) paste0(" (", mod$dv_units, ")") else "") else "Response"),
      hovermode = "x unified", legend = list(orientation = "h", y = -0.18))
  }

  ts_diff <- reactive({
    ts <- harmonic_ts(); if (is.null(ts) || !isTRUE(ts$ok)) return(list(ok = FALSE, message = ts$message %||% ""))
    a <- input$harmonic_traj_diff_a; b <- input$harmonic_traj_diff_b
    req(a, b)
    # the same difference the mixed panel draws -- the full trajectory, pointwise
    # or simultaneous -- from the participants' own curves
    sim <- if (isTRUE(input$harmonic_traj_diff_sim)) "simultaneous" else "pointwise"
    dance_ts_diff_curve(ts_group_curves("full", band = sim), a, b, band = sim)
  })

  ts_pairwise <- function() {
    ts <- harmonic_ts(); if (is.null(ts)) return(NULL)
    if (!isTRUE(ts$ok) || ts$n_groups < 2) return(NULL)
    what <- input$harmonic_traj_what %||% "intercept"
    if (!what %in% dance_ts_pair_whats(ts$mod)) what <- "intercept"
    adj <- input$harmonic_traj_adjust %||% "holm"
    r <- dance_ts_pairwise(ts$df, ts$mod, what, adjust = adj)
    if (!isTRUE(r$ok)) return(tags$div(style = "color:#8a5a12;font-size:12px", r$message))
    tb <- r$table
    hdr <- if (r$circular) c("Pair", "Difference (h)", "Watson-Williams", "p", "p adj")
           else c("Pair", "Estimate", "95% CI", "p", "p adj", "η²p", "d")
    rows <- lapply(seq_len(nrow(tb)), function(i) {
      z <- tb[i, ]
      tags$tr(
        tags$td(style = "padding:3px 12px 3px 0", sprintf("%s vs %s", z$cell1, z$cell2)),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace", sprintf("%+.3f", z$estimate)),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                if (r$circular) sprintf("F(1, %.0f) = %.2f%s", z$df2, z$statistic,
                                        if (!isTRUE(z$assumption_ok)) " (r-bar < 0.45)" else "")
                else sprintf("[%.3f, %.3f]", z$lo, z$hi)),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace", dance_fmt_p(z$p_raw)),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;font-weight:600", dance_fmt_p(z$p_adj)),
        if (!r$circular) tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;color:#777",
                                 dance_es_cell(z$eta2_partial, z$eta2_size)),
        if (!r$circular) tags$td(style = "padding:3px 0;font-family:monospace;color:#777",
                                 dance_es_cell(z$d, z$d_size, d = TRUE)))
    })
    tagList(
      tags$table(style = "margin:4px 0",
        tags$thead(tags$tr(lapply(hdr, function(h)
          tags$th(style = "text-align:left;padding:2px 12px 2px 0;font-size:11px;color:#777;font-weight:500", h)))),
        tags$tbody(rows)),
      tags$div(style = "font-size:11px;color:#777", r$unit),
      tags$div(style = "font-size:11px;color:#777",
               if (r$circular) "No effect size for a circular test (no established analogue of eta-squared); the difference in hours is its size."
               else paste("η²p: partial eta-squared from Welch's t (t²/(t² + df)); d: Cohen's d (pooled SD), a − b.",
                          dance_es_rules_note(c("eta2", "d")))),
      dance_help(r$note))
  }

  # The model actually fitted, its random structure, and its calibration status.
  # A reader who does not know which random structure was used is reading an
  # unnamed model, and the ladder can descend.
  output$harmonic_traj_header <- renderUI({
    if (!harmonic_is_mixed()) return(ts_header())
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return(div(class = "alert alert-warning", ff$message))
    cal <- dance_traj_calibration(ff, "kr", "full")
    div(style = "background:#f7f7f7;border:1px solid #e3e3e3;border-radius:3px;padding:8px 10px;margin-bottom:10px",
        tags$div(style = "font-family:monospace;font-size:11px;color:#555",
                 sprintf("%s + %s", ff$spec$fixed_formula, ff$re_formula)),
        tags$div(style = "font-size:12px;color:#555;margin-top:4px",
                 sprintf("%s — %d participants, %d curves, %d cells. Random structure: %s (rung %d of %d).%s",
                         ff$spec$design_kind, ff$spec$n_participants, ff$spec$n_curves,
                         nrow(ff$spec$cells), ff$re_label, ff$re_rung, ff$n_rungs,
                         if (isTRUE(ff$singular))
                           sprintf(" %d variance dimension(s) at the boundary, kept.", ff$boundary_dims)
                         else "")),
        # A COST WARNING, not a hidden threshold. Kenward-Roger refits the
        # reduced model for every block, so on a large fit the tests cost
        # several times the fit itself: measured on 1052 participants with a
        # linear trend, 30 s to fit and 129 s to test. Nobody should discover
        # that by waiting. The number is an estimate from the fit's own size,
        # stated as one, and the remedy is named -- the choice stays the
        # user's, and Kenward-Roger remains the default and the recommendation.
        if (identical(input$harmonic_df_method %||% "kr", "kr") &&
            (ff$spec$n_obs %||% 0) > 4000) {
          est <- max(10, round((ff$spec$n_obs / 16000) *
                               (1 + 6 * (!identical(ff$spec$trend, "none"))) * 25))
          tags$div(style = "font-size:11px;color:#8a5a12;margin-top:6px",
                   sprintf(paste("Large fit (%s observations). Kenward-Roger refits the model",
                                 "for each block, so the tests below may take on the order of",
                                 "%d s. Satterthwaite, under Advanced, is near-instant and is",
                                 "the right choice while exploring; switch back before you report."),
                           format(ff$spec$n_obs, big.mark = ","), est))
        },
        if (identical(ff$spec$trend, "exp_sat"))
          tags$div(style = "font-size:12px;color:#555;margin-top:4px", harmonic_tau_statement(ff)),
        # the residual model, which every test below is conditional on
        tags$div(style = "font-size:12px;color:#555;margin-top:4px",
                 dance_traj_residual_statement(ff)),
        if (!isTRUE(cal$validated))
          tags$div(style = "font-size:11px;color:#8a5a12;margin-top:6px", cal$calibration)
        else tags$div(style = "font-size:11px;color:#8a5a12;margin-top:6px",
                      "Provisional calibration — see the validation notes."))
  })

  # EVERY BLOCK TEST TAB 6 NEEDS, COMPUTED ONCE.
  # ------------------------------------------------------------------------
  # Kenward-Roger refits the reduced model AND computes an adjusted covariance,
  # so one KR test costs about as much as the original fit: measured on 1052
  # participants with two harmonics, the fit took 21.2 s and each KR test 18.6 s.
  # The first version of this tab ran about five of them per render -- one per
  # factorial effect, three for the decomposition, and one more purely to read a
  # method name out of the result for a caption. That is why fitting "seemed to
  # take a long time": it was not the model, it was the same expensive test
  # being computed several times over.
  #
  # All of them now come from one reactive, so each distinct block is computed
  # once per fit and the panels read from the cache.
  harmonic_traj_tests <- reactive({
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return(NULL)
    dfm <- input$harmonic_df_method %||% "kr"
    # dance_traj_tests() (server/08f) decides which tests, deduplicates them on
    # the contrast matrix and runs each once; the exported script calls it too
    withProgress(message = "Testing coefficient blocks...", value = 0,
                 dance_traj_tests(ff, dfm, progress = function(j, n)
                   setProgress(j / n, detail = sprintf("block %d of %d", j, n))))
  })

  # The cell coefficients, cached per harmonic. dance_traj_cell_coefs() runs
  # emmeans twice internally, and the component table and every pairwise panel
  # each asked for them again -- cheap next to Kenward-Roger, but repeated on
  # every selector change, which is what makes a panel feel unresponsive.
  harmonic_traj_coefs <- reactive({
    ff <- harmonic_traj(); if (!isTRUE(ff$ok)) return(NULL)
    stats::setNames(lapply(seq_len(ff$spec$n_harmonics),
                           function(h) dance_traj_cell_coefs(ff, h)),
                    sprintf("H%d", seq_len(ff$spec$n_harmonics)))
  })

  # THE PAIRWISE CONTRASTS, cached per fit. The pairwise table and the
  # intercept / MESOR plot ask the same questions, and under Kenward-Roger every
  # pair costs a computation the size of the fit, so a contrast is computed once
  # and both panels read it -- a difference drawn in the plot is the number the
  # table prints. The store is rebuilt whenever the fit changes.
  harmonic_traj_ct_store <- reactive({
    harmonic_traj()
    new.env(parent = emptyenv())
  })
  harmonic_traj_ct <- function(what, adjust = "holm", dfm = "kr") {
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return(list(ok = FALSE, message = ff$message))
    env <- harmonic_traj_ct_store()
    key <- paste(what, adjust, dfm, sep = "|")
    if (is.null(env[[key]]))
      env[[key]] <- dance_traj_contrasts(ff, what, adjust = adjust, df_method = dfm)
    env[[key]]
  }

  # ---- 1. PRIMARY: the full trajectory difference, per factorial effect ------
  output$harmonic_traj_primary <- renderUI({
    if (!harmonic_is_mixed()) return(ts_primary())
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    dts <- ff$spec$design_terms
    # each factorial effect gets its own full-trajectory test: the main effects
    # and, when there is more than one factor, their interaction
    tt <- harmonic_traj_tests(); req(!is.null(tt))
    rows <- lapply(names(tt$effects), function(ef) {
      r <- tt$effects[[ef]]
      if (is.null(r) || !isTRUE(r$ok)) return(NULL)
      tags$tr(
        tags$td(style = "padding:4px 12px 4px 0;font-weight:600", gsub(":", " × ", ef)),
        tags$td(style = "padding:4px 12px 4px 0;font-family:monospace",
                sprintf("F(%.0f, %.1f) = %.3f", r$df1, r$df2, r$statistic)),
        tags$td(style = "padding:4px 0;font-family:monospace",
                sprintf("p %s", dance_fmt_p(r$p))))
    })
    rows <- Filter(Negate(is.null), rows)
    if (!length(rows)) return(dance_status("No testable design terms in this model."))
    tagList(tags$table(style = "margin:4px 0 6px 0", tags$tbody(rows)),
            tags$div(style = "font-size:11px;color:#777",
                     sprintf("%s. Each row tests the intercept, the trend and all harmonics jointly.",
                             tt$method)))
  })

  # ---- 2. SECONDARY: the component decomposition ----------------------------
  # ---- THE MODEL COMPARISON, MIXED-EFFECTS ---------------------------------------
  # Fitted when asked for (Compare nested models), by ML, on the fit's own frame;
  # see dance_traj_model_set() in server/08e.
  harmonic_traj_model_set <- reactive({
    mod <- values$harmonic_model
    if (is.null(mod) || !harmonic_is_mixed() || !isTRUE(mod$model_selection_requested)) return(NULL)
    ff <- harmonic_traj(); if (!isTRUE(ff$ok) || is.null(ff$long_frame)) return(NULL)
    ti <- mod$tau_spec %||% list()
    withProgress(message = "Fitting the model comparison set (ML)...", value = 0,
      dance_traj_model_set(ff$long_frame, period = ff$spec$period, k_max = mod$model_selection_k_max %||% 1L,
                           design_terms = ff$spec$design_terms, t0 = ff$spec$t0,
                           tau_mode = if (identical(ti$mode, "estimate")) "estimate" else "fixed",
                           tau_value = ti$value %||% ff$spec$tau %||% NA_real_,
                           tau_lo = ti$lo %||% NA_real_, tau_hi = ti$hi %||% NA_real_,
                           roles = ff$roles, phi = ff$phi %||% 0,
                           selected = dance_model_label(ff$spec$trend, length(ff$spec$harm_terms) %/% 2L),
                           progress = function(j, n, label) setProgress(j / n, detail = label)))
  })

  # One printer for both approaches' comparison tables.
  print_model_set <- function(ms) {
    sel <- attr(ms, "selected")
    mixed_ms <- identical(attr(ms, "method"), "mixed")
    if (mixed_ms) {
      cat("AICc of every candidate, each fitted by maximum likelihood (not REML) with its own
")
      cat("random-effects structure from the same ladder, on the same observations:
")
    } else {
      n_com <- attr(ms, "n_common"); n_all <- attr(ms, "n_participants")
      cat(sprintf("Delta-AICc across the candidate set (AICc averaged per participant, over the %s\n  participant(s) scorable under every candidate%s):\n",
                  if (is.null(n_com)) "same" else fmtn(n_com, 0),
                  if (!is.null(n_all)) sprintf(", of %s", fmtn(n_all, 0)) else ""))
    }
    cat(sprintf("  Candidates: %s\n", paste(attr(ms, "candidates") %||% ms$model, collapse = "; ")))
    if (length(attr(ms, "not_fitted")))
      cat(sprintf("  Not fitted, so not in the table: %s\n", paste(attr(ms, "not_fitted"), collapse = ", ")))
    if (!is.null(attr(ms, "tau_note"))) cat("  ", attr(ms, "tau_note"), "\n", sep = "")
    if (!is.null(attr(ms, "residual_note"))) cat("  ", attr(ms, "residual_note"), "\n", sep = "")
    cat(sprintf("  %-22s %-10s %12s %10s %8s%s\n", "model", "structure", "AICc", "dAICc", "weight",
                if (mixed_ms) "      k" else ""))
    for (i in seq_len(nrow(ms)))
      cat(sprintf("  %-22s %-10s %12s %10s %8s%s%s\n", ms$model[i], ms$structure[i] %||% "",
                  fmt2(ms$AICc[i]), fmt2(ms$dAICc[i]), fmt3(ms$weight[i]),
                  if (mixed_ms) sprintf(" %6s", fmtn(ms$k[i], 0)) else "",
                  if (!is.null(sel) && identical(ms$model[i], sel)) " <-- reported" else ""))
    cat("  Harmonics are cumulative (H1-H2 contains harmonics 1 AND 2); 'linear only' is the trend\n")
    cat("  without a rhythm, 'intercept only' neither. Not every pair is nested, so the models are\n")
    cat("  compared by AICc, not by likelihood-ratio tests. Akaike weights redistribute over this\n")
    cat("  set only: 'best of these', not 'probably correct'.\n")
  }

  # ---- THE THREE QUESTIONS ------------------------------------------------------
  # One builder per approach (server/08k_helpers_outcomes.R); this panel, the
  # CSV below and the APA report read the same two tables.
  # ---- THE SCALE AND THE GAPS ON THE PLOTS --------------------------------------
  # Applied to the finished figure (server/08m_helpers_scale.R), so every curve,
  # band, point and reference line is read back together: on a log-scale run,
  # the original scale when asked (the full response only -- a component is a
  # log ratio, and stays on the log scale, saying so); and on every run the
  # unsampled intervals shaded, the fitted curve dashed across them.
  # pre_sample: the curves start at the time origin, so the interval from it to
  # the first observation is marked as extrapolated, like an unsampled gap
  harmonic_plot_finish <- function(p, original, pre_sample = FALSE) {
    mod <- values$harmonic_model
    if (is.null(mod) || !inherits(p, "plotly")) return(p)
    sc <- mod$scale %||% dance_scale_spec()
    if (dance_scale_is_log(sc)) {
      nm <- mod$dv_name %||% "Response"
      p <- if (isTRUE(original))
        dance_plot_backtransform(p, sc, sprintf("%s%s, read back from the log scale", nm,
                                                if (!is.null(mod$dv_units)) paste0(" (", mod$dv_units, ")") else ""))
      else {
        b <- plotly::plotly_build(p)
        yt <- b$x$layout$yaxis$title
        yt <- if (is.list(yt)) yt$text %||% "" else yt %||% ""
        # the response itself is ln(name), whose units are not the name's; a
        # component keeps its own title and says which scale it is on
        whole <- !nzchar(yt) || identical(yt, "Response") || startsWith(yt, nm)
        b$x$layout$yaxis$title <- list(text = if (whole) dance_scale_label(nm, sc)
                                              else sprintf("%s, on the %s scale", yt, dance_scale_label(nm, sc)))
        b
      }
    }
    gp <- mod$gaps
    if (!is.null(gp) && nrow(gp)) {
      sh <- as.numeric(mod$origin_shift %||% 0)
      lab <- function(t) dance_clock_label(c(sh, t + sh), 24, show_day = TRUE)[-1]
      attr(gp, "hover") <- sprintf("No sampling time between %s%s and %s%s: %s. Set the threshold under Unsampled intervals (0 = off).",
        lab(gp$start), if (!is.na(gp$start_col[1] %||% NA)) sprintf(" ['%s']", gp$start_col) else "",
        lab(gp$end), if (!is.na(gp$end_col[1] %||% NA)) sprintf(" ['%s']", gp$end_col) else "", attr(gp, "rule"))
    }
    if (isTRUE(pre_sample) && harmonic_origin_lead() > 1e-9) {
      t1 <- min(mod$time_vec, na.rm = TRUE)
      hv <- c(sprintf(paste("Before the first observation: from the time origin (%s) to the first sample (%s)",
                            "nothing was observed, and the curve here is an extrapolation of the fitted model."),
                      dance_clock_label(dance_clock_origin(mod), 24, show_day = FALSE),
                      dance_clock_label(dance_clock_origin(mod) + t1, 24, show_day = FALSE)),
              if (!is.null(gp) && nrow(gp)) attr(gp, "hover") %||% rep("no sampling time in this interval", nrow(gp)))
      gp <- rbind(data.frame(start = 0, end = t1, label = "before the first sample"),
                  if (!is.null(gp) && nrow(gp)) data.frame(start = gp$start, end = gp$end, label = "no samples"))
      attr(gp, "hover") <- hv
    }
    dance_plot_layers(dance_plot_mark_gaps(p, gp, mod$time_vec))
  }

  harmonic_outcomes <- reactive({
    o <- if (harmonic_is_mixed()) {
      ff <- harmonic_traj(); req(isTRUE(ff$ok))
      dance_outcomes_mixed(ff, harmonic_traj_tests(), coefs = harmonic_traj_coefs())
    } else {
      ts <- harmonic_ts(); req(!is.null(ts), isTRUE(ts$ok))
      dance_outcomes_ts(ts$df, ts$mod)
    }
    harmonic_outcomes_annotate(o, values$harmonic_model)
  })
  # the original-scale reading (log runs) and the acrophases that fall only
  # where nothing was sampled -- the same two steps the exported script takes
  harmonic_outcomes_annotate <- function(o, mod)
    dance_outcomes_annotate(o, mod$scale, mod$gaps, mod$origin_shift, mod$time_vec, mod$period %||% 24)


  # Is tau identified? (server/08k): only when tau is estimated
  harmonic_tau_diag <- reactive({
    mod <- values$harmonic_model
    if (is.null(mod) || !identical(mod$trend_type, "exp_sat")) return(NULL)
    if (harmonic_is_mixed()) {
      ff <- harmonic_traj(); if (!isTRUE(ff$ok)) return(NULL)
      dance_tau_diagnostics_mixed(ff)
    } else dance_tau_diagnostics_ts(mod)
  })
  harmonic_tau_diag_ui <- function() {
    td <- tryCatch(harmonic_tau_diag(), error = function(e) NULL)
    if (is.null(td) || !isTRUE(td$ok)) return(NULL)
    col <- switch(td$status, identified = "#1b7f3b", `weakly identified` = "#b8860b", "#c0392b")
    tags$div(style = "border-left:3px solid #ddd;padding:4px 10px;margin:8px 0",
      h5(tags$b("Is \u03c4 identified?"), tags$span(style = sprintf("color:%s;margin-left:6px", col), td$status)),
      tags$table(tags$tbody(lapply(seq_len(nrow(td$rows)), function(i)
        tags$tr(tags$td(style = "padding:2px 12px 2px 0;color:#555", td$rows$check[i]),
                tags$td(style = "padding:2px 0;font-size:12px", td$rows$value[i]))))),
      tags$div(style = sprintf("font-size:12px;color:%s;margin-top:4px", col), td$message))
  }

  # ---- FROM THE TABLE TO THE GRAPH ---------------------------------------------
  # A click on a row of the "By question" panel: the quantity is selected under
  # Pairwise comparisons (which also switches on its annotation) and the plot
  # moves to the view that annotation is drawn in.
  harmonic_outcome_selected <- reactiveVal(NULL)
  harmonic_outcome_request <- reactiveVal(NULL)   # what the click asked of the menus
  harmonic_outcome_target <- function(q) {
    h <- suppressWarnings(as.integer(sub("^(amplitude|phase|rhythm)([0-9]+)$", "\\2", q)))
    what <- switch(q,
      full = NULL, circadian = "amplitude1", t50 = "tau", tau_lrt = "tau",
      trend_linear = , trend_log = if (harmonic_is_mixed()) "trend" else q,
      if (grepl("^rhythm[0-9]+$", q)) sprintf("amplitude%d", h) else q)
    view <- if (q %in% c("fitted_mean", "mesor", "intercept", "full")) "full"
      else if (grepl("^(amplitude|phase|rhythm)[0-9]+$", q) || identical(q, "circadian"))
        (if (!is.na(h)) sprintf("harmonic%d", h) else "harmonics")
      else "trend"
    list(what = what, view = view)
  }
  observeEvent(input$harmonic_outcome_click, {
    q <- input$harmonic_outcome_click$outcome %||% ""
    if (!nzchar(q)) return()
    harmonic_outcome_selected(q)
    tg <- harmonic_outcome_target(q)
    # only a quantity the menu offers is selected; only a view the model has
    ch_w <- if (harmonic_is_mixed()) { ff <- harmonic_traj(); if (isTRUE(ff$ok)) harmonic_traj_whats(ff) }
            else { ts <- harmonic_ts(); if (!is.null(ts)) dance_ts_pair_whats(ts$mod) }
    if (!is.null(tg$what) && tg$what %in% ch_w)
      updateSelectInput(session, "harmonic_traj_what", selected = tg$what)
    comps <- if (harmonic_is_mixed()) { ff <- harmonic_traj(); if (isTRUE(ff$ok)) dance_traj_components(ff) }
             else { mod <- values$harmonic_model; K <- as.integer(mod$n_harmonics %||% 1L)
                    c("full", "harmonics", if (K > 1L) sprintf("harmonic%d", seq_len(K)),
                      if (!identical(mod$trend_type %||% "none", "none")) c("baseline_harm", "trend")) }
    view <- if (tg$view %in% comps) tg$view else if (grepl("^harmonic", tg$view) && "harmonics" %in% comps) "harmonics" else NULL
    if (!is.null(view)) updateSelectInput(session, "harmonic_traj_component", selected = view)
    harmonic_outcome_request(list(what = if (!is.null(tg$what) && tg$what %in% ch_w) tg$what, view = view))
  })
  # choosing another quantity in the menu by hand ends the row's selection
  observeEvent(input$harmonic_traj_what, {
    q <- harmonic_outcome_selected()
    if (is.null(q)) return()
    rq <- harmonic_outcome_request()
    if (!identical(input$harmonic_traj_what, rq$what %||% input$harmonic_traj_what)) {
      harmonic_outcome_selected(NULL); harmonic_outcome_request(NULL)
    }
  }, ignoreInit = TRUE)

  output$harmonic_outcomes <- renderUI({
    o <- harmonic_outcomes()
    validate(need(isTRUE(o$ok), o$message %||% "No outcomes."))
    es <- o$estimates; ts <- o$tests
    cells <- if (!is.null(es)) unique(es$cell) else character(0)
    td <- function(..., style = "") tags$td(style = paste("padding:3px 12px 3px 0;", style), ...)
    # A ROW IS A LINK TO THE GRAPH: clicking it selects the quantity (which
    # switches on its annotation) and the view the annotation belongs to
    click <- function(q) sprintf(
      "Shiny.setInputValue('harmonic_outcome_click', {outcome: '%s', nonce: Math.random()}, {priority: 'event'})", q)
    sel_q <- harmonic_outcome_selected()
    row_style <- function(q) paste0("cursor:pointer;", if (identical(q, sel_q)) "background:#fff3cd;" else "")
    section <- function(dom) {
      t_d <- if (!is.null(ts)) ts[ts$domain == dom, , drop = FALSE] else NULL
      e_d <- if (!is.null(es)) es[es$domain == dom, , drop = FALSE] else NULL
      if ((is.null(t_d) || !nrow(t_d)) && (is.null(e_d) || !nrow(e_d))) return(NULL)
      trows <- if (!is.null(t_d) && nrow(t_d)) lapply(seq_len(nrow(t_d)), function(i) {
        r <- t_d[i, ]
        q <- if (is.na(r$outcome)) "" else r$outcome
        tags$tr(style = row_style(q), onclick = click(q), title = "Show this on the graph",
                td(if (isTRUE(r$primary)) tags$b(r$label) else r$label,
                   if (nzchar(q)) dance_eq_link(paste0("test:", q))),
                td(dance_outcome_stat_text(r), style = "font-family:monospace"),
                td(dance_fmt_p(r$p), style = "font-family:monospace"),
                td(dance_outcome_es_text(r), style = "font-family:monospace;color:#555"),
                td(r$method, style = "color:#777;font-size:11px"),
                td(if (is.na(r$note)) "" else r$note, style = "color:#8a5a12;font-size:11px"))
      })
      erows <- if (!is.null(e_d) && nrow(e_d)) lapply(unique(e_d$outcome), function(q) {
        sub <- e_d[e_d$outcome == q, , drop = FALSE]
        lab <- sub$label[1]
        tags$tr(style = row_style(q), onclick = click(q), title = "Show this on the graph",
                td(if (any(sub$primary)) tags$b(lab) else lab, dance_eq_link(q)),
                lapply(cells, function(cl) {
                  r <- sub[sub$cell == cl, , drop = FALSE]
                  td(if (nrow(r)) dance_outcome_value_text(r[1, ], o$period, o$clock_origin) else "",
                     style = "font-family:monospace")
                }),
                td(paste(unique(stats::na.omit(sub$note)), collapse = "; "),
                   style = "color:#8a5a12;font-size:11px"))
      })
      tagList(
        h5(tags$b(DANCE_OUTCOME_DOMAINS[[dom]]), style = "margin-top:12px"),
        if (length(trows)) tags$table(style = "margin:2px 0 6px 0", tags$tbody(trows)),
        if (length(erows)) tags$table(style = "margin:2px 0",
          tags$thead(tags$tr(td(tags$i("Estimate [95% interval]")),
                             lapply(cells, function(cl) td(tags$i(cl))), td(""))),
          tags$tbody(erows)))
    }
    st <- o$structure
    tagList(
      tags$div(style = "font-size:12px;color:#555", HTML(sprintf("Model: <b>%s</b>; %s.",
        DANCE_STRUCTURE_LABEL[[st]],
        if (identical(o$approach, "mixed")) "estimates and tests from the one mixed-effects model"
        else "group means of the per-participant estimates, each treated as exact"))),
      lapply(c("omnibus", "level", "rhythm", "accumulation", "accumulation_model"), section),
      if (!is.null(ts) && any(is.finite(ts$es))) dance_status(style = "font-size:11px;color:#777",
        paste("η²p: partial eta-squared, the share of variance the test's effect explains, from its F",
              if (identical(o$approach, "mixed")) "(approximate for a mixed-model F)" else "",
              "(multivariate for MANOVA/Hotelling). ", dance_es_rules_note("eta2"))),
      harmonic_tau_diag_ui(),
      dance_help(HTML(paste(
        "<b>Read the omnibus first</b>: it asks whether the groups differ at all. The domains then say",
        "how. The <b>time-averaged fitted response</b> is the whole fitted curve averaged over the",
        "recording (rhythm included); the <b>time-averaged midline level</b> is the midline (intercept + trend) averaged over it;",
        "the <b>initial midline</b> is the midline at", dance_origin_phrase(values$harmonic_model), "(t = 0), not the curve's value there.",
        if (st %in% c("trend", "combined")) paste(
        "Over one common window the <b>total trend change</b> and the <b>average trend rate</b> are one",
        "quantity in two units and share one test; the <b>initial trend rate</b> describes how fast a",
        "nonlinear trend starts, and with a common tau it is the same test again. <b>Model-specific",
        "parameters</b> describe the fitted trend, not the question: A is where a saturating trend is",
        "heading, which the recording may never reach.") else "",
        if (st %in% c("rhythm", "combined")) paste(
        "The <b>joint rhythm</b> test compares the harmonic (cos, sin) vectors and is neither an amplitude",
        "nor an acrophase test alone; acrophases are clock times of each harmonic's own maximum, not of",
        "the fitted curve's peak.") else ""))))
  })

  # ---- THE STREAMLINED VIEW (the default) ------------------------------------------
  # Read off the same outcome table as "By question", the CSV and the report:
  # the primary omnibus test, one secondary comparison per question, the rhythm
  # descriptors, and what to check before reporting. Each number has its
  # equation one click away (server/08n_helpers_equations.R); each row selects
  # its quantity on the graph, like the rows of "By question".
  output$harmonic_streamlined <- renderUI({
    o <- harmonic_outcomes()
    validate(need(isTRUE(o$ok), o$message %||% "No outcomes."))
    mod <- values$harmonic_model
    es <- o$estimates; ts <- o$tests
    cells <- if (!is.null(es)) unique(es$cell) else character(0)
    multi <- length(cells) >= 2L
    # one trajectory: its tests are against zero (is there a rhythm, a trend)
    show_tests <- multi || (!is.null(ts) && any(ts$domain %in% c("rhythm", "accumulation")))
    K <- as.integer(mod$n_harmonics %||% 0L); P <- mod$period %||% 24
    trend <- mod$trend_type %||% "none"
    alpha <- 0.05
    f2 <- function(x) formatC(x, format = "f", digits = 2)
    fp <- function(p) if (!is.finite(p)) "" else if (p < .001) "p < .001" else sprintf("p = %s", sub("^0", "", sprintf("%.3f", p)))
    stat <- function(r) paste(c(dance_outcome_stat_text(r), fp(r$p)), collapse = "; ")
    click <- function(q) sprintf("Shiny.setInputValue('harmonic_outcome_click', {outcome: '%s', nonce: Math.random()}, {priority: 'event'})", q)
    sel_q <- harmonic_outcome_selected()
    td <- function(..., style = "") tags$td(style = paste("padding:7px 14px 7px 0;vertical-align:top;", style), ...)
    th <- function(...) tags$th(style = "padding:7px 14px 7px 0;text-align:left;background:#eef3f6", ...)
    sec <- function(x) tags$h5(style = "color:#1f5f7a;font-weight:700;letter-spacing:.06em;margin:18px 0 6px 0", x)
    est_txt <- function(q, cl) {
      r <- es[es$outcome == q & es$cell == cl, , drop = FALSE]
      if (!nrow(r) || !is.finite(r$estimate[1])) return("—")
      dance_outcome_value_text(r[1, ], o$period, o$clock_origin, digits = 2)
    }
    # ---- header ----
    harm_txt <- if (K >= 1L) paste(paste0(format(P / seq_len(K)), " h"), collapse = " + ") else NULL
    tr_txt <- switch(trend, none = NULL, linear = "linear trend", log = "logarithmic trend",
      exp_sat = sprintf("saturating trend, τ %s", if (identical(mod$tau_spec$mode %||% "fixed", "fixed"))
        sprintf("= %s h (fixed)", format(mod$tau_spec$value %||% NA)) else "estimated"))
    sub <- paste(c(if (harmonic_is_mixed()) "Mixed-effects cosinor" else "Two-stage cosinor",
                   if (!is.null(harm_txt)) paste(harm_txt, if (K > 1) "harmonics" else "harmonic"), tr_txt,
                   if (dance_scale_is_log(mod$scale %||% list())) dance_scale_label(mod$dv_name, mod$scale)),
                 collapse = "  |  ")
    # ---- primary ----
    om <- if (!is.null(ts)) ts[ts$domain == "omnibus", , drop = FALSE] else NULL
    primary <- if (multi && !is.null(om) && nrow(om)) {
      r <- om[1, ]
      tags$div(style = "display:flex;gap:18px;align-items:center;background:#eef3f6;padding:12px 16px;border-radius:6px",
        tags$div(style = "font-weight:700;font-size:16px;min-width:230px", "Complete fitted trajectory", dance_eq_link("test:full")),
        tags$div(style = "font-family:monospace;font-size:15px;min-width:190px", stat(r),
                 tags$div(style = "font-size:12px;color:#555", dance_outcome_es_text(r))),
        tags$div(style = "color:#333", if (isTRUE(r$p < alpha)) "Evidence of an overall difference in the fitted trajectories."
                                       else "No clear evidence of an overall difference in the fitted trajectories."))
    }
    # ---- secondary: one row per question ----
    row_for <- function(q, title, subtitle, test_key = q, est = TRUE) {
      tr <- if (!is.null(ts)) ts[ts$outcome %in% test_key & ts$domain != "omnibus", , drop = FALSE] else NULL
      tags$tr(style = paste0("cursor:pointer;border-top:1px solid #e3e8ec;",
                             if (identical(q, sel_q)) "background:#fff3cd;" else ""),
              onclick = click(q), title = "Show this on the graph",
        td(tags$b(title), dance_eq_link(if (est) q else paste0("test:", q)),
           if (!is.null(subtitle)) tags$div(style = "color:#666;font-size:12px", subtitle)),
        lapply(cells, function(cl) td(if (est) est_txt(q, cl) else "—", style = "font-family:monospace")),
        if (show_tests) td(if (!is.null(tr) && nrow(tr)) tagList(stat(tr[1, ]), dance_eq_link(paste0(if (multi) "test:" else "zero:", q)),
                                                           tags$div(style = "font-size:12px;color:#555", dance_outcome_es_text(tr[1, ])),
                                                           tags$div(style = "color:#777;font-size:11px;font-style:italic",
                                                                    if (multi) "(unadjusted secondary)" else "(against zero)"))
                      else "—"))
    }
    Twin <- diff(range(mod$time_vec %||% c(0, 0)))
    # the level question's primary outcome, as the table marks it: the
    # time-averaged fitted response, or (no rhythm) the time-averaged midline level
    lv <- es[es$domain == "level" & es$primary & is.finite(es$estimate), , drop = FALSE]
    q_lev <- if (nrow(lv)) lv$outcome[1] else "fitted_mean"
    srows <- list(row_for(q_lev, "Overall response level",
                          if (q_lev == "mesor") "Time-averaged midline level" else "Time-averaged fitted response"))
    if (trend != "none")
      srows[[length(srows) + 1L]] <- row_for(if (any(es$outcome == "sat_change")) "sat_change" else "change",
                                             "Non-periodic trend", sprintf("Change over the observation window (~%s h)", format(round(Twin))))
    # THE RHYTHM ROWS ARE THE TABLE'S RHYTHM TESTS, no more and no fewer: the
    # joint test of all harmonics (mixed-effects) and each harmonic's own
    # (cos, sin) test (both approaches, with more than one harmonic)
    rk <- if (!is.null(ts)) intersect(c("circadian", sprintf("rhythm%d", seq_len(K))),
                                      ts$outcome[ts$domain == "rhythm"]) else character(0)
    for (q in rk) {
      h <- if (q == "circadian") NA_integer_ else as.integer(sub("^rhythm", "", q))
      ttl <- if (q == "circadian") (if (K == 1L) sprintf("%s h rhythmic component", format(P)) else "Rhythmic component, all harmonics")
             else sprintf("%s h rhythmic component", format(P / h))
      srows[[length(srows) + 1L]] <- row_for(q, ttl, if (q == "circadian" && K > 1L) "every harmonic's cosine + sine jointly"
                                                    else "joint cosine + sine", est = FALSE)
    }
    secondary <- tags$table(style = "width:100%;border-collapse:collapse",
      tags$thead(tags$tr(th("Question / Outcome"), lapply(cells, function(cl) th(sprintf("%s (95%% CI)", cl))),
                         if (show_tests) th(if (multi) "Between-group test" else "Test against zero"))),
      tags$tbody(srows))
    # ---- rhythm descriptors ----
    rhythm <- if (K >= 1L) {
      blocks <- lapply(seq_len(K), function(h) {
        ph <- es[es$outcome == sprintf("phase%d", h), , drop = FALSE]
        ph_txt <- function(cl) {
          r <- ph[ph$cell == cl, , drop = FALSE]
          if (!nrow(r) || !is.finite(r$estimate[1]) || isTRUE(grepl("not identified", r$note[1]))) return("Not estimable")
          dance_clock_label(dance_acrophase_clock(hours = r$estimate[1], period = o$period, harmonic = h,
                                                  clock_origin = o$clock_origin)$hours, o$period, show_day = FALSE)
        }
        am <- function(cl) { r <- es[es$outcome == sprintf("amplitude%d", h) & es$cell == cl, , drop = FALSE]
                             if (nrow(r) && is.finite(r$estimate[1])) f2(r$estimate[1]) else "—" }
        tags$table(style = "border-collapse:collapse;margin-right:28px;min-width:300px",
          tags$thead(tags$tr(th(sprintf("%s h component", format(P / h))), lapply(cells, th))),
          tags$tbody(
            tags$tr(style = "border-top:1px solid #e3e8ec", td(tags$b("Amplitude"), dance_eq_link(sprintf("amplitude%d", h))),
                    lapply(cells, function(cl) td(am(cl), style = "font-family:monospace"))),
            tags$tr(style = "border-top:1px solid #e3e8ec", td(tags$b("Component acrophase"), dance_eq_link(sprintf("phase%d", h))),
                    lapply(cells, function(cl) td(ph_txt(cl), style = "font-family:monospace")))))
      })
      tagList(sec("RHYTHM DESCRIPTORS (EXPLORATORY)"),
              tags$div(style = "display:flex;flex-wrap:wrap;gap:8px", blocks),
              tags$div(style = "color:#555;font-size:12px;font-style:italic;margin-top:4px",
                       "Harmonic acrophases describe isolated harmonic maxima, not the peak of the complete fitted trajectory."))
    }
    # ---- quality checks: only what applies to this run ----
    chkl <- c(
      if (multi && !is.null(om) && nrow(om))
        sprintf("Primary test is multivariate (%s); secondary comparisons are exploratory and unadjusted.", om$method[1]),
      if (identical(trend, "exp_sat") && identical(mod$tau_spec$mode %||% "fixed", "fixed"))
        "τ is fixed, so the trend-rate and asymptote tests repeat the change test.",
      if (multi) "Confidence intervals are for each group, not for group differences (those are under Detailed statistics → Pairwise comparisons).",
      if (!is.null(ts) && any(is.finite(ts$es)))
        paste0("Effect sizes are partial η² (share of variance explained) from each test's F",
               if (harmonic_is_mixed()) ", approximate for a mixed model" else "",
               "; size words after Field (2013) / Cohen (1988): .01 small, .06 medium, .14 large -- conventions, not properties of the data."),
      if (!is.null(ts) && length(unique(stats::na.omit(ts$df2[ts$domain != "omnibus"]))) > 1L)
        "Denominator degrees of freedom differ between tests; check them under Detailed statistics.",
      if (isTRUE(mod$dance_settings$use_bounds)) "Parameter bounds were applied: fits on a bound are listed in the summary; check them before publication.",
      if (dance_scale_is_log(mod$scale %||% list())) "Fitted on the log scale: levels read back as geometric means, amplitudes as peak/trough ratios (in the notes under Detailed statistics).",
      if (!is.null(mod$gaps) && nrow(mod$gaps)) sprintf("Unsampled interval(s) %s: a time reported there is extrapolated.",
                                                        dance_gap_text(mod$gaps, as.numeric(mod$origin_shift %||% 0))),
      { td_ <- tryCatch(harmonic_tau_diag(), error = function(e) NULL)
        if (isTRUE(td_$ok) && !identical(td_$status, "identified")) sprintf("τ is %s: see Detailed statistics.", td_$status) })
    checks <- if (length(chkl))
      tags$div(style = "display:flex;gap:14px;background:#eef3f6;padding:12px 16px;border-radius:6px;margin-top:16px",
        tags$div(style = "font-size:22px;color:#1f5f7a", icon("info-circle")),
        tags$div(tags$b(style = "color:#1f5f7a", "Interpretation / quality checks"),
                 tags$div(style = "font-size:13px;margin-top:4px", paste(chkl, collapse = " "))))
    tags$div(style = "max-width:1200px",
      tags$div(style = "border-left:4px solid #1f5f7a;padding-left:12px;margin:4px 0 10px 0",
        tags$h3(style = "margin:0;font-weight:700", if (multi) "Between-group comparison" else "Fitted trajectory"),
        tags$div(style = "color:#555", sub)),
      if (!is.null(primary)) tagList(sec("PRIMARY ANALYSIS"), primary),
      sec(if (multi) "SECONDARY COMPARISONS" else "ESTIMATES"), secondary,
      rhythm, checks)
  })

  # ---- ONE TRAJECTORY: estimates, intervals, tests against zero ---------------
  # The same outcome table as everywhere else (harmonic_outcomes()), shown in
  # full when the design has no factor, with the variance components the model
  # estimated; with factors the per-group results live on tab 6.
  output$harmonic_single_traj <- renderUI({
    mod <- values$harmonic_model
    if (is.null(mod)) return(NULL)
    o <- tryCatch(harmonic_outcomes(), error = function(e) NULL)
    if (is.null(o) || !isTRUE(o$ok)) return(NULL)
    es <- o$estimates; ts <- o$tests
    if (length(unique(es$cell)) > 1L)
      return(dance_status(style = "margin-top:10px",
        "Per-group estimates, intervals and tests are on tab 6 (Group / Condition Comparison)."))
    td <- function(..., style = "") tags$td(style = paste("padding:4px 14px 4px 0;vertical-align:top;", style), ...)
    th <- function(x) tags$th(style = "padding:4px 14px 4px 0;text-align:left;border-bottom:1px solid #ccc", x)
    fp <- function(p) if (!is.finite(p)) "" else if (p < .001) "< .001" else sub("^0", "", sprintf("%.3f", p))
    est_rows <- lapply(seq_len(nrow(es)), function(i) { r <- es[i, ]
      tags$tr(td(r$label, dance_eq_link(r$outcome)),
              td(dance_outcome_value_text(r, o$period, o$clock_origin, digits = 3), style = "font-family:monospace"),
              td(if (is.na(r$note)) "" else r$note, style = "color:#8a5a12;font-size:12px")) })
    tst <- if (!is.null(ts)) ts[ts$domain %in% c("rhythm", "accumulation", "level"), , drop = FALSE] else NULL
    tst_rows <- if (!is.null(tst) && nrow(tst)) lapply(seq_len(nrow(tst)), function(i) { r <- tst[i, ]
      tags$tr(td(r$label, if (!is.na(r$outcome)) dance_eq_link(paste0("zero:", r$outcome))),
              td(dance_outcome_stat_text(r), style = "font-family:monospace"), td(fp(r$p), style = "font-family:monospace"),
              td(r$method, style = "color:#777;font-size:12px")) })
    # the variance components: how much participants differ
    vc <- if (harmonic_is_mixed()) {
      ff <- harmonic_traj()
      v <- tryCatch(as.data.frame(lme4::VarCorr(ff$model)), error = function(e) NULL)
      if (!is.null(v)) {
        v <- v[is.na(v$var2), , drop = FALSE]
        tagList(h5(tags$b("Variance components (standard deviations)")),
          tags$table(tags$thead(tags$tr(th("Level"), th("Term"), th("SD"))),
            tags$tbody(lapply(seq_len(nrow(v)), function(i) tags$tr(td(v$grp[i]),
              td(if (is.na(v$var1[i])) "residual" else v$var1[i]), td(sprintf("%.4f", v$sdcor[i]), style = "font-family:monospace"))))),
          helpText("Participant level: how far participants' own coefficients spread around the trajectory (a random effect per term)."))
      }
    } else {
      df <- harmonic_ts()$df
      cols <- intersect(c("fitted_mean", "mesor_adj", "mesor", "trend_change", sprintf("amplitude_%d", seq_len(mod$n_harmonics %||% 0L))), names(df))
      lab <- c(fitted_mean = "Time-averaged fitted response", mesor_adj = "Time-averaged midline level", mesor = "Intercept",
               trend_change = "Total trend change", stats::setNames(sprintf("Amplitude H%d", seq_len(mod$n_harmonics %||% 0L)),
                                                                   sprintf("amplitude_%d", seq_len(mod$n_harmonics %||% 0L))))
      tagList(h5(tags$b(sprintf("Between-participant spread (%d participants)", nrow(df)))),
        tags$table(tags$thead(tags$tr(th("Quantity"), th("SD across participants"), th("Range"))),
          tags$tbody(lapply(cols, function(cl) { x <- df[[cl]][is.finite(df[[cl]])]
            tags$tr(td(lab[[cl]] %||% cl), td(sprintf("%.4f", stats::sd(x)), style = "font-family:monospace"),
                    td(sprintf("%.3f to %.3f", min(x), max(x)), style = "font-family:monospace")) }))))
    }
    tags$div(style = "margin-top:14px",
      h4("The single trajectory: estimates, intervals and tests"),
      helpText(if (harmonic_is_mixed()) "From the one mixed-effects model: the fixed effects, with model-based 95% intervals."
               else "From the per-participant fits: means of the participants' values with t intervals; amplitude and acrophase from the population-mean cosinor."),
      tags$table(style = "margin-bottom:10px", tags$thead(tags$tr(th("Quantity"), th("Estimate [95% interval]"), th(""))),
                 tags$tbody(est_rows)),
      if (length(tst_rows)) tagList(h5(tags$b("Tests against zero: is there a rhythm, a trend, at all?")),
        tags$table(style = "margin-bottom:10px", tags$thead(tags$tr(th("Hypothesis"), th("Statistic"), th("p"), th("Method"))),
                   tags$tbody(tst_rows))),
      vc)
  })

  output$download_harmonic_outcomes <- downloadHandler(
    filename = function() sprintf("cosinor_outcomes_by_question_%s.csv", Sys.Date()),
    content = function(file) {
      o <- tryCatch(harmonic_outcomes(), error = function(e) list(ok = FALSE, message = conditionMessage(e)))
      utils::write.csv(dance_outcomes_flat(o), file, row.names = FALSE, na = "")
    })

  output$harmonic_traj_components <- renderUI({
    if (!harmonic_is_mixed()) return(ts_components())
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    # Without a trend, the SHAPE block and the CIRCADIAN block contain exactly
    # the same terms, and printing both prints one test twice under two names --
    # which reads as corroboration. Real data made this obvious: both rows came
    # back F(12, 1823.5) = 2.028. Only the blocks that differ are shown, and
    # which those are is decided in harmonic_traj_tests() so the two panels
    # cannot disagree -- or compute the same expensive test twice.
    tt <- harmonic_traj_tests(); req(!is.null(tt))
    blocks <- Filter(function(r) isTRUE(r$ok), tt$blocks)
    no_trend <- identical(ff$spec$trend %||% "none", "none")
    lab <- c(full = "Full trajectory", shape = "Temporal shape (trend + harmonics)",
             circadian = "Rhythmic block (all harmonics)",
             trend = paste0("Non-periodic trend: ",
                            dance_traj_trend_coef_label(ff$spec$trend, ff$spec$tau,
                                                        ff$dv_units,
                                                        estimated = isTRUE(ff$tau_estimated))),
             intercept = if (no_trend) "Intercept = time-averaged midline level (no trend)"
                         else "Initial midline (t = 0)",
             mesor = "Time-averaged midline level",
             fitted_mean = "Time-averaged fitted response",
             level = "Curve value at the first observation")
    # Marked per row, and only when the table is not uniform: the denominator df
    # of an F test is a property of the approximation that produced it, so two
    # rows computed by different approximations cannot be read against each
    # other -- and a df that looks impossible next to its neighbour is usually
    # this, not an error in the fit.
    mixed <- length(tt$methods_all %||% character(0)) > 1L
    short_m <- function(m) {
      if (grepl("Kenward", m, fixed = TRUE)) return("KR")
      if (grepl("Satterth", m, fixed = TRUE)) return("Satt.")
      if (grepl("asymptotic", m, fixed = TRUE)) return("Wald")
      if (grepl("likelihood", m, fixed = TRUE)) return("LRT")
      m
    }
    rows <- lapply(names(blocks), function(b) {
      r <- blocks[[b]]
      tags$tr(
        # a block without a local label takes the shared one (never [[ ]] on a
        # name that may be absent: that is "subscript out of bounds")
        tags$td(style = "padding:3px 12px 3px 0",
                if (b %in% names(lab)) lab[[b]]
                else if (b %in% names(DANCE_TRAJ_BLOCK_LABEL)) DANCE_TRAJ_BLOCK_LABEL[[b]] else b),
        # contrasts, not terms: the hypothesis is an L matrix now, and its row
        # count is what the numerator df actually is
        tags$td(style = "padding:3px 12px 3px 0;color:#777",
                sprintf("%d contrasts", r$n_contrasts %||% length(r$terms))),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                sprintf("F(%.0f, %.1f) = %.2f", r$df1, r$df2, r$statistic)),
        tags$td(style = "padding:3px 12px 3px 0;font-family:monospace", dance_fmt_p(r$p)),
        if (mixed) tags$td(style = "padding:3px 0;font-size:11px;color:#c0392b",
                           short_m(r$method %||% "")))
    })
    # derived per-harmonic quantities, from the SAME fit
    drows <- list()
    cf <- harmonic_traj_coefs()
    for (h in seq_len(ff$spec$n_harmonics)) {
      co <- cf[[paste0("H", h)]]
      if (is.null(co) || !isTRUE(co$ok)) next
      ap <- dance_traj_amp_phase_ci(co, method = "joint", n_draw = 6000)
      if (!isTRUE(ap$ok)) next
      for (i in seq_len(nrow(ap$table))) {
        r <- ap$table[i, ]
        drows[[length(drows) + 1L]] <- tags$tr(
          tags$td(style = "padding:3px 12px 3px 0", sprintf("H%d amplitude — %s", h, r$cell)),
          tags$td(style = "padding:3px 12px 3px 0;color:#777", "derived"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  sprintf("%.3f", r$amplitude)),
          tags$td(style = "padding:3px 0;font-family:monospace",
                  sprintf("[%.3f, %.3f]", r$amplitude_lo, r$amplitude_hi)))
        drows[[length(drows) + 1L]] <- tags$tr(
          tags$td(style = "padding:3px 12px 3px 0", sprintf("H%d acrophase — %s", h, r$cell)),
          tags$td(style = "padding:3px 12px 3px 0;color:#777",
                  if (isTRUE(r$phase_defined)) "circular" else "circular (weak)"),
          # CLOCK TIME, like every other acrophase this app reports. The derived
          # column holds MODEL-ELAPSED hours on the harmonic's own effective
          # period; converting is what the legacy tables already do, and showing
          # one convention here and another there is how an acrophase gets
          # misread by exactly the offset between them.
          tags$td(style = sprintf("padding:3px 12px 3px 0;font-family:monospace;%s",
                                  if (isTRUE(r$phase_defined)) "" else "color:#aaa"),
                  dance_clock_label(
                    # $hours, NOT $first. dance_acrophase_clock() returns
                    # hours / all_hours / elapsed / effective_period / harmonic /
                    # clock_origin, and its COMMENT on the first element reads
                    # "first maximum on the clock" -- which is where $first came
                    # from. R returns NULL for a name that is not there, so this
                    # cell has been rendering EMPTY, silently, since it was
                    # written: no error, no NA, just a blank column where the
                    # acrophase should be.
                    dance_acrophase_clock(hours = r$acrophase_time,
                                          period = ff$spec$period, harmonic = h,
                                          clock_origin = ff$clock_origin %||% 0)$hours,
                    ff$spec$period, show_day = FALSE)),
          # THE INTERVAL, in the same clock as the estimate. An arc width alone
          # says how PRECISE the phase is but not WHERE it is, so it could not be
          # quoted or compared without doing the arithmetic by hand. Both now:
          # the endpoints to report, the width to compare across cells. An
          # interval crossing the period boundary is marked, because
          # "[22:40, 01:15]" read left to right looks like an empty range.
          tags$td(style = "padding:3px 0;font-family:monospace",
                  if (isTRUE(r$phase_defined)) {
                    to_clock <- function(x) dance_clock_label(
                      dance_acrophase_clock(hours = x, period = ff$spec$period,
                                            harmonic = h,
                                            clock_origin = ff$clock_origin %||% 0)$hours,
                      ff$spec$period, show_day = FALSE)
                    sprintf("[%s, %s]%s  arc %.2f h", to_clock(r$acrophase_lo),
                            to_clock(r$acrophase_hi),
                            if (isTRUE(r$acrophase_wraps)) " (wraps)" else "",
                            r$acrophase_arc_time)
                  } else "no interval: the (cos, sin) region includes the origin"))
      }
    }
    # WHERE THE DRAWN CURVE PEAKS, per cell. Asked for directly: the H1 acrophase
    # did not match the peaks visible in the trajectory plot, and it is not
    # supposed to -- H1 is one harmonic, the plotted curve is level + trend + H1 +
    # H2. Showing both, next to each other, is cheaper than explaining the
    # difference every time.
    pk <- tryCatch(dance_traj_curve_peaks(ff, "full"), error = function(e) NULL)
    if (!is.null(pk) && isTRUE(pk$ok)) {
      for (i in seq_len(nrow(pk$table))) {
        pr <- pk$table[i, ]
        drows[[length(drows) + 1L]] <- tags$tr(
          tags$td(style = "padding:3px 12px 3px 0",
                  sprintf("Fitted curve peak — %s", pr$cell)),
          tags$td(style = "padding:3px 12px 3px 0;color:#777", "plotted"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  dance_clock_label(pr$peak_clock, ff$spec$period, show_day = FALSE)),
          tags$td(style = sprintf("padding:3px 0;font-family:monospace;color:%s",
                                  if (isTRUE(pr$peak_interior)) "#777" else "#c0392b"),
                  if (isTRUE(pr$peak_interior)) sprintf("value %.2f", pr$peak_fit)
                  else sprintf("value %.2f — still rising here, so this is the end of the search window and NOT a peak",
                               pr$peak_fit)))
      }
    }
    tagList(
      tags$table(style = "margin:4px 0", tags$tbody(rows, drows)),
      dance_help(
        HTML(paste(
          "Joint rows are block tests on the fitted model; derived rows come from the",
          "<b>same</b> coefficient vector and covariance, with the acrophase interval",
          "reported as an <b>arc</b> and suppressed where the amplitude interval covers",
          "zero. Acrophases are <b>clock times</b>; the arc beside each is its width, in",
          "hours, on that harmonic's own effective period.",
          if (no_trend) paste(
            "Without a trend the midline is flat, so the intercept is the time-averaged midline level.")
          else paste(
            "The <b>intercept</b> is the midline (intercept + trend, without the",
            "harmonics) at", dance_origin_phrase(values$harmonic_model), "(t = 0); the <b>time-averaged midline level</b> is that midline",
            "averaged over the recording. The trend row tests the one trend",
            "coefficient per cell, which is the same test as the non-periodic change",
            "over the recording -- shown in the response's units under <i>Intercept,",
            "midline level and change</i>."),
          "<br><b>An H1 acrophase is not the peak of the drawn curve.</b> H1 is the first",
          "harmonic alone; the plotted trajectory is level + trend + every harmonic, and",
          "H2 has its own maximum that shifts where the sum peaks. The <i>fitted curve",
          "peak</i> rows give the time a reader takes off the plot. A third number again",
          "is the two-stage acrophase in the polar plots: a per-participant",
          "single-harmonic cosinor has to absorb H2 and the trend into one cosine, which",
          "displaces it further. Compare like with like, and judge any gap against the",
          "<b>arc</b> beside the acrophase, not against the eye."))),
      # emmeans turns its df adjustment off above 3000 observations and says so
      # on the CONSOLE, which nobody running a Shiny app is reading. The choice
      # it makes is a statistical one, so it belongs on the screen.
      local({
        nt <- Filter(Negate(is.null), lapply(cf, function(co) co$df_note))
        if (length(nt)) dance_help(
                                 HTML(nt[[1]]))
      }),
      if (mixed) tags$div(style = "font-size:11px;color:#c0392b;margin-top:4px",
        HTML(paste0(
          "<b>Not every row used the same approximation</b> (", 
          paste(vapply(tt$methods_all, short_m, character(1)), collapse = ", "),
          "). Kenward-Roger was attempted and failed on at least one block, which falls",
          " back to Satterthwaite for that block alone. The denominator df belongs to the",
          " approximation that produced it, so rows marked differently are not directly",
          " comparable with each other. Select Satterthwaite under Advanced to compute",
          " every row the same way."))))
  })

  # ---- 3. THE FOUR COMPONENT VIEWS, per design cell -------------------------
  # With no trend in the model, "nonperiodic change from origin" is identically
  # zero and "baseline + harmonics" is identical to the full trajectory. Found by
  # running on real data: the selector offered all four regardless, so two of
  # them drew a flat zero line and a duplicate. The options now follow the model.
  harmonic_traj_component <- reactive({
    cc <- input$harmonic_traj_component %||% "full"
    if (!harmonic_is_mixed()) {
      mod <- values$harmonic_model
      K <- as.integer(mod$n_harmonics %||% 1L)
      ok <- c("full", "harmonics", if (K > 1L) sprintf("harmonic%d", seq_len(K)),
              if (!identical(mod$trend_type %||% "none", "none")) c("baseline_harm", "trend"))
      if (identical(cc, "rhythm")) cc <- "baseline_harm"
      return(if (cc %in% ok) cc else "full")
    }
    ff <- harmonic_traj()
    # the fit decides the vocabulary, so a stale selection from a previous model
    # -- H2 after refitting with one harmonic, a trend view with no trend --
    # falls back rather than asking for a component that does not exist
    if (!isTRUE(ff$ok)) return(cc)
    if (cc %in% dance_traj_components(ff)) cc else "full"
  })
  observe({
    if (!harmonic_is_mixed()) {
      mod <- values$harmonic_model; if (is.null(mod)) return()
      # the same views as the mixed approach: with a trend, the trend itself
      # (the non-periodic change from the first observation), the rhythm with
      # the trend removed, and the harmonics alone
      # the same vocabulary dance_traj_components() gives the mixed model,
      # including each harmonic on its own when there is more than one
      K <- as.integer(mod$n_harmonics %||% 1L)
      comps <- c("full", "harmonics", if (K > 1L) sprintf("harmonic%d", seq_len(K)),
                 if (!identical(mod$trend_type %||% "none", "none")) c("baseline_harm", "trend"))
      ch <- stats::setNames(comps, vapply(comps, dance_traj_component_label, character(1),
                                          period = mod$period %||% 24))
      sel <- isolate(input$harmonic_traj_component) %||% "full"
      updateSelectInput(session, "harmonic_traj_component", choices = ch,
                        selected = if (sel %in% ch) sel else "full")
      return()
    }
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return()
    comps <- dance_traj_components(ff)
    ch <- stats::setNames(comps, vapply(comps, dance_traj_component_label,
                                        character(1), period = ff$spec$period))
    sel <- isolate(input$harmonic_traj_component) %||% "full"
    updateSelectInput(session, "harmonic_traj_component", choices = ch,
                      selected = if (sel %in% comps) sel else "full")
  })

  harmonic_traj_curves_build <- function() {
    if (!harmonic_is_mixed()) return(ts_curves_plot())
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    fo <- harmonic_traj_from_origin()
    pr <- dance_traj_predict(ff, conf = 0.95,
                             band = harmonic_band_kind(),
                             component = harmonic_traj_component(),
                             times = if (fo) seq(ff$spec$t0, max(ff$spec$data$t, na.rm = TRUE), length.out = 160),
                             ref_time = if (fo) ff$spec$t0 else NULL,
                             n_time = 160)
    req(isTRUE(pr$ok))
    cols <- dance_group_colors(pr$cells)
    p <- plot_ly()
    for (cl in pr$cells) {
      d <- pr$table[pr$table$cell == cl, , drop = FALSE]
      # legendgroup, or clicking a name in the legend hides the LINE and leaves
      # its band behind -- reported from a real session, and it makes the plot
      # worse than useless: a shaded band with no curve reads as a different
      # group's uncertainty. Plotly ties visibility to the group, not the name.
      if (harmonic_band_show())
        p <- p %>%
          add_ribbons(x = d$t, ymin = d$lo, ymax = d$hi, name = cl, legendgroup = cl,
                      line = list(width = 0), fillcolor = dance_group_rgba(cols[[cl]], 0.16),
                      showlegend = FALSE, hoverinfo = "skip")
      p <- p %>%
        add_lines(x = d$t, y = d$fit, name = cl, legendgroup = cl,
                  line = list(color = cols[[cl]], width = 2.4))
    }
    if (isTRUE(input$harmonic_traj_raw) &&
        identical(harmonic_traj_component(), "full")) {
      # raw points belong only under the FULL trajectory: the other three views
      # are components of the fit, and no observation corresponds to one
      dd <- ff$spec$data
      key <- if (length(ff$spec$design_terms))
        do.call(paste, c(lapply(ff$spec$design_terms, function(f) as.character(dd[[f]])),
                         list(sep = " x "))) else rep("(all)", nrow(dd))
      cvn <- if ("curve" %in% names(dd)) "curve" else "subject"
      for (cl in pr$cells) {
        i <- key == cl
        if (!any(i)) next
        p <- dance_add_raw(p, dd$t[i], dd$y[i], dd[[cvn]][i], cols[[cl]],
                           style = input$harmonic_traj_raw_style %||% "points",
                           legendgroup = cl, name = cl, grid = sort(unique(dd$t)))
      }
    }
    cmp <- harmonic_traj_component()
    kh <- dance_traj_component_harmonic(cmp)
    ylab <- if (!is.na(kh))
      sprintf("H%d component (centred on 0)", kh)
    else switch(cmp,
      full = {
        md <- values$harmonic_model
        if (!is.null(md$dv_name))
          paste0(md$dv_name, if (!is.null(md$dv_units)) paste0(" (", md$dv_units, ")") else "")
        else "Response"
      },
      harmonics = "Harmonics only (centred on 0)",
      baseline_harm = "Intercept + harmonics (trend removed)",
      trend = if (fo) "Non-periodic change from the time origin" else "Non-periodic change from the first observation")
    # CLOCK TIME ON THE AXIS, not elapsed. The model is fitted on an axis
    # anchored at the first observation, but nobody reads a sleepiness
    # trajectory in "hours since the study started", and every other plot in
    # this module already labels the clock. The tick VALUES stay on the model
    # axis so the traces do not move; only the labels are converted.
    co <- ff$clock_origin %||% 0
    P <- ff$spec$period %||% 24
    # the annotations belong to the SAMPLED window, which starts at the first
    # observation (not at the time origin, when an earlier one was set)
    p <- harmonic_annotate(p, cmp, pr$cells, cols, min(ff$spec$data$t, na.rm = TRUE),
                           max(ff$spec$data$t, na.rm = TRUE), P, curves = pr$table)
    brk <- pretty(range(pr$times), n = 8)
    brk <- brk[brk >= min(pr$times) & brk <= max(pr$times)]
    p %>% layout(
      xaxis = list(title = if (co != 0) "Clock time" else
                     sprintf("Time (%s)", ff$spec$time_units %||% "h"),
                   tickmode = "array", tickvals = brk,
                   ticktext = dance_clock_label(brk + co, P, show_day = TRUE,
                                                with_minutes = FALSE)),
      yaxis = list(title = ylab),
      hovermode = "x unified",
      legend = list(orientation = "h", y = -0.18))
  }
  output$harmonic_traj_curves <- renderPlotly(
    harmonic_plot_finish(harmonic_traj_curves_build(),
                         isTRUE(input$harmonic_traj_original %||% TRUE) &&
                           identical(harmonic_traj_component(), "full"),
                         pre_sample = harmonic_traj_from_origin()))

  output$harmonic_traj_band_note <- renderUI({
    if (!harmonic_is_mixed()) {
      gc <- ts_group_curves(harmonic_traj_component())
      return(if (is.null(gc)) NULL else dance_help(gc$note))
    }
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    cmp <- harmonic_traj_component()
    pr <- dance_traj_predict(ff, band = harmonic_band_kind(),
                             component = cmp, n_time = 2)
    req(isTRUE(pr$ok))
    # the statistic this view is a picture of: where each curve ENDS is the
    # cell's non-periodic change over the recording, tested in the panel below
    stat <- if (identical(cmp, "trend") && harmonic_traj_from_origin()) paste0(
      " Drawn from the time origin: each curve is the trend since the origin, f(t) &minus; f(0), dotted",
      " over the shaded interval before the first observation, where it is an extrapolation. The change",
      " over the recording, estimated and compared under <i>Intercept, midline level and change</i>",
      " below, is the rise from the first to the last observation (the dashed line and the diamond).")
    else if (identical(cmp, "trend")) paste0(
      " Each curve ends at its cell's non-periodic change over the recording, which is",
      " estimated and compared under <i>Intercept, midline level and change</i> below. The model",
      " has one trend coefficient per cell (the ",
      dance_traj_trend_coef_label(ff$spec$trend, ff$spec$tau, ff$dv_units,
                                                 estimated = isTRUE(ff$tau_estimated)),
      "), so every cell's curve has the same shape scaled by that coefficient: the curves",
      " differ anywhere exactly when they differ at the end, and the change's test is the",
      " coefficient's test.") else ""
    dance_help(HTML(paste0(pr$note, stat)))
  })

  # ---- 3b. INTERCEPT, MESOR AND THE NON-PERIODIC CHANGE ---------------------
  # The three level quantities per cell, and their pairwise differences:
  #   intercept  the midline (intercept + trend, no harmonics) at the first
  #              observation
  #   MESOR      that midline averaged over the recording
  #   change     how far the trend moves the midline from the first to the last
  #              observation -- the right-hand end of the "change from origin"
  #              view, and the same test as the trend coefficient
  # Without a trend the midline is flat: the intercept IS the time-averaged midline level and there is
  # no change, so one panel is drawn. Mixed: fixed-effect functionals of the one
  # model (Wald intervals) and the pairwise table's own contrasts. Two-stage:
  # group means of the per-participant estimates (t intervals) and Welch's t.
  harmonic_traj_levels <- reactive({
    if (!harmonic_is_mixed()) {
      ts <- harmonic_ts()
      if (is.null(ts) || !isTRUE(ts$ok))
        return(list(ok = FALSE, message = ts$message %||% "Press Run Harmonic Regression first."))
      mod <- ts$mod
      ls <- dance_ts_level_summary(ts$df, mod)
      if (!isTRUE(ls$ok)) return(ls)
      tv <- mod$time_vec
      return(c(ls, list(
        approach = "two_stage", trend = mod$trend_type %||% "none", tau = NULL,
        units = mod$dv_units, n_cells = ts$n_groups,
        wc = dance_window_clock(min(tv, na.rm = TRUE), max(tv, na.rm = TRUE),
                                dance_clock_origin(mod), mod$period %||% 24),
        pair = function(q, adj) dance_ts_pairwise(ts$df, mod, q, adjust = adj))))
    }
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return(list(ok = FALSE, message = ff$message))
    ls <- dance_traj_level_summary(ff)
    if (!isTRUE(ls$ok)) return(ls)
    sp <- ff$spec
    c(ls, list(
      approach = "mixed", trend = sp$trend %||% "none", tau = sp$tau,
      tau_estimated = isTRUE(ff$tau_estimated),
      units = ff$dv_units, n_cells = length(unique(ls$table$cell)),
      wc = dance_window_clock(min(sp$data$t, na.rm = TRUE), max(sp$data$t, na.rm = TRUE),
                              ff$clock_origin %||% 0, sp$period %||% 24),
      pair = function(q, adj) harmonic_traj_ct(q, adj, input$harmonic_df_method %||% "kr")))
  })

  # the axis titles: what each panel is, and where on the clock
  harmonic_level_axis_label <- function(lv, q) {
    switch(q,
      intercept = if (isTRUE(lv$has_trend)) sprintf("Intercept (at %s)", lv$wc$start)
                  else "Intercept = time-averaged midline level (no trend)",
      mesor  = sprintf("Time-averaged midline level (%s)", lv$wc$text),
      change = sprintf("Change, %s", lv$wc$text),
      change_origin = "Change since the time origin (extrapolated)",
      fitted_mean = sprintf("Time-averaged fitted response (%s)", lv$wc$text),
      avg_rate = "Average trend rate (per hour)",
      rate0 = "Initial trend rate (per hour)",
      q)
  }

  # DOT-AND-WHISKER PANELS, one per quantity: per-cell estimates with their
  # intervals, or the pairwise differences as a forest plot. Shared by the
  # intercept / MESOR panel and the saturating-trend panel, so the two read the
  # same way. `tab` has quantity, cell, estimate, lo, hi; `res` is one pairwise
  # result per quantity (cell1, cell2, estimate, lo, hi, p_raw, p_adj), and a
  # result flagged `ratio` is drawn on a log axis around 1 instead of 0.
  # at most DW_PER_ROW panels side by side; more wrap onto further rows, and
  # the plot grows by DW_ROW_PX per row (dw_plot_ui)
  DW_PER_ROW <- 4L; DW_ROW_PX <- 360L
  dw_rows <- function(n) max(1L, as.integer(ceiling(n / DW_PER_ROW)))
  dw_grid <- function(panels, shareY) {
    if (!length(panels)) return(dw_msg("Nothing to show."))
    if (length(panels) == 1L) return(panels[[1]])
    nr <- dw_rows(length(panels))
    # a short last row keeps the width of a full one: empty panels fill it
    pad <- nr * min(DW_PER_ROW, length(panels)) - length(panels)
    if (pad > 0) panels <- c(panels, rep(list(plotly_empty() %>%
      layout(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE))), pad))
    if (nr == 1L) return(subplot(panels, nrows = 1L, shareY = shareY, titleX = TRUE, titleY = TRUE, margin = 0.03))
    # plotly takes the bottom margin off every row but the last and the top
    # margin off every row but the first; row heights that give that back
    # make the plotting areas equal
    tm <- 0.05; bm <- 0.16
    extra <- c(bm, rep(tm + bm, max(0L, nr - 2L)), tm)
    base <- (1 - sum(extra)) / nr
    subplot(panels, nrows = nr, shareY = shareY, titleX = TRUE, titleY = TRUE,
            margin = c(0.03, 0.03, tm, bm), heights = base + extra)
  }
  dw_plot_ui <- function(id, n_panels) plotlyOutput(id, height = sprintf("%dpx", DW_ROW_PX * dw_rows(n_panels)))
  dw_msg <- function(m) plotly_empty() %>% layout(title = list(text = m, font = list(size = 12)))
  # readable ticks for a log axis: 1-2-5 steps inside the range, instead of
  # plotly's default of labelling every minor tick
  dw_log_ticks <- function(rng) {
    v <- as.vector(outer(c(1, 2, 5), 10^(-3:3)))
    v <- v[v >= rng[1] / 1.0001 & v <= rng[2] * 1.0001]
    if (length(v) < 2L) return(list())
    list(tickmode = "array", tickvals = v, ticktext = format(v, trim = TRUE, drop0trailing = TRUE))
  }
  dw_fmt <- function(x) formatC(x, digits = 3, format = "f")
  dw_cells_plot <- function(tab, qs, axis_lab, ytitle, unit_of = function(q) NULL) {
    cells <- unique(tab$cell)
    cols <- dance_group_colors(cells)
    xx <- seq_along(cells)
    panels <- lapply(qs, function(q) {
      d <- tab[tab$quantity == q, , drop = FALSE]
      d <- d[match(cells, d$cell), , drop = FALSE]
      u <- unit_of(q)
      p <- plot_ly()
      for (k in seq_along(cells)) {
        cl <- cells[k]
        if (!is.finite(d$estimate[k])) next
        # no legend: the axis names each cell, in the trajectories' colours
        p <- p %>% add_markers(
          x = xx[k], y = d$estimate[k], name = cl, showlegend = FALSE,
          error_y = list(type = "data", symmetric = FALSE,
                         array = d$hi[k] - d$estimate[k], arrayminus = d$estimate[k] - d$lo[k],
                         color = cols[[cl]], thickness = 1.5, width = 5),
          marker = list(color = cols[[cl]], size = 10),
          text = sprintf("%s<br>%s [%s, %s]%s", cl, dw_fmt(d$estimate[k]), dw_fmt(d$lo[k]),
                         dw_fmt(d$hi[k]), if (is.null(u)) "" else paste0(" ", u)),
          hoverinfo = "text")
      }
      p %>% layout(
        xaxis = list(title = list(text = axis_lab(q), font = list(size = 11)),
                     tickmode = "array", tickvals = xx, ticktext = cells,
                     range = c(0.4, length(cells) + 0.6)),
        yaxis = list(title = ytitle(q)))
    })
    dw_grid(panels, shareY = FALSE) %>% layout(showlegend = FALSE, hovermode = "closest")
  }
  dw_pairs_plot <- function(res, qs, axis_lab, adj) {
    ok <- vapply(res[qs], function(r) isTRUE(r$ok), logical(1))
    if (!any(ok)) return(dw_msg(res[[qs[1]]]$message %||% "No pairwise difference could be formed."))
    # one row per pair, in one order for every panel, so the panels share their
    # y axis and the pair names are printed once, on the left
    pair_lab <- function(tb) sprintf("%s - %s", tb$cell1, tb$cell2)
    all_pairs <- unique(unlist(lapply(res[qs[ok]], function(r) pair_lab(r$table))))
    n <- length(all_pairs)
    qok <- qs[ok]
    panels <- lapply(seq_along(qok), function(i) {
      q <- qok[i]
      # the pair names on the first panel of each row only
      first_in_row <- (i - 1L) %% DW_PER_ROW == 0L
      tb <- res[[q]]$table
      ratio <- isTRUE(res[[q]]$ratio)
      lab <- pair_lab(tb)
      yy <- n + 1 - match(lab, all_pairs)
      ref <- if (ratio) 1 else 0
      plot_ly() %>%
        add_segments(x = ref, xend = ref, y = 0.5, yend = n + 0.5, showlegend = FALSE,
                     hoverinfo = "skip", line = list(color = "#999", width = 1, dash = "dot")) %>%
        add_markers(x = tb$estimate, y = yy, showlegend = FALSE,
                    error_x = list(type = "data", symmetric = FALSE,
                                   array = tb$hi - tb$estimate,
                                   arrayminus = tb$estimate - tb$lo,
                                   color = "#1F6B4A", thickness = 1.5, width = 4),
                    marker = list(color = "#1F6B4A", size = 9),
                    text = sprintf("%s<br>%s%s [%s, %s]<br>p %s, %s-adjusted %s",
                                   if (ratio) sub(" - ", " / ", lab) else lab,
                                   if (ratio) "ratio " else ifelse(tb$estimate >= 0, "+", ""),
                                   dw_fmt(tb$estimate), dw_fmt(tb$lo), dw_fmt(tb$hi),
                                   vapply(tb$p_raw, dance_fmt_p, character(1)),
                                   res[[q]]$adjust %||% adj,
                                   vapply(tb$p_adj, dance_fmt_p, character(1))),
                    hoverinfo = "text") %>%
        layout(xaxis = c(list(title = list(text = axis_lab(q), font = list(size = 11)),
                              zeroline = FALSE),
                         if (ratio) c(list(type = "log"),
                                      dw_log_ticks(range(c(tb$lo, tb$hi), na.rm = TRUE)))
                         else NULL),
               yaxis = list(tickmode = "array", tickvals = rev(seq_len(n)), ticktext = all_pairs,
                            showticklabels = first_in_row,
                            range = c(0.4, n + 0.6), automargin = TRUE))
    })
    dw_grid(panels, shareY = FALSE) %>% layout(showlegend = FALSE, hovermode = "closest")
  }

  output$harmonic_traj_levels_plot_ui <- renderUI({
    lv <- harmonic_traj_levels()
    dw_plot_ui("harmonic_traj_levels_plot", if (isTRUE(lv$ok)) length(lv$quantities) else 1L)
  })
  output$harmonic_traj_sat_plot_ui <- renderUI({
    si <- harmonic_traj_satinfo()
    view <- input$harmonic_traj_sat_view %||% "cells"
    n <- if (isTRUE(si$ok) && view %in% c("cells", "pairs")) length(si$quantities %||% DANCE_TRAJ_SAT_PARS) else 1L
    dw_plot_ui("harmonic_traj_sat_plot", n)
  })

  output$harmonic_traj_levels_plot <- renderPlotly({
    lv <- harmonic_traj_levels()
    if (!isTRUE(lv$ok)) return(dw_msg(lv$message %||% ""))
    view <- input$harmonic_traj_level_view %||% "cells"
    qs <- lv$quantities
    u <- if (!is.null(lv$units) && nzchar(lv$units)) lv$units else NULL
    axis_lab <- function(q) harmonic_level_axis_label(lv, q)
    if (identical(view, "pairs")) {
      if ((lv$n_cells %||% 1L) < 2) return(dw_msg("Only one cell: there is no difference to show."))
      adj <- input$harmonic_traj_adjust %||% "holm"
      res <- withProgress(message = "Testing the pairwise differences...", value = 0, {
        lapply(qs, function(q) { incProgress(1 / length(qs)); lv$pair(q, adj) })
      })
      names(res) <- qs
      return(dw_pairs_plot(res, qs, axis_lab, adj))
    }
    dw_cells_plot(lv$table, qs, axis_lab,
                  ytitle = function(q) if (identical(q, qs[1])) (u %||% "Response units") else "",
                  unit_of = function(q) u)
  })

  output$harmonic_traj_levels_note <- renderUI({
    lv <- harmonic_traj_levels()
    if (!isTRUE(lv$ok)) return(NULL)
    view <- input$harmonic_traj_level_view %||% "cells"
    mixed <- identical(lv$approach, "mixed")
    win <- lv$wc$text
    what <- if (!isTRUE(lv$has_trend)) paste(
      "Without a trend the midline is flat, so the intercept is the time-averaged midline level: one number per cell.")
    else paste0(
      "The <b>midline</b> is the curve without its harmonics: intercept + trend. ",
      "<b>Intercept</b>: the midline at ", lv$wc$start, ", where the trend is zero. ",
      "<b>Time-averaged midline level</b>: the midline averaged over ", win, ". ",
      "<b>Change</b>: how far the trend moves the midline from ", win,
      " -- the end of the <i>non-periodic change from origin</i> view, in the response's units.")
    trend_txt <- if (!isTRUE(lv$has_trend)) NULL else if (mixed) {
      sprintf(paste(" The model estimates one trend coefficient per cell, the %s, so the change is",
                    "that coefficient times %s, and testing the change <b>is</b> testing that",
                    "coefficient."),
              dance_traj_trend_coef_label(lv$trend, lv$tau, lv$units, estimated = isTRUE(lv$tau_estimated)),
              dance_traj_change_factor_text(lv$window))
    } else if (identical(lv$trend, "exp_sat")) {
      paste(" Each participant's change uses their own rise A and time constant tau,",
            "so it summarises both saturating parameters in one number, in the response's units.")
    } else NULL
    how <- if (mixed) {
      if (identical(view, "pairs"))
        sprintf(paste("Differences are the pairwise contrasts of the table below (%s), drawn with",
                      "per-comparison 95%% intervals; the hover gives the raw and the adjusted p."),
                if (identical(input$harmonic_df_method %||% "kr", "kr")) "Kenward-Roger" else "Satterthwaite")
      else "Cell estimates are fixed-effect functionals of the one model, with 95% Wald intervals."
    } else {
      if (identical(view, "pairs"))
        "Differences are Welch's t on the per-participant estimates, as in the pairwise table, with per-comparison 95% intervals; the hover gives the raw and the adjusted p."
      else "Group means of the per-participant estimates, with 95% t intervals."
    }
    dance_help(
             HTML(paste0(what, trend_txt %||% "", " ", how)))
  })

  # ---- 3c. THE SATURATING TREND: A, TAU AND A/TAU ----------------------------
  # Mixed: from the per-cell nonlinear model when it was requested (08i), and the
  # tau profile when tau was estimated for all cells. Two-stage: group means of
  # the per-participant A, tau and A/tau. Same plots either way.
  harmonic_traj_satinfo <- reactive({
    mod <- values$harmonic_model
    if (is.null(mod)) return(list(ok = FALSE, message = "Press Run Harmonic Regression first."))
    if (!identical(mod$trend_type %||% "none", "exp_sat"))
      return(list(ok = FALSE, message = "The fitted model has no saturating trend."))
    if (!harmonic_is_mixed()) {
      ts <- harmonic_ts()
      if (is.null(ts) || !isTRUE(ts$ok)) return(list(ok = FALSE, message = ts$message %||% ""))
      sm <- dance_ts_sat_summary(ts$df, mod)
      if (!isTRUE(sm$ok)) return(sm)
      return(list(ok = TRUE, approach = "two_stage", table = sm$table, units = mod$dv_units,
                  quantities = sm$quantities,
                  n_cells = ts$n_groups, mod = mod, df = ts$df,
                  pair = function(q, adj) dance_ts_pairwise(ts$df, mod, q, adjust = adj),
                  curves = function() dance_ts_sat_curves(ts$df, mod),
                  clock_origin = dance_clock_origin(mod), t0 = as.numeric(mod$t_offset %||% 0),
                  period = mod$period %||% 24))
    }
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return(list(ok = FALSE, message = ff$message))
    sf <- ff$sat
    have <- !is.null(sf) && isTRUE(sf$ok)
    tab <- if (have) {
      st <- sf$table
      rbind(data.frame(quantity = "sat_change", cell = st$cell, estimate = st$change,
                       lo = st$change_lo, hi = st$change_hi, stringsAsFactors = FALSE),
            data.frame(quantity = "sat_avg_rate", cell = st$cell, estimate = st$avg_rate,
                       lo = st$avg_rate_lo, hi = st$avg_rate_hi, stringsAsFactors = FALSE),
            data.frame(quantity = "A_sat", cell = st$cell, estimate = st$A, lo = st$A_lo,
                       hi = st$A_hi, stringsAsFactors = FALSE),
            data.frame(quantity = "tau", cell = st$cell, estimate = st$tau, lo = st$tau_lo,
                       hi = st$tau_hi, stringsAsFactors = FALSE),
            data.frame(quantity = "init_slope", cell = st$cell, estimate = st$init_slope,
                       lo = st$init_slope_lo, hi = st$init_slope_hi, stringsAsFactors = FALSE))
    } else NULL
    list(ok = TRUE, approach = "mixed", ff = ff, sf = sf, have = have, table = tab,
         quantities = DANCE_TRAJ_SAT_PARS,
         units = ff$dv_units, n_cells = if (have) sf$n_cells else nrow(dance_traj_cell_grid(ff$spec)),
         pair = function(q, adj) if (have) dance_traj_sat_pairwise(sf, q, adjust = adj)
                                 else list(ok = FALSE, message = "Not estimated per cell."),
         curves = function() if (have) dance_traj_sat_curves(sf) else NULL,
         clock_origin = ff$clock_origin %||% 0, t0 = ff$spec$t0, period = ff$spec$period %||% 24)
  })

  harmonic_sat_axis_label <- function(q, units) switch(q,
    sat_change = "Total trend change", sat_avg_rate = "Average trend rate",
    A_sat = "Asymptotic change A", tau = "Time constant \u03c4", init_slope = "Initial rate A/\u03c4", q)
  harmonic_sat_ytitle <- function(q, units) {
    u <- if (is.null(units) || !nzchar(units)) "response units" else units
    switch(q, A_sat = u, sat_change = u, tau = "hours", init_slope = paste(u, "per hour"),
           sat_avg_rate = paste(u, "per hour"), "")
  }

  output$harmonic_traj_sat_header <- renderUI({
    si <- harmonic_traj_satinfo()
    note <- function(...) tags$div(style = "font-size:11px;color:#777;margin:2px 0 6px 0", HTML(paste0(...)))
    # a model's error message goes into HTML below, so it is escaped first
    esc <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE),
                                              fixed = TRUE), fixed = TRUE)
    if (!isTRUE(si$ok)) return(note(si$message %||% ""))
    if (identical(si$approach, "two_stage")) {
      ts_tau <- si$mod$tau_spec
      if (identical(ts_tau$mode, "fixed"))
        return(note("Every participant's fit held \u03c4 at ", format(signif(ts_tau$value, 3)),
                    " h, set under Model Specification, and estimated A; A/\u03c4 is each ",
                    "participant's A divided by that value. \u03c4 is not compared: it is ",
                    "the same for everyone by construction."))
      nb <- dance_ts_tau_at_bound(si$mod, si$df$subject)
      return(note("Group means of the per-participant fits, each of which estimates A and ",
                  "\u03c4 jointly",
                  if (isTRUE(ts_tau$range_ok)) paste0(", \u03c4 within ", format(ts_tau$lo),
                                                      " to ", format(ts_tau$hi), " h") else "",
                  "; A/\u03c4 is each participant's own ratio.",
                  if (nb > 0) sprintf(paste0(
                    " <span style='color:#8a5a12'>%d participant(s) reached an end of that ",
                    "range: their \u03c4 is a bound, not an estimate (the fits are flagged; ",
                    "excluding fits on a bound is under Advanced).</span>"), nb) else "",
                  " Over a short recording A and \u03c4 trade off along a ridge, so a ",
                  "participant's A and \u03c4 are individually unstable: A/\u03c4 and the ",
                  "change over the recording are the steadier numbers."))
    }
    ff <- si$ff
    tau_txt <- harmonic_tau_statement(ff)
    if (!isTRUE(si$have))
      return(note(tau_txt, " With one \u03c4 for every cell, A/\u03c4 differs between ",
                  "cells only through A, which the trend row and the change above already ",
                  "test. To estimate and compare \u03c4 and A/\u03c4 per cell, tick <i>Also ",
                  "estimate A and \u03c4 in every cell</i> under Model Specification and run ",
                  "again.",
                  if (!is.null(si$sf) && !isTRUE(si$sf$ok))
                    paste0("<br><span style='color:#8a5a12'>The per-cell model was requested ",
                           "and did not fit: ", esc(si$sf$message), "</span>")
                  else ""))
    sf <- si$sf
    lrt <- sf$lrt
    lrt_txt <- if (isTRUE(lrt$ok))
      sprintf(paste("<b>Is one \u03c4 enough?</b> Likelihood-ratio test, a \u03c4 per cell",
                    "against one \u03c4 (%.3g h): &chi;&sup2;(%d) = %.2f, p %s."),
              lrt$tau_common, lrt$df, lrt$statistic, dance_fmt_p(lrt$p))
      else esc(lrt$message %||% "")
    flags <- dance_traj_sat_flags(sf)
    tagList(
      note(sprintf(paste("Nonlinear mixed model (nlme, maximum likelihood): every parameter per",
                         "cell, %s; random structure: %s (%d of %d tried).",
                         "Intervals and tests on %d df (participants minus between-participant",
                         "cells)."),
                   if (!is.null(sf$tau_range))
                     sprintf("\u03c4 searched only within %s to %s h", format(sf$tau_range[1]),
                             format(sf$tau_range[2]))
                   else "\u03c4 on the log scale",
                   sf$re_label, sf$rung, sf$n_rungs, sf$df),
           "<br>", lrt_txt, "<br>", tau_txt),
      if (length(flags)) tags$div(style = "font-size:11px;color:#8a5a12;margin:2px 0 6px 0",
                                  HTML(paste(flags, collapse = "<br>"))))
  })

  output$harmonic_traj_sat_plot <- renderPlotly({
    si <- harmonic_traj_satinfo()
    if (!isTRUE(si$ok)) return(dw_msg(si$message %||% ""))
    view <- input$harmonic_traj_sat_view %||% "cells"
    qs <- si$quantities %||% DANCE_TRAJ_SAT_PARS
    if (identical(view, "profile")) {
      pr <- if (identical(si$approach, "mixed")) si$ff$tau_profile else NULL
      if (is.null(pr)) return(dw_msg(if (identical(si$approach, "mixed"))
        "Tau was held at a value, not profiled: choose to estimate it under Model Specification."
        else "Under two-stage, tau is estimated per participant; there is no shared profile."))
      pf <- pr$profile
      top <- max(pf$logLik); cut <- top - 1.92
      # the region that matters: the maximum and the 1.92 cutoff below it. Grid
      # points far down the profile (tiny tau) would squash it flat.
      ylo <- top - 12
      lt <- dw_log_ticks(range(pf$tau))
      p <- plot_ly() %>%
        add_lines(x = pf$tau, y = pf$logLik, line = list(color = "#1F6B4A", width = 2),
                  name = "profile", hoverinfo = "text",
                  text = sprintf("tau %.2f h<br>log-likelihood %.2f", pf$tau, pf$logLik)) %>%
        add_markers(x = pf$tau, y = pf$logLik, marker = list(color = "#1F6B4A", size = 5),
                    showlegend = FALSE, hoverinfo = "skip") %>%
        add_segments(x = min(pf$tau), xend = max(pf$tau), y = cut, yend = cut,
                     line = list(color = "#999", dash = "dot", width = 1), hoverinfo = "skip",
                     name = "95% cutoff (max - 1.92)")
      if (!isTRUE(pr$flat)) {
        p <- p %>% add_markers(x = pr$tau, y = max(pf$logLik[abs(pf$tau - pr$tau) < 1e-9], top),
                               marker = list(color = "#c0392b", size = 10), name = "estimate",
                               hoverinfo = "text", text = sprintf("tau = %.2f h", pr$tau))
        for (b in pr$ci[is.finite(pr$ci)])
          p <- p %>% add_segments(x = b, xend = b, y = ylo, yend = cut, hoverinfo = "text",
                                  text = sprintf("95%% profile interval end: %.2f h", b),
                                  line = list(color = "#c0392b", dash = "dot", width = 1))
      }
      return(p %>% layout(xaxis = c(list(title = "Time constant \u03c4 (h)", type = "log"), lt),
                          yaxis = list(title = "Profile log-likelihood (ML)", range = c(ylo, top + 1)),
                          showlegend = FALSE, hovermode = "closest"))
    }
    if (identical(si$approach, "mixed") && !isTRUE(si$have))
      return(dw_msg("A and tau were not estimated per cell (see the note above)."))
    if (identical(view, "curves")) {
      cv <- si$curves()
      if (is.null(cv)) return(dw_msg("No trend curves to draw."))
      cols <- dance_group_colors(cv$cells)
      p <- plot_ly()
      for (cl in cv$cells) {
        d <- cv$table[cv$table$cell == cl, , drop = FALSE]
        p <- p %>%
          add_ribbons(x = d$tt, ymin = d$lo, ymax = d$hi, legendgroup = cl, name = cl,
                      line = list(width = 0), fillcolor = dance_group_rgba(cols[[cl]], 0.16),
                      showlegend = FALSE, hoverinfo = "skip") %>%
          add_lines(x = d$tt, y = d$fit, legendgroup = cl, name = cl,
                    line = list(color = cols[[cl]], width = 2.4))
      }
      brk <- pretty(range(cv$table$tt), n = 8)
      brk <- brk[brk >= min(cv$table$tt) & brk <= max(cv$table$tt)]
      return(p %>% layout(
        xaxis = list(title = "Clock time", tickmode = "array", tickvals = brk,
                     ticktext = dance_clock_label(brk + si$t0 + si$clock_origin, si$period,
                                                  show_day = TRUE, with_minutes = FALSE)),
        yaxis = list(title = sprintf("Non-periodic change from the first observation (%s)",
                                     si$units %||% "response units")),
        hovermode = "x unified", legend = list(orientation = "h", y = -0.2)))
    }
    if (identical(view, "pairs")) {
      if ((si$n_cells %||% 1L) < 2) return(dw_msg("Only one cell: there is no difference to show."))
      adj <- input$harmonic_traj_adjust %||% "holm"
      res <- lapply(qs, function(q) si$pair(q, adj)); names(res) <- qs
      lab <- function(q) paste0(harmonic_sat_axis_label(q, si$units),
                                if (isTRUE(res[[q]]$ratio)) " (ratio)" else " (difference)")
      return(dw_pairs_plot(res, qs, lab, adj))
    }
    dw_cells_plot(si$table, qs, function(q) harmonic_sat_axis_label(q, si$units),
                  ytitle = function(q) harmonic_sat_ytitle(q, si$units),
                  unit_of = function(q) harmonic_sat_ytitle(q, si$units))
  })

  # the omnibus tests per parameter: every cell equal, and each factorial effect
  output$harmonic_traj_sat_tests <- renderUI({
    si <- harmonic_traj_satinfo()
    if (!isTRUE(si$ok) || (si$n_cells %||% 1L) < 2) return(NULL)
    lab <- function(q) dance_traj_sat_label(q, si$units)
    td <- function(x, mono = FALSE) tags$td(style = paste0("padding:3px 12px 3px 0", if (mono) ";font-family:monospace" else ""), x)
    if (identical(si$approach, "two_stage")) {
      cols <- c(A_sat = "A_sat", tau = "tau", init_slope = "init_slope")
      cols <- cols[names(cols) %in% (si$quantities %||% names(cols))]
      rows <- lapply(names(cols), function(q) {
        r <- dance_group_linear_test(si$df[[cols[[q]]]], si$df$group)
        if (is.null(r)) return(NULL)
        tags$tr(td(lab(q)), td("one-way ANOVA"), td(sprintf("F(%g, %g) = %.2f", r$df1, r$df2, r$F), TRUE),
                td(dance_fmt_p(r$p), TRUE))
      })
      return(tagList(tags$table(style = "margin:4px 0", tags$tbody(rows)),
                     tags$div(style = "font-size:11px;color:#777",
                              "Pairwise comparisons of A, tau and A/tau are in the pairwise table below.")))
    }
    if (!isTRUE(si$have)) return(NULL)
    ff <- si$ff; sf <- si$sf
    dts <- ff$spec$design_terms
    effects <- c(list(character(0)),
                 if (length(dts) > 1L) unlist(lapply(seq_along(dts), function(k)
                   utils::combn(dts, k, simplify = FALSE)), recursive = FALSE) else NULL)
    rows <- list()
    for (q in DANCE_TRAJ_SAT_PARS) for (ef in effects) {
      r <- dance_traj_sat_test(sf, ff, q, ef)
      if (!isTRUE(r$ok)) next
      rows[[length(rows) + 1L]] <- tags$tr(
        td(paste0(lab(q), if (length(ef)) paste0(" \u2014 ", paste(ef, collapse = " \u00d7 ")) else " \u2014 all cells equal")),
        td(r$method), td(sprintf("F(%g, %g) = %.2f", r$df1, r$df2, r$statistic), TRUE),
        td(dance_fmt_p(r$p), TRUE))
    }
    if (isTRUE(sf$lrt$ok))
      rows[[length(rows) + 1L]] <- tags$tr(
        td(paste0(lab("tau"), " \u2014 one \u03c4 for all cells")), td("likelihood ratio"),
        td(sprintf("\u03c7\u00b2(%d) = %.2f", sf$lrt$df, sf$lrt$statistic), TRUE),
        td(dance_fmt_p(sf$lrt$p), TRUE))
    tagList(tags$table(style = "margin:4px 0", tags$tbody(rows)),
            dance_help(HTML(paste(
              "Wald tests on the per-cell estimates of the nonlinear model; \u03c4 is tested on",
              "the log scale, and A/\u03c4 through the delta method. The likelihood-ratio test",
              "for \u03c4 compares the model with a \u03c4 per cell against the same model with",
              "one \u03c4, and is the better test of the two for \u03c4.",
              "Pairwise comparisons are in the pairwise table below."))))
  })

  # ---- 4. DIFFERENCE CURVE: one contrast, not two curves subtracted ---------
  output$harmonic_traj_diff_a_ui <- renderUI({
    if (!harmonic_is_mixed()) {
      ts <- harmonic_ts(); req(!is.null(ts), isTRUE(ts$ok))
      return(selectInput("harmonic_traj_diff_a", "Group A:", choices = ts$groups, selected = ts$groups[1]))
    }
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    cl <- dance_traj_cell_grid(ff$spec)$.cell
    selectInput("harmonic_traj_diff_a", "Cell A:", choices = cl, selected = cl[1])
  })
  output$harmonic_traj_diff_b_ui <- renderUI({
    if (!harmonic_is_mixed()) {
      ts <- harmonic_ts(); req(!is.null(ts), isTRUE(ts$ok))
      return(selectInput("harmonic_traj_diff_b", "Group B:", choices = ts$groups,
                         selected = if (length(ts$groups) > 1) ts$groups[2] else ts$groups[1]))
    }
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    cl <- dance_traj_cell_grid(ff$spec)$.cell
    selectInput("harmonic_traj_diff_b", "Cell B:", choices = cl,
                selected = if (length(cl) > 1) cl[2] else cl[1])
  })

  harmonic_traj_diff <- reactive({
    if (!harmonic_is_mixed()) return(ts_diff())
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    a <- input$harmonic_traj_diff_a; b <- input$harmonic_traj_diff_b
    req(a, b)
    dance_traj_diff_curve(ff, a, b, n_time = 160,
                          band = if (isTRUE(input$harmonic_traj_diff_sim))
                            "simultaneous" else "pointwise")
  })

  output$harmonic_traj_diff_plot <- renderPlotly({
    dc <- harmonic_traj_diff()
    if (!isTRUE(dc$ok)) return(plotly_empty() %>%
                                 layout(title = list(text = dc$message, font = list(size = 12))))
    d <- dc$table
    plot_ly() %>%
      # legendgroup: the band has no legend entry of its own, so without it
      # hiding the difference curve leaves its shading behind
      add_ribbons(x = d$t, ymin = d$lo, ymax = d$hi, line = list(width = 0),
                  legendgroup = "diff",
                  fillcolor = "rgba(31,107,74,0.16)", showlegend = FALSE, hoverinfo = "skip") %>%
      add_lines(x = d$t, y = d$diff, line = list(color = "#1F6B4A", width = 2.4),
                legendgroup = "diff",
                name = sprintf("%s − %s", dc$cell1, dc$cell2)) %>%
      add_lines(x = range(d$t), y = c(0, 0),
                line = list(color = "#999", width = 1, dash = "dot"),
                showlegend = FALSE, hoverinfo = "skip") %>%
      layout(xaxis = local({
               ff <- harmonic_traj(); co <- ff$clock_origin %||% 0
               brk <- pretty(range(d$t), n = 8)
               brk <- brk[brk >= min(d$t) & brk <= max(d$t)]
               list(title = if (co != 0) "Clock time" else "Time",
                    tickmode = "array", tickvals = brk,
                    ticktext = dance_clock_label(brk + co, ff$spec$period %||% 24,
                                                 show_day = TRUE, with_minutes = FALSE))
             }),
             yaxis = list(title = sprintf("%s − %s", dc$cell1, dc$cell2)),
             hovermode = "x unified", showlegend = FALSE)
  })

  output$harmonic_traj_diff_note <- renderUI({
    dc <- harmonic_traj_diff()
    if (!isTRUE(dc$ok)) return(NULL)
    d <- dc$table
    sep <- if (any(d$excludes_zero)) {
      r <- range(d$t[d$excludes_zero])
      sprintf("The band excludes zero between %.1f and %.1f h.", r[1], r[2])
    } else "The band covers zero throughout."
    tags$div(style = "font-size:11px;color:#777;margin-top:4px",
             paste(sep, dc$note))
  })

  # ---- 5. PAIRWISE POST-HOC, over an arbitrary factorial --------------------
  output$harmonic_traj_effect_ui <- renderUI({
    if (!harmonic_is_mixed())
      return(selectInput("harmonic_traj_effect", "Effect to inspect:", choices = c("All groups" = "_all_")))
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    dts <- ff$spec$design_terms
    ch <- c("All design cells" = "_all_")
    if (length(dts) > 1) {
      # simple effects: one factor, inside each level of the others
      for (f in dts) ch[sprintf("%s, within each other level", f)] <- f
    }
    selectInput("harmonic_traj_effect", "Effect to inspect:", choices = ch)
  })

  # The pairwise vocabulary follows the fit, like the component selector: the
  # omnibus blocks a model can answer depend on whether it has a trend and more
  # than one harmonic, and a duplicate pair of blocks is one entry, not two.
  observe({
    # a selection from an earlier model maps forward: "amplitude" means H1, and
    # "level" (the old first entry) means the intercept that replaced it
    fwd <- function(sel) {
      if (identical(sel, "amplitude")) return("amplitude1")
      if (identical(sel, "phase")) return("phase1")
      if (identical(sel, "level")) return("intercept")
      sel
    }
    if (!harmonic_is_mixed()) {
      mod <- values$harmonic_model; if (is.null(mod)) return()
      ws <- dance_ts_pair_whats(mod)
      ch <- stats::setNames(ws, vapply(ws, dance_ts_pair_label, character(1),
                                       period = mod$period %||% 24,
                                       trend = mod$trend_type %||% "none",
                                       units = mod$dv_units))
      sel <- fwd(isolate(input$harmonic_traj_what) %||% "intercept")
      updateSelectInput(session, "harmonic_traj_what", choices = ch,
                        selected = if (sel %in% ws) sel else "intercept")
      return()
    }
    ff <- harmonic_traj()
    if (!isTRUE(ff$ok)) return()
    ws <- harmonic_traj_whats(ff)
    ch <- stats::setNames(ws, vapply(ws, function(w)
      if (w %in% DANCE_TRAJ_SAT_PARS) dance_traj_sat_label(w, ff$dv_units)
      else dance_traj_pair_label(w, period = ff$spec$period, n_harmonics = ff$spec$n_harmonics,
                                 trend = ff$spec$trend %||% "none"), character(1)))
    sel <- fwd(isolate(input$harmonic_traj_what) %||% "intercept")
    updateSelectInput(session, "harmonic_traj_what", choices = ch,
                      selected = if (sel %in% ws) sel else "intercept")
  })

  # The pairwise vocabulary of the mixed model: the trajectory model's own, and,
  # when the per-cell nonlinear model was fitted, A, tau and A/tau after the
  # level quantities.
  harmonic_traj_whats <- function(ff) {
    ws <- dance_traj_pair_whats(ff)
    if (!isTRUE(ff$sat$ok)) return(ws)
    # With tau estimated per cell, the accumulation outcomes and A come from the
    # per-cell nonlinear model (tau's uncertainty carried through) and replace
    # the shared-tau ones: two rows of one name with different numbers would be
    # one too many.
    ws <- setdiff(ws, c("change", "avg_rate", "rate0", "trend"))
    k <- max(c(0L, which(ws %in% DANCE_TRAJ_LEVEL_QUANTITIES)))
    append(ws, DANCE_TRAJ_SAT_PARS, after = k)
  }

  # A, tau and A/tau pairwise, from the per-cell nonlinear model: over the whole
  # design, or inside each slice of the other factors (the simple effects).
  harmonic_sat_pairwise_ui <- function(ff, what, adj, eff) {
    sf <- ff$sat
    dts <- ff$spec$design_terms
    grid <- sf$grid
    slices <- if (identical(eff, "_all_") || !(eff %in% dts)) list(list(title = NULL, cells = NULL))
      else {
        others <- setdiff(dts, eff)
        lv <- lapply(others, function(f) levels(ff$spec$data[[f]])); names(lv) <- others
        g2 <- expand.grid(lv, stringsAsFactors = FALSE)
        lapply(seq_len(nrow(g2)), function(i) {
          keep <- rep(TRUE, nrow(grid))
          for (f in others) keep <- keep & as.character(grid[[f]]) == as.character(g2[[f]][i])
          list(title = paste(sprintf("%s = %s", others, unlist(g2[i, , drop = FALSE])), collapse = ", "),
               cells = grid$.cell[keep])
        })
      }
    ratio <- identical(what, "tau")
    blocks <- lapply(slices, function(sl) {
      r <- dance_traj_sat_pairwise(sf, what, adjust = adj, cells = sl$cells)
      if (!isTRUE(r$ok)) return(tags$div(style = "color:#8a5a12;font-size:12px", r$message))
      tb <- r$table
      hdr <- c("Pair", if (ratio) "Ratio" else "Estimate", "95% CI", "p", "p adj", "η²p")
      rows <- lapply(seq_len(nrow(tb)), function(i) {
        z <- tb[i, ]
        tags$tr(
          tags$td(style = "padding:3px 12px 3px 0",
                  sprintf(if (ratio) "%s / %s" else "%s vs %s", z$cell1, z$cell2)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  if (ratio) sprintf("%.3f", z$estimate) else sprintf("%+.3f", z$estimate)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  sprintf("[%.3f, %.3f]", z$lo, z$hi)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace", dance_fmt_p(z$p_raw)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;font-weight:600", dance_fmt_p(z$p_adj)),
          tags$td(style = "padding:3px 0;font-family:monospace;color:#777", dance_es_cell(z$eta2_partial, z$eta2_size)))
      })
      tagList(
        if (!is.null(sl$title)) tags$div(style = "font-weight:600;margin-top:10px;font-size:13px", sl$title),
        tags$table(style = "margin:4px 0",
          tags$thead(tags$tr(lapply(hdr, function(h)
            tags$th(style = "text-align:left;padding:2px 12px 2px 0;font-size:11px;color:#777;font-weight:500", h)))),
          tags$tbody(rows)))
    })
    u <- if (is.null(ff$dv_units) || !nzchar(ff$dv_units)) "response units" else ff$dv_units
    tagList(blocks, dance_help(paste(
      switch(what,
        A_sat = sprintf("Difference in the saturating rise A, in %s.", u),
        tau = "Ratio of the time constants; tested on the log scale, so a ratio of 1 is no difference.",
        init_slope = sprintf("Difference in the initial slope A/tau, in %s per hour (delta method).", u)),
      sprintf(paste("Wald t on %d df (participants minus between-participant cells), from the",
                    "per-cell nonlinear mixed model.%s"), sf$df,
              if (identical(adj, "none")) " NO multiplicity adjustment."
              else sprintf(" p adj is %s-adjusted within each table.", adj)),
      "η²p: approximate partial eta-squared from the Wald t and its df.", dance_es_rules_note("eta2"))))
  }

  # EVERY pairwise table of the fitted approach, as one data frame for the CSV
  # exports: each quantity the "Compare" menu offers, over the whole design,
  # with the multiplicity adjustment chosen on the tab (the family is the pairs
  # of one quantity, as on screen). The simple effects within a slice of the
  # design are not included; they are read on the tab.
  harmonic_pairwise_all <- function() {
    adj <- input$harmonic_traj_adjust %||% "holm"
    one <- function(r, what, approach) {
      if (!isTRUE(r$ok) || is.null(r$table) || !nrow(r$table)) return(NULL)
      tb <- r$table
      col <- function(nm) if (nm %in% names(tb)) tb[[nm]] else rep(NA, nrow(tb))
      data.frame(approach = approach, quantity = what, label = r$label %||% what,
                 unit = r$unit %||% "",
                 comparison = sprintf(if (isTRUE(r$ratio)) "%s / %s" else "%s vs %s",
                                      tb$cell1, tb$cell2),
                 n1 = col("n1"), n2 = col("n2"),
                 estimate = col("estimate"), ci_lo = col("lo"), ci_hi = col("hi"),
                 conf_level = r$conf %||% 0.95,
                 statistic = col("statistic"), df1 = col("df1"), df2 = col("df2"),
                 p = col("p_raw"), p_adjusted = col("p_adj"), adjustment = r$adjust %||% adj,
                 joint_test = col("joint"),
                 eta2_partial = col("eta2_partial"), eta2_ci_lo = col("eta2_lo"),
                 eta2_ci_hi = col("eta2_hi"), eta2_size = col("eta2_size"),
                 cohen_d = col("d"), d_ci_lo = col("d_lo"), d_ci_hi = col("d_hi"), d_size = col("d_size"),
                 method = if ("method" %in% names(tb)) tb$method else (r$method %||% ""),
                 stringsAsFactors = FALSE)
    }
    if (harmonic_is_mixed()) {
      ff <- harmonic_traj()
      if (!isTRUE(ff$ok)) return(NULL)
      dfm <- input$harmonic_df_method %||% "kr"
      ws <- harmonic_traj_whats(ff)
      rows <- lapply(ws, function(w) {
        r <- if (w %in% DANCE_TRAJ_SAT_PARS && isTRUE(ff$sat$ok)) dance_traj_sat_pairwise(ff$sat, w, adjust = adj)
             else harmonic_traj_ct(w, adj, dfm)
        if (w %in% DANCE_TRAJ_SAT_PARS) r$label <- dance_traj_sat_label(w, ff$dv_units)
        one(r, w, "mixed")
      })
    } else {
      ts <- harmonic_ts()
      if (is.null(ts) || !isTRUE(ts$ok) || ts$n_groups < 2) return(NULL)
      rows <- lapply(dance_ts_pair_whats(ts$mod), function(w)
        one(dance_ts_pairwise(ts$df, ts$mod, w, adjust = adj), w, "two-stage"))
    }
    out <- do.call(rbind, Filter(Negate(is.null), rows))
    if (is.null(out)) return(NULL)
    rownames(out) <- NULL
    out
  }
  harmonic_pairwise_csv <- function(file) {
    tab <- withProgress(message = "Computing every pairwise table...", value = 0.5,
                        harmonic_pairwise_all())
    if (is.null(tab))
      tab <- data.frame(message = "No pairwise comparisons: fit the cosinor with a grouping or design factor of at least two levels.")
    utils::write.csv(dance_public_frame(tab), file, row.names = FALSE, na = "")
  }
  output$download_harmonic_pairwise <- downloadHandler(
    filename = function() sprintf("cosinor_pairwise_%s.csv", Sys.Date()),
    content = harmonic_pairwise_csv)

  output$harmonic_traj_pairwise <- renderUI({
    if (!harmonic_is_mixed()) return(ts_pairwise())
    ff <- harmonic_traj(); req(isTRUE(ff$ok))
    what <- input$harmonic_traj_what %||% "intercept"
    adj  <- input$harmonic_traj_adjust %||% "holm"
    eff  <- input$harmonic_traj_effect %||% "_all_"
    dfm  <- input$harmonic_df_method %||% "kr"
    dts  <- ff$spec$design_terms
    if (identical(what, "amplitude")) what <- "amplitude1"
    if (identical(what, "phase")) what <- "phase1"
    if (!what %in% harmonic_traj_whats(ff)) what <- "intercept"
    if (what %in% DANCE_TRAJ_SAT_PARS && isTRUE(ff$sat$ok))
      return(harmonic_sat_pairwise_ui(ff, what, adj, eff))

    res <- if (identical(eff, "_all_") || !(eff %in% dts)) {
      list(list(title = NULL, r = harmonic_traj_ct(what, adj, dfm)))
    } else {
      # every combination of the OTHER factors is one slice
      others <- setdiff(dts, eff)
      lv <- lapply(others, function(f) levels(ff$spec$data[[f]]))
      names(lv) <- others
      grid <- expand.grid(lv, stringsAsFactors = FALSE)
      lapply(seq_len(nrow(grid)), function(i) {
        at <- as.list(grid[i, , drop = FALSE])
        list(title = paste(sprintf("%s = %s", names(at), unlist(at)), collapse = ", "),
             r = dance_traj_simple_effects(ff, eff, at = at, what = what, adjust = adj,
                                           df_method = dfm))
      })
    }

    blocks <- lapply(res, function(x) {
      r <- x$r
      if (!isTRUE(r$ok)) return(tags$div(style = "color:#8a5a12;font-size:12px", r$message))
      tb <- r$table
      # A JOINT row compares the cells on several components at once, so it has an
      # F and a p and NO single estimate. Printing a blank Estimate column beside
      # it would read as a missing number rather than an absent quantity, so the
      # header changes with the comparison.
      joint <- isTRUE(r$joint)
      has_es <- "eta2_partial" %in% names(tb)
      hdr <- c(if (joint) c("Pair", "Test", "", "p", "p adj")
               else c("Pair", "Estimate", "95% CI", "p", "p adj"), if (has_es) "η²p")
      rows <- lapply(seq_len(nrow(tb)), function(i) {
        z <- tb[i, ]
        tags$tr(
          tags$td(style = "padding:3px 12px 3px 0", sprintf("%s vs %s", z$cell1, z$cell2)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  if (joint) sprintf("F(%g, %.1f) = %.2f", z$df1, z$df2, z$statistic)
                  else sprintf("%+.3f", z$estimate)),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  if (joint) "" else if (isTRUE(z$defined)) sprintf("[%.3f, %.3f]", z$lo, z$hi) else "—"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace",
                  if (isTRUE(z$defined)) dance_fmt_p(z$p_raw) else "—"),
          tags$td(style = "padding:3px 12px 3px 0;font-family:monospace;font-weight:600",
                  if (isTRUE(z$defined)) dance_fmt_p(z$p_adj) else "undefined"),
          if (has_es) tags$td(style = "padding:3px 0;font-family:monospace;color:#777",
                              dance_es_cell(z$eta2_partial, z$eta2_size)))
      })
      tagList(
        if (!is.null(x$title)) tags$div(style = "font-weight:600;margin-top:10px;font-size:13px", x$title),
        tags$table(style = "margin:4px 0",
          tags$thead(tags$tr(lapply(hdr, function(h)
            tags$th(style = "text-align:left;padding:2px 12px 2px 0;font-size:11px;color:#777;font-weight:500", h)))),
          tags$tbody(rows)),
        tags$div(style = "font-size:11px;color:#777", r$unit),
        tags$div(style = "font-size:11px;color:#777",
                 if (has_es) paste("η²p: approximate partial eta-squared from each F and its mixed-model df.",
                                   dance_es_rules_note("eta2"))
                 else "No eta-squared for these z-tests (no denominator df); the estimate and its interval are the effect size."))
    })
    tagList(blocks, dance_help(
                             res[[1]]$r$note %||% ""))
  })

  
