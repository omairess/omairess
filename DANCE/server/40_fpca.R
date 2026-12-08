# ==========================================================================
# server/40_fpca.R
#
# PORTED VERBATIM by tools/port_fck.py — do not hand-edit the ranges
# below without updating that script's manifest.  Provenance:
#   WaPaa1_3.R lines 3018-4423  (group summary, fPCA/warping analysis + outputs)
#   WaPaa1_3.R lines 6229-6522  (warping / alignment / landmark plots)
# ==========================================================================
  # Group summary table
  output$group_summary <- renderDT({
    if(!is.null(values$group_labels)) {
      group_summary <- data.frame(
        Group = names(table(values$group_labels)),
        Count = as.numeric(table(values$group_labels)),
        Percentage = round(100 * as.numeric(table(values$group_labels)) / length(values$group_labels), 1)
      )
      datatable(group_summary, options = list(pageLength = 10, dom = 't'), rownames = FALSE)
    } else {
      return(NULL)
    }
  })
  
  # Group preview plot: every curve faint, each group's mean on top, on the
  # clock-time axis (server/11_import_views.R draws it). The plot that stood
  # here put the curves on a 0-1 axis and the means on clock hours, so the
  # means fell off the right edge.
  output$group_preview_plot <- renderPlot(dance_raw_overview_plot())

  # Run PCA analysis - FIXED with better error handling
  observeEvent(input$run_analysis, {
    cat("Running PCA analysis...\n")
    # a new PCA has new scores: the component ANOVA on the old ones no longer
    # describes them (its plot read the new scores with the old result)
    values$pca_anova <- NULL
    
    if(is.null(values$data)) {
      showNotification("No data loaded", type = "error", duration = 5)
      return()
    }
    
    tryCatch({
      data_to_use <- if(!is.null(values$smooth_data)) values$smooth_data else values$data
      
      n <- ncol(data_to_use)
      m <- nrow(data_to_use)
      
      n_components <- min(input$n_components, m-1, 10)
      # VARIMAX (fda::varmx.pca.fd) on request, through dance_fpca()
      pca_rotation <- if (identical(input$pca_rotation, "varimax")) "varimax" else "none"
      if (identical(pca_rotation, "varimax") && n_components < 2)
        showNotification("A rotation needs at least two components; the single component is not rotated.",
                         type = "warning", duration = 8)
      time_grid <- seq(0, 1, length.out = n)
      
      if(is.null(values$fd_obj)) {
        # MERGED APP: one rule for this, in DANCE/server/04_helpers_fd.R. No
        # smoothing is invented here; an interpolating basis is used and the
        # user is told. (WaPaa silently smoothed onto min(20, n-2) bases.)
        if(!dance_ensure_fd_obj(values)) return()
        cat("Created fd_obj: the data points joined by straight lines (no smoothing)\n")
      }
      
      if(input$pca_type == "fpca") {
        # Regular functional PCA
        cat("Running standard functional PCA...\n")
        values$pca_results <- dance_fpca(values$fd_obj, n_components, pca_rotation)
        values$warping_results <- NULL
        showNotification("Functional PCA completed!", type = "message", duration = 5)
        
      } else if(input$pca_type == "twpca") {
        # Time-warped PCA with proper error handling
        cat("Running time-warped PCA...\n")
        showNotification("Running time-warped PCA...", type = "message", duration = 2)
        
        # Get warping method settings
        warping_method <- if(!is.null(input$warping_method)) input$warping_method else "linear_shift"
        
        cat("Using warping method:", warping_method, "\n")
        
        # Perform warping based on method
        warp_fd <- NULL
        
        if(warping_method == "linear_shift") {
          periodic <- if(!is.null(input$periodic_shift)) input$periodic_shift else FALSE
          allow_dilation <- if(!is.null(input$allow_dilation)) input$allow_dilation else FALSE
          dilation_range <- if(!is.null(input$dilation_range)) input$dilation_range else c(0.95, 1.05)
          reference <- if(!is.null(input$shift_reference)) input$shift_reference else "mean"
          
          warp_fd <- linear_shift_alignment(values$fd_obj,
                                            periodic = periodic,
                                            allow_dilation = allow_dilation,
                                            dilation_range = dilation_range,
                                            reference = reference,
                                            time_points = time_grid)
          
        } else if(warping_method == "parametric") {
          family <- if(!is.null(input$parametric_family)) input$parametric_family else "power"
          param_range <- if(!is.null(input$param_range)) input$param_range else c(0.5, 2)
          symmetric <- if(!is.null(input$symmetric_warp)) input$symmetric_warp else FALSE
          
          warp_fd <- parametric_alignment(values$fd_obj, 
                                          family = family,
                                          param_range = param_range,
                                          symmetric = symmetric,
                                          time_points = time_grid)
          
        } else if(warping_method == "landmark") {
          landmarks <- c(0.25, 0.5, 0.75)  # Default landmarks
          # P11.2: the kernel is pure, so the landmarks it should use are passed
          # in rather than read from `values` inside it, and it RETURNS its
          # rejection message rather than raising a notification itself.
          warp_fd <- landmark_alignment_simple(values$fd_obj, landmarks, time_grid,
                                               landmark_points = values$landmark_points)
          if (!is.null(warp_fd$rejection_warning))
            showNotification(warp_fd$rejection_warning, type = "warning", duration = 15)
        }
        
        # Check if warping was successful
        # P19.17: a registration that fell back to the identity is a failure,
        # not a result. Say so, and do not present an unregistered PCA as a
        # time-warped one.
        if(!is.null(warp_fd) && isTRUE(warp_fd$failed)) {
          showNotification(
            paste0("The registration failed and NO curve was warped (",
                   warp_fd$error_message %||% "unknown error",
                   "). No time-warped PCA was produced; run the standard functional PCA, ",
                   "or change the registration settings."),
            type = "error", duration = 20)
          values$warping_results <- NULL
          values$pca_results <- NULL
          return()
        }

        if(is.null(warp_fd)) {
          cat("Warping failed, using default alignment\n")
          warp_fd <- linear_shift_alignment(values$fd_obj,
                                            periodic = FALSE,
                                            allow_dilation = FALSE,
                                            reference = "mean",
                                            time_points = time_grid)
        }

        # Calculate warping fit statistics
        if(!is.null(warp_fd$registered_curves) && !is.null(warp_fd$warp_functions)) {
          cat("Calculating warping fit statistics...\n")
          original_curves <- eval.fd(time_grid, values$fd_obj)
          # P5.4: the statistics need the geometry. A translation and an
          # endpoint-preserving reparameterisation do not share a phase metric.
          warp_fd$fit_statistics <- calculate_warping_fit_statistics(
            original_curves = original_curves,
            registered_curves = warp_fd$registered_curves,
            warp_functions = warp_fd$warp_functions,
            time_points = time_grid,
            method = warp_fd$method,
            shifts = warp_fd$shifts,
            periodic = identical(warp_fd$boundary, "periodic wrap")
          )
          if(!is.null(warp_fd$fit_statistics)) {
            cat("Warping fit statistics calculated successfully\n")
            cat("  Mean R²:", sprintf("%.4f", warp_fd$fit_statistics$summary$mean_r_squared), "\n")
            cat("  Mean RMSE:", sprintf("%.4f", warp_fd$fit_statistics$summary$mean_rmse), "\n")
            cat("  Between-curve dispersion reduced by:",
                sprintf("%.2f%%", warp_fd$fit_statistics$summary$dispersion_reduction * 100), "\n")
          }
        }

        # Store warping results
        values$warping_results <- warp_fd
        
        # Run PCA on warped curves with error checking
        if(!is.null(warp_fd$regfd)) {
          cat("Running PCA on warped fd object\n")
          values$pca_results <- dance_fpca(warp_fd$regfd, n_components, pca_rotation)
        } else if(!is.null(warp_fd$registered_curves) && ncol(warp_fd$registered_curves) > 0) {
          cat("Creating fd from registered curves\n")
          # back onto the curves' own basis: straight lines through the
          # registered values when nothing was smoothed (it used to be its own
          # min(20, n - 2, max(4, n / 3)) cubic B-splines -- 6 on 18 points --
          # a smoothing step nobody asked for)
          reg_fd <- dance_refd(warp_fd$registered_curves, time_grid, values$fd_obj$basis)
          values$pca_results <- dance_fpca(reg_fd, n_components, pca_rotation)
        } else {
          cat("Warning: No valid warped data, using original fd_obj\n")
          values$pca_results <- dance_fpca(values$fd_obj, n_components, pca_rotation)
        }
        
        showNotification("Time-warped PCA completed!", type = "message", duration = 5)
      }
      
      # Verify PCA results
      if(!is.null(values$pca_results)) {
        cat("PCA complete - PC1 variance:", 
            round(values$pca_results$varprop[1]*100, 2), "%\n")
      }
      
    }, error = function(e) {
      cat("Error in PCA:", e$message, "\n")
      showNotification(paste("Analysis error:", e$message), type = "error", duration = 10)
      values$pca_results <- NULL
    })
  })
  
  # AUDIT: the "Components to show" slider on the effect-of-scores plot went to
  # 10 regardless of how many components the PCA had actually retained, so
  # asking for 6 silently drew 3 and the title read "3 of 3". A display control
  # must not promise more than the analysis produced: the slider's ceiling now
  # follows nharm, and the plot says so when the two disagree.
  observeEvent(values$pca_results, {
    pr <- values$pca_results
    if(is.null(pr) || is.null(pr$scores)) return()
    # P6.3: length() of an fd object is 3, always. Use the coefficient columns.
    n_avail <- min(ncol(pr$scores), length(pr$values), dance_n_harmonics(pr))
    if(!is.finite(n_avail) || n_avail < 1) return()
    cur <- suppressWarnings(as.integer(isolate(input$effect_n_comp) %||% 3))
    if(!is.finite(cur) || cur < 1) cur <- 3
    # P6.4: updating only `max` leaves the client recomputing its tick
    # positions from the OLD range, which is why the slider drew ~19 ticks
    # labelled 1,1,1,2,2,2,2,3,3,3 on a 1-to-3 range. Send the whole
    # specification -- min, max, step -- so the widget is rebuilt consistently.
    updateSliderInput(session, "effect_n_comp",
                      min = 1, max = max(1L, n_avail), step = 1,
                      value = min(cur, n_avail))
  }, ignoreNULL = TRUE)

  # PCA status output - FIXED
  output$pca_status <- renderText({
    if(is.null(values$pca_results)) {
      "No PCA results available. Run analysis first."
    } else {
      tryCatch({
        pca_res <- values$pca_results
        n_comp <- if(!is.null(pca_res$scores)) ncol(pca_res$scores) else 0
        analysis_type <- if(!is.null(values$warping_results)) "Time-warped PCA" else "Standard PCA"
        paste(analysis_type, "complete:", n_comp, "components extracted")
      }, error = function(e) {
        "PCA results available but incomplete"
      })
    }
  })
  
  # PCA summary
  output$pca_summary <- renderPrint({
    if(is.null(values$pca_results)) {
      cat("Run PCA analysis first\n")
    } else {
      tryCatch({
        pca_res <- values$pca_results
        
        cat("PCA Results Summary:\n")
        cat("-------------------\n")
        
        if(!is.null(pca_res$scores)) {
          cat("Number of components:", ncol(pca_res$scores), "\n")
          cat("Number of subjects:", nrow(pca_res$scores), "\n")
        }
        
        if(!is.null(pca_res$varprop)) {
          # P6.3: this printed `1:min(3, length(varprop))` -- a hard-coded three,
          # so a user who asked for five components was shown three and told
          # nothing. Show every component the PCA retained, with the running
          # total, which is what you need to decide how many to keep.
          nk <- min(dance_n_harmonics(pca_res), length(pca_res$varprop))
          if (nk < 1) nk <- length(pca_res$varprop)
          rot <- identical(pca_res$rotation, "varimax")
          if (rot)
            cat("Rotation: VARIMAX (fda::varmx.pca.fd). The rotated components are not ordered by\n",
                "variance and depend on how many were retained; the set explains the same total.\n", sep = "")
          cat("Variance explained", if (rot) " (rotated components; unrotated in brackets)", ":\n", sep = "")
          cs <- 0
          for(i in seq_len(nk)) {
            cs <- cs + pca_res$varprop[i]
            cat(sprintf("  %s%d: %6.2f%%   (cumulative %6.2f%%)%s\n",
                        if (rot) "RC" else "PC", i, pca_res$varprop[i] * 100, cs * 100,
                        if (rot) sprintf("   [PC%d: %.2f%%]", i, 100 * pca_res$varprop_unrotated[i]) else ""))
          }
          cat(sprintf("  ---\n  %d component%s retained, %.2f%% of the total variance.\n",
                      nk, if (nk == 1) "" else "s", cs * 100))
        }
        
        if(!is.null(values$warping_results)) {
          cat("\nWarping method:", values$warping_results$method, "\n")
          if(!is.null(values$warping_results$shifts)) {
            cat("Mean shift:", round(mean(abs(values$warping_results$shifts)), 4), "\n")
          }
        }
      }, error = function(e) {
        cat("Error displaying summary:", e$message, "\n")
      })
    }
  })
  
  # Component loadings plot - FIXED
  output$loadings_plot <- renderPlotly({
    if(is.null(values$pca_results)) {
      return(plot_ly(type = 'scatter', mode = 'lines') %>% 
               layout(title = "Run PCA analysis first"))
    }
    
    tryCatch({
      pca_res <- values$pca_results
      
      # Check validity
      if(is.null(pca_res$meanfd) || is.null(pca_res$harmonics)) {
        return(plot_ly(type = 'scatter', mode = 'lines') %>% 
                 layout(title = "Invalid PCA results"))
      }
      
      time_points <- seq(0, 1, length.out = 100)
      mean_vals <- eval.fd(time_points, pca_res$meanfd)
      
      p <- plot_ly(type = 'scatter', mode = 'lines') %>%
        add_trace(x = time_points, 
                  y = as.vector(mean_vals),
                  type = 'scatter',
                  mode = 'lines',
                  name = "Mean", 
                  line = list(color = 'black', width = 2))
      
      colors <- dance_component_colors(max(1, min(ncol(pca_res$scores), dance_n_harmonics(pca_res))))
      # P6.3: was min(ncol(scores), 5, length(harmonics)) -- the last term is
      # always 3, so this plot never drew more than three components, and the
      # hard 5 capped it again for anyone who asked for more.
      n_comp <- min(ncol(pca_res$scores), dance_n_harmonics(pca_res))
      
      for(i in 1:n_comp) {
        if(i <= dance_n_harmonics(pca_res)) {
          loading_vals <- eval.fd(time_points, pca_res$harmonics[i])
          p <- p %>% add_trace(x = time_points,
                               y = as.vector(loading_vals),
                               type = 'scatter',
                               mode = 'lines',
                               name = paste(if (identical(pca_res$rotation, "varimax")) "RC" else "PC", i),
                               line = list(color = colors[i], width = 2))
        }
      }
      
      # A centred title with plotly's default top margin lands on the topmost
      # trace. Reserve the space rather than shrinking the title.
      p <- p %>% layout(title = list(text = paste0("Principal component loadings",
                                                        if (identical(pca_res$rotation, "varimax")) " (VARIMAX-rotated)" else ""),
                                     x = 0.5, xanchor = "center"),
                        yaxis = list(title = "Loading"),
                        margin = list(t = 60))

      p <- format_plotly_time_axis(p, time_points, tick_step_hours = as.numeric(input$tick_freq_results))
      p
      
    }, error = function(e) {
      cat("Loadings plot error:", e$message, "\n")
      plot_ly(type = 'scatter', mode = 'lines') %>% 
        layout(title = paste("Error:", e$message))
    })
  })
  
  # Variance explained plot - FIXED
  output$variance_plot <- renderPlotly({
    if(is.null(values$pca_results)) {
      return(plot_ly(type = 'scatter', mode = 'lines') %>% 
               layout(title = "Run PCA analysis first"))
    }
    
    tryCatch({
      pca_res <- values$pca_results
      
      if(is.null(pca_res$varprop) || is.null(pca_res$scores)) {
        return(plot_ly(type = 'scatter', mode = 'lines') %>% 
                 layout(title = "Invalid PCA results"))
      }
      
      n_show <- min(length(pca_res$varprop), ncol(pca_res$scores))
      
      if(n_show == 0) {
        return(plot_ly(type = 'scatter', mode = 'lines') %>% 
                 layout(title = "No components available"))
      }
      
      var_prop <- pca_res$varprop[1:n_show]
      cum_var <- cumsum(var_prop)
      
      p <- plot_ly() %>%
        add_trace(x = 1:n_show,
                  y = var_prop * 100,
                  type = 'bar',
                  name = 'Individual',
                  marker = list(color = 'lightblue'))
      
      p <- p %>%
        add_trace(x = 1:n_show,
                  y = cum_var * 100,
                  type = 'scatter',
                  mode = 'lines+markers',
                  name = 'Cumulative',
                  yaxis = 'y2',
                  line = list(color = DANCE_EMPHASIS),
                  marker = list(color = DANCE_EMPHASIS))
      
      p %>% layout(title = list(text = paste0("Variance explained",
                                             if (identical(pca_res$rotation, "varimax"))
                                               " (VARIMAX-rotated: not ordered by variance)" else ""),
                               x = 0.5, xanchor = "center"),
                   margin = list(t = 60),
                   xaxis = list(title = "Component", dtick = 1),
                   yaxis = list(title = "Variance Explained (%)"),
                   yaxis2 = list(title = "Cumulative Variance (%)",
                                 overlaying = 'y',
                                 side = 'right'))
      
    }, error = function(e) {
      cat("Variance plot error:", e$message, "\n")
      plot_ly(type = 'scatter', mode = 'lines') %>% 
        layout(title = paste("Error:", e$message))
    })
  })
  
  # Component scores plot - FIXED
  output$scores_plot <- renderPlotly({
    if(is.null(values$pca_results)) {
      return(plot_ly(type = 'scatter', mode = 'lines') %>% 
               layout(title = "Run PCA analysis first"))
    }
    
    tryCatch({
      pca_res <- values$pca_results
      
      # Check if PCA results are valid
      if(is.null(pca_res$meanfd) || is.null(pca_res$harmonics) || is.null(pca_res$values)) {
        return(plot_ly(type = 'scatter', mode = 'lines') %>% 
                 layout(title = "Invalid PCA results"))
      }
      
      time_points <- seq(0, 1, length.out = 100)
      mean_vals <- eval.fd(time_points, pca_res$meanfd)
      
      effect_mult <- if(!is.null(input$effect_size)) input$effect_size else 1
      
      p <- plot_ly(type = 'scatter', mode = 'lines') %>%
        add_trace(x = time_points, 
                  y = as.vector(mean_vals),
                  type = 'scatter',
                  mode = 'lines',
                  name = "Mean", 
                  line = list(color = 'black', width = 3))
      
      # AUDIT: capped at three components with a red/blue/green palette. The cap
      # is now the user's (up to whatever the PCA retained) and the palette is
      # the app's shared one, so a component is the same colour here as in the
      # component-ANOVA figure. Past five, dash carries identity alongside hue --
      # see server/02b_helpers_palette.R.
      n_avail <- min(ncol(pca_res$scores), length(pca_res$values), dance_n_harmonics(pca_res))
      n_req <- suppressWarnings(as.integer(input$effect_n_comp %||% 3))
      if(!is.finite(n_req) || n_req < 1) n_req <- 3
      n_show <- min(n_req, n_avail)
      # solid/dash already carries the SIGN of the deviation (+2SD vs -2SD), so
      # it is not available to carry component identity as well. Hue is the only
      # channel left, and the validated ramp has five all-pairs-separable slots:
      # past that the note under the plot says so rather than pretending eight
      # components are distinguishable.
      colors <- dance_group_ramp(max(n_show, 1))
      
      for(i in 1:n_show) {
        if(i <= dance_n_harmonics(pca_res)) {
          loading_vals <- eval.fd(time_points, pca_res$harmonics[i])
          
          # Plus 2 SD
          plus_2sd <- as.vector(mean_vals + effect_mult * 2 * sqrt(pca_res$values[i]) * loading_vals)
          p <- p %>% add_trace(
            x = time_points,
            y = plus_2sd,
            type = 'scatter',
            mode = 'lines',
            name = paste(if (identical(pca_res$rotation, "varimax")) "RC" else "PC", i, "+2SD"),
            legendgroup = paste0("PC", i),
            line = list(color = colors[i], dash = 'solid')
          )
          
          # Minus 2 SD
          minus_2sd <- as.vector(mean_vals - effect_mult * 2 * sqrt(pca_res$values[i]) * loading_vals)
          p <- p %>% add_trace(
            x = time_points,
            y = minus_2sd,
            type = 'scatter',
            mode = 'lines',
            name = paste(if (identical(pca_res$rotation, "varimax")) "RC" else "PC", i, "-2SD"),
            legendgroup = paste0("PC", i),
            line = list(color = colors[i], dash = 'dash')
          )
        }
      }
      
      # If the request exceeds what the PCA retained, name the remedy on the
      # figure rather than silently drawing fewer curves than were asked for.
      short_note <- if(n_req > n_avail)
        sprintf("<br><sub>Only %d component%s extracted \u2014 raise \"Number of components to extract\" in PCA Settings and re-run to see more</sub>",
                n_avail, if(n_avail == 1) " was" else "s were") else ""
      p <- p %>% layout(
        title = list(text = paste0(sprintf("Effect of component scores (%d of %d component%s shown)",
                                           n_show, n_avail, if(n_avail == 1) "" else "s"),
                                   short_note),
                     x = 0.5, xanchor = "center"),
        yaxis = list(title = "Value"),
        legend = list(orientation = "h", y = -0.18),
        margin = list(t = if(nzchar(short_note)) 84 else 60))
      p <- format_plotly_time_axis(p, time_points, tick_step_hours = as.numeric(input$tick_freq_results))
      p
      
    }, error = function(e) {
      cat("Scores plot error:", e$message, "\n")
      plot_ly(type = 'scatter', mode = 'lines') %>% 
        layout(title = paste("Error:", e$message))
    })
  })
  
  # Component scores table - FIXED
  output$scores_table <- renderDT({
    if(is.null(values$pca_results)) {
      return(NULL)
    }
    
    tryCatch({
      pca_res <- values$pca_results
      
      if(is.null(pca_res$scores)) {
        return(datatable(data.frame(Message = "No scores available"),
                         options = list(dom = 't'),
                         rownames = FALSE))
      }
      
      scores_df <- data.frame(
        Subject = 1:nrow(pca_res$scores)
      )
      
      # Add group information if available
      if(!is.null(values$group_labels) && length(values$group_labels) == nrow(pca_res$scores)) {
        scores_df$Group <- values$group_labels
      }
      
      n_comp <- ncol(pca_res$scores)
      for(i in 1:n_comp) {
        scores_df[paste0(if (identical(pca_res$rotation, "varimax")) "RC" else "PC", i)] <- round(pca_res$scores[,i], 3)
      }
      
      datatable(scores_df, 
                options = list(pageLength = 10, scrollX = TRUE),
                rownames = FALSE)
      
    }, error = function(e) {
      cat("Scores table error:", e$message, "\n")
      datatable(data.frame(Error = "Unable to display scores"),
                options = list(dom = 't'),
                rownames = FALSE)
    })
  })
  
  # Warping scores table
  output$warping_scores <- renderDT({
    if(is.null(values$warping_results)) {
      return(NULL)
    }
    
    tryCatch({
      warp_results <- values$warping_results
      n_subjects <- ncol(values$fd_obj$coefs)
      
      # AUDIT (P9.1): this block had its own copy of "how much was this curve
      # warped", and P8.2 corrected the other two copies without it. Every
      # linear-shift result carries warp_functions, so its first branch always
      # won and this table went on showing the wrapped-shift artefact -- a
      # PERIODIC ZERO SHIFT displayed as 0.1 of the domain. (Its alpha branch
      # was wrong too: since P4.1 only the power family has its identity at
      # alpha = 1.) One definition now, in server/04_helpers_fd.R.
      warp_amplitude <- dance_warp_amplitude(warp_results)
      if (is.null(warp_amplitude)) warp_amplitude <- rep(0, n_subjects)
      if (length(warp_amplitude) != n_subjects)
        warp_amplitude <- rep(warp_amplitude, length.out = n_subjects)
      
      warping_df <- data.frame(
        Subject = 1:n_subjects,
        Warping_Amplitude = round(warp_amplitude, 4),
        Method = warp_results$method
      )

      # Add fit statistics if available
      if(!is.null(warp_results$fit_statistics) && !is.null(warp_results$fit_statistics$per_subject)) {
        fit_stats <- warp_results$fit_statistics$per_subject
        warping_df$R_squared <- fit_stats$R_squared
        warping_df$RMSE <- fit_stats$RMSE
        warping_df$Correlation <- fit_stats$Correlation
      }

      # Add group information if available
      if(!is.null(values$group_labels)) {
        warping_df$Group <- values$group_labels
      }

      datatable(warping_df,
                options = list(pageLength = 10, scrollX = TRUE),
                rownames = FALSE) %>%
        formatStyle("Warping_Amplitude",
                    backgroundColor = styleInterval(c(0.01, 0.05, 0.1),
                                                    c("white", "#ffffcc", "#ffcccc", "#ff9999"))) %>%
        formatStyle("R_squared",
                    backgroundColor = styleInterval(c(0.5, 0.7, 0.9),
                                                    c("#ffcccc", "#ffffcc", "#ccffcc", "#99ff99"))) %>%
        formatStyle("RMSE",
                    backgroundColor = styleInterval(c(0.05, 0.1, 0.2),
                                                    c("#99ff99", "#ccffcc", "#ffffcc", "#ffcccc")))
      
    }, error = function(e) {
      cat("Warping scores table error:", e$message, "\n")
      datatable(data.frame(Message = "No warping scores available"),
                options = list(dom = 't'),
                rownames = FALSE)
    })
  })

  # ============================================================================
  # HOW MUCH WARPING, AND IS IT NEEDED (server/05b_helpers_warpstats.R)
  # ============================================================================
  # the warping domain [0, 1] stands for the time axis of the data
  warp_axis <- function() {
    ax <- dance_smoothing_axis(input, values)
    list(t = ax$t_full, span = diff(ax$t_rng),
         unit = if (isTRUE(ax$using_real_time)) "h" else "time steps")
  }
  warp_ids <- function(n) {
    ids <- values$subject_ids %||% rownames(values$data)
    if (length(ids) != n) ids <- sprintf("S%03d", seq_len(n))
    as.character(ids)
  }

  observeEvent(input$run_shift_model, {
    req(values$data)
    ax <- warp_axis()
    withProgress(message = "Fitting the shift model...", value = 0.5, {
      values$shift_model <- tryCatch(
        dance_shift_model(values$data, ax$t, df = input$shift_model_df %||% 6,
                          ids = warp_ids(nrow(values$data))),
        error = function(e) list(ok = FALSE, message = conditionMessage(e)))
      values$shift_model$unit <- ax$unit
    })
  })

  output$shift_model_text <- renderText({
    sm <- values$shift_model
    if (is.null(sm)) return("Not fitted yet.")
    dance_shift_model_text(sm, sm$unit %||% "h")
  })

  output$shift_model_table <- renderDT({
    sm <- values$shift_model
    if (!isTRUE(sm$ok)) return(NULL)
    tb <- sm$shifts
    names(tb) <- c("Participant", sprintf("Predicted shift (%s, positive = later)", sm$unit %||% "h"))
    if (!is.null(values$group_labels) && length(values$group_labels) == nrow(values$data))
      tb$Group <- as.character(values$group_labels)[match(tb$Participant, warp_ids(nrow(values$data)))]
    datatable(tb, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE)) %>%
      formatRound(2, 2)
  })

  output$warp_amp_phase <- renderText({
    w <- values$warping_results
    if (is.null(w) || is.null(values$fd_obj)) return("Run time-warped PCA first.")
    dance_amp_phase_text(dance_amp_phase(values$fd_obj, w))
  })

  warp_params <- reactive({
    w <- values$warping_results
    req(w, values$fd_obj)
    ax <- warp_axis()
    dance_warp_estimates(w, warp_ids(ncol(values$fd_obj$coefs)), span = ax$span, unit = ax$unit)
  })

  output$warp_params_table <- renderDT({
    wp <- warp_params()
    tb <- wp
    names(tb)[names(tb) == "participant"] <- "Participant"
    names(tb)[names(tb) == "estimate"] <- attr(wp, "label")
    names(tb)[names(tb) == "mean_displacement"] <- "Mean displacement of the time axis"
    if (!is.null(values$group_labels) && length(values$group_labels) == nrow(tb))
      tb$Group <- as.character(values$group_labels)
    datatable(tb, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE)) %>%
      formatRound(which(vapply(tb, is.numeric, logical(1))), 3)
  })

  output$warp_group_test <- renderText({
    wp <- warp_params()
    g <- values$group_labels
    if (is.null(g) || length(g) != nrow(wp)) return("No groups to compare.")
    gt <- dance_warp_group_test(wp$estimate, g, circular = isTRUE(attr(wp, "circular")),
                                cycle = attr(wp, "span"))
    if (!isTRUE(gt$ok)) return(gt$message)
    paste0(
      "Per group -- ", attr(wp, "label"), ":\n",
      paste(sprintf("  %-14s n = %-3d mean %8.3f  SD %7.3f  median %8.3f",
                    gt$groups$group, gt$groups$n, gt$groups$mean, gt$groups$sd, gt$groups$median),
            collapse = "\n"), "\n\n",
      paste(sprintf("  %-28s statistic %7.3f  df %-9s p %s%s", gt$tests$test, gt$tests$statistic,
                    gt$tests$df, ifelse(gt$tests$p < 0.001, "< .001", sprintf("= %.3f", gt$tests$p)),
                    vapply(seq_len(nrow(gt$tests)), function(i) {
                      z <- gt$tests[i, ]
                      if (is.finite(z$es)) paste0("\n    ", dance_es_text(z$es, z$es_lo, z$es_hi, z$es_type, z$es_size)) else ""
                    }, "")),
            collapse = "\n"),
      if (isTRUE(gt$circular)) "\n\n  Shifts on the cycle are angles: compared as circular means. No effect size: there is no established analogue of eta-squared for a circular test."
      else paste0("\n\n  Welch's ANOVA does not assume equal variances; Kruskal-Wallis compares ranks.\n  ",
                  dance_es_rules_note(c("eta2", "epsilon2"))),
      if (isTRUE(values$warping_results$method == "linear_shift"))
        "\n  These are the registration's estimates, so they carry its resolution (one grid step)." else "")
  })

  # ============================================================================
  # WARPING FIT STATISTICS OUTPUTS
  # ============================================================================

  # Summary statistics output (averaged over subjects)
  output$warping_fit_summary <- renderText({
    if(is.null(values$warping_results) || is.null(values$warping_results$fit_statistics)) {
      return("Run time-warped PCA to see fit statistics.")
    }

    tryCatch({
      stats <- values$warping_results$fit_statistics$summary
      n_valid <- values$warping_results$fit_statistics$n_valid
      n_total <- values$warping_results$fit_statistics$n_subjects

      paste0(
        "Subjects analyzed: ", n_valid, "/", n_total, "\n\n",
        "R² (warped vs original, functional):\n",
        "  Mean: ", sprintf("%.4f", stats$mean_r_squared),
        " (SD: ", sprintf("%.4f", stats$sd_r_squared), ")\n",
        "  [1 - ∫(f-g)²dt / ∫(f-f̄)²dt]\n\n",
        "RMSE (warped vs original):\n",
        "  Mean: ", sprintf("%.4f", stats$mean_rmse),
        " (SD: ", sprintf("%.4f", stats$sd_rmse), ")\n\n",
        "Correlation (orig vs warped):\n",
        "  Mean: ", sprintf("%.4f", stats$mean_correlation),
        " (SD: ", sprintf("%.4f", stats$sd_correlation), ")\n\n",
        "MAE (warped vs original):\n",
        "  Mean: ", sprintf("%.4f", stats$mean_mae),
        " (SD: ", sprintf("%.4f", stats$sd_mae), ")\n\n",
        "Warping Amplitude:\n",
        "  Mean: ", sprintf("%.4f", stats$mean_warp_amplitude),
        " (SD: ", sprintf("%.4f", stats$sd_warp_amplitude), ")"
      )
    }, error = function(e) {
      paste("Error displaying fit statistics:", e$message)
    })
  })

  # P8.5: pre/post registration dispersion (NOT a variance decomposition -- see P5.3)
  output$warping_variance_decomposition <- renderText({
    if(is.null(values$warping_results) || is.null(values$warping_results$fit_statistics)) {
      return("Run time-warped PCA to see the pre/post registration dispersion.")
    }

    tryCatch({
      stats <- values$warping_results$fit_statistics$summary

      # AUDIT (P5.3): this panel was headed "EFDA Variance Decomposition" and
      # split the total into "amplitude" and "phase" percentages. The three
      # quantities were computed independently and do not sum, nothing here
      # establishes orthogonality, and naming a published methodology asserted
      # a property that had never been demonstrated. What the numbers actually
      # are: between-curve dispersion before and after registration, and a
      # separate descriptive measure of how far the template moves under each
      # subject's warp. Reported as that, with the ratio named for what it is.
      pre  <- stats$total_dispersion_pre
      post <- stats$total_dispersion_post
      g    <- stats$dispersion_reduction

      paste0(
        "Pre/post registration dispersion:\n",
        "=================================\n\n",
        "  V_pre  = sum_i integral (x_i(t) - xbar(t))^2 dt        : ",
        sprintf("%.4f", pre), "\n",
        "  V_post = sum_i integral (x_i(h_i(t)) - xbar_R(t))^2 dt : ",
        sprintf("%.4f", post),
        if (is.finite(pre) && pre > 0)
          paste0("  (", sprintf("%.1f%%", 100 * post / pre), " of V_pre)") else "",
        "\n\n",
        "  G = 1 - V_post / V_pre : ",
        if (is.null(g) || is.na(g)) "NA" else sprintf("%+.1f%%", 100 * g), "\n\n",
        "G is the relative reduction in between-curve dispersion after\n",
        "registration. A negative G means registration made the curves MORE\n",
        "dispersed than they were.\n\n",
        "THIS IS NOT AN AMPLITUDE/PHASE VARIANCE DECOMPOSITION. V_pre and\n",
        "V_post are two dispersions of the same curves, before and after; they\n",
        "are not orthogonal components of a total and they do not sum to one.\n",
        "Do not report G as 'variance explained by phase'.\n\n",
        "Template deformation (descriptive, not a component):\n",
        "  sum_i integral (xbar_R(h_i(t)) - xbar_R(t))^2 dt : ",
        sprintf("%.4f", stats$total_template_deformation), "\n",
        "  How far each subject's warp moves the registered template. Large\n",
        "  values mean the warps are doing a lot; they do not add to V_post.\n"
      )

    }, error = function(e) {
      paste("Error displaying variance decomposition:", e$message)
    })
  })

  # P8.5: registration summary. There is no AIC or BIC here -- see P5.2.
  output$warping_model_criteria <- renderText({
    if(is.null(values$warping_results) || is.null(values$warping_results$fit_statistics)) {
      return("Run time-warped PCA to see model criteria.")
    }

    tryCatch({
      stats <- values$warping_results$fit_statistics$summary
      method <- values$warping_results$method

      # P5.2: this panel used to print AIC, BIC, a log-likelihood and a
      # parameter count, and told the user to pick a warping method by
      # comparing them. None of those quantities existed. What can honestly be
      # reported is how much between-curve dispersion the registration removed,
      # and how far it moved the time axis to do it.
      g   <- stats$dispersion_reduction
      geo <- stats$geometry
      paste0(
        "Warping Method: ", method,
        if (!is.null(stats$periodic) && isTRUE(stats$periodic)) "  (periodic)" else "", "\n\n",
        "Between-curve dispersion\n",
        "========================\n",
        "  V_pre  = sum_i integral (x_i - xbar)^2 dt      : ",
        sprintf("%.4g", stats$total_dispersion_pre), "\n",
        "  V_post = sum_i integral (x_i(h_i) - xbar_R)^2 dt: ",
        sprintf("%.4g", stats$total_dispersion_post), "\n",
        "  Relative reduction G = 1 - V_post/V_pre        : ",
        if (is.na(g)) "NA" else sprintf("%+.1f%%", 100 * g), "\n\n",
        "G is the proportion of between-curve dispersion removed by\n",
        "registration. It is NOT an amplitude/phase variance decomposition:\n",
        "nothing here establishes that the two are additive or orthogonal.\n",
        "A NEGATIVE G means registration made the curves MORE dispersed.\n\n",
        # P5.12: the amplitude-leakage signature. Least-squares registration on
        # a sharply peaked curve can absorb AMPLITUDE differences with a tiny
        # time shift -- near a peak, a 1% move in time changes the value a lot.
        # Measured on curves that differ ONLY in amplitude, with the logistic
        # family: G = 27.8% from warps averaging 0.0017 of the domain, with the
        # peak heights unchanged. A deviation-from-identity penalty does not
        # help (the offending warps are already near-identity), so the honest
        # response is to make the signature visible rather than to add a knob
        # that does not work.
        if (is.finite(g) && g > 0.15 &&
            is.finite(stats$mean_phase_displacement) &&
            stats$mean_phase_displacement < 0.02) {
          paste0(
            "WARNING -- possible amplitude leakage.\n",
            "  G is ", sprintf("%.0f%%", 100 * g), " but the warps move time by only ",
            sprintf("%.4f", stats$mean_phase_displacement), " of the domain\n",
            "  on average. A large dispersion reduction from a near-identity warp\n",
            "  usually means the criterion is absorbing AMPLITUDE differences, not\n",
            "  aligning phase -- near a peak, a small time move changes the value a\n",
            "  lot. Check the registered curves against the originals before\n",
            "  reporting G as evidence of phase variation.\n\n")
        } else "",
        "Time-axis displacement\n",
        "======================\n",
        if (identical(geo, "shift")) {
          paste0("  Mean |shift| (",
                 if (isTRUE(stats$periodic)) "circular" else "translation",
                 ", fraction of domain): ",
                 sprintf("%.4f", stats$mean_phase_displacement), "\n",
                 "  Fisher-Rao phase distance is not defined for a translation\n",
                 "  and is reported as NA (see P5.4).\n")
        } else {
          paste0("  RMS |h(t) - t|                 : ",
                 sprintf("%.4f", stats$mean_phase_displacement), "\n",
                 "  Fisher-Rao phase distance (mean): ",
                 sprintf("%.4f", stats$mean_elastic_phase_dist),
                 "  on ", stats$n_elastic_phase_valid, " of ",
                 length(values$warping_results$fit_statistics$per_subject$Subject),
                 " curves\n",
                 if (isTRUE(stats$n_invalid_warp > 0))
                   paste0("  ", stats$n_invalid_warp,
                          " warp(s) were not endpoint-preserving monotone maps and\n",
                          "  were excluded from the phase metric rather than clipped.\n")
                 else "")
        },
        # AUDIT (P11.4). A reviewer pointed out, correctly, that the shift
        # estimate has a floor no amount of correcting P10.1 can move: the FFT
        # is evaluated on the analysis grid, so the smallest non-zero lag it
        # can return is one grid step. On 24 hourly columns that is 1/23 of a
        # cycle, about 63 minutes; on 17 columns it is 1.5 hours. That is not
        # an indexing error -- it is the resolution of the grid the estimator
        # is given -- but it is invisible in a table of four-decimal shifts,
        # and reading a 0.04-cycle difference as a finding when the estimator
        # cannot resolve better than 0.043 is exactly the overstatement this
        # audit exists to prevent. So it is reported next to the number.
        #
        # The grid is NOT silently densified. Because the app holds an fd
        # object, the curves could be evaluated on 256 points and the shifts
        # would come back on a finer lattice -- but that is finer INTERPOLATION
        # of the same fitted curves, not more measurement, and it would change
        # every number a user has already reported. If that trade is worth
        # making it should be a visible choice, not a silent one.
        {
          n_grid <- length(values$warping_results$time_points)
          if (is.null(n_grid) || n_grid < 2) "" else paste0(
            "\n",
            "Resolution of the phase estimate\n",
            "================================\n",
            "  The lag is estimated on the analysis grid, so the smallest\n",
            "  non-zero shift it can return is one grid step:\n",
            sprintf("    %d points -> %.4f of the domain\n", n_grid, 1 / (n_grid - 1)),
            sprintf("    on a 24-hour cycle, %.0f minutes\n", 24 * 60 / (n_grid - 1)),
            "  Differences smaller than that are below the resolution of the\n",
            "  estimate and should not be interpreted, however many decimals\n",
            "  the table prints. Evaluating the fitted curves on a denser grid\n",
            "  would refine the lattice but adds no measurement.\n")
        },
        "\n",
        "No AIC/BIC is reported. There is no likelihood for the observed\n",
        "curves under a candidate registration in this module, so there is no\n",
        "criterion to compare methods with. Choose a registration method from\n",
        "what you know about the data, not from a fit index."
      )
    }, error = function(e) {
      paste("Error displaying model criteria:", e$message)
    })
  })

  # Per-subject fit statistics table
  output$warping_fit_per_subject <- renderDT({
    if(is.null(values$warping_results) || is.null(values$warping_results$fit_statistics)) {
      return(NULL)
    }

    tryCatch({
      per_subj <- values$warping_results$fit_statistics$per_subject

      # Add group labels if available
      if(!is.null(values$group_labels) && length(values$group_labels) == nrow(per_subj)) {
        per_subj$Group <- values$group_labels
        # Reorder columns to put Group after Subject
        cols <- c("Subject", "Group", setdiff(names(per_subj), c("Subject", "Group")))
        per_subj <- per_subj[, cols]
      }

      datatable(per_subj,
                options = list(
                  pageLength = 10,
                  scrollX = TRUE,
                  columnDefs = list(
                    list(className = 'dt-center', targets = '_all')
                  )
                ),
                rownames = FALSE) %>%
        formatStyle("R_squared",
                    backgroundColor = styleInterval(c(0.5, 0.7, 0.9),
                                                    c("#ffcccc", "#ffffcc", "#ccffcc", "#99ff99"))) %>%
        formatStyle("RMSE",
                    backgroundColor = styleInterval(c(0.05, 0.1, 0.2),
                                                    c("#99ff99", "#ccffcc", "#ffffcc", "#ffcccc"))) %>%
        formatStyle("Correlation",
                    backgroundColor = styleInterval(c(0.7, 0.85, 0.95),
                                                    c("#ffcccc", "#ffffcc", "#ccffcc", "#99ff99"))) %>%
        formatStyle("Warp_Amplitude",
                    backgroundColor = styleInterval(c(0.01, 0.05, 0.1),
                                                    c("white", "#ffffcc", "#ffcccc", "#ff9999")))

    }, error = function(e) {
      cat("Per-subject fit statistics table error:", e$message, "\n")
      datatable(data.frame(Message = "No per-subject statistics available"),
                options = list(dom = 't'),
                rownames = FALSE)
    })
  })

  # Download handler for fit statistics CSV
  output$download_warping_fit_stats <- downloadHandler(
    filename = function() {
      paste0("warping_fit_statistics_", Sys.Date(), ".csv")
    },
    content = function(file) {
      tryCatch({
        if(!is.null(values$warping_results) && !is.null(values$warping_results$fit_statistics)) {
          per_subj <- values$warping_results$fit_statistics$per_subject
          summary_stats <- values$warping_results$fit_statistics$summary

          # Add group labels if available
          if(!is.null(values$group_labels) && length(values$group_labels) == nrow(per_subj)) {
            per_subj$Group <- values$group_labels
          }

          # Create summary row
          summary_row <- data.frame(
            Subject = "AVERAGE",
            R_squared = summary_stats$mean_r_squared,
            RMSE = summary_stats$mean_rmse,
            Correlation = summary_stats$mean_correlation,
            MAE = summary_stats$mean_mae,
            Dispersion_Pre = summary_stats$total_dispersion_pre,
            Dispersion_Post = summary_stats$total_dispersion_post,
            Template_Deformation = summary_stats$total_template_deformation,
            Full_Distance = summary_stats$mean_full_distance,
            Elastic_Amp_Dist = summary_stats$mean_elastic_amp_dist,
            Elastic_Phase_Dist = summary_stats$mean_elastic_phase_dist,
            Phase_Displacement = summary_stats$mean_phase_displacement,
            Warp_Amplitude = summary_stats$mean_warp_amplitude,
            Warp_Velocity_Var = NA
          )

          # Add SD row
          sd_row <- data.frame(
            Subject = "SD",
            R_squared = summary_stats$sd_r_squared,
            RMSE = summary_stats$sd_rmse,
            Correlation = summary_stats$sd_correlation,
            MAE = summary_stats$sd_mae,
            Dispersion_Pre = NA,
            Dispersion_Post = NA,
            Template_Deformation = NA,
            Full_Distance = summary_stats$sd_full_distance,
            Elastic_Amp_Dist = NA,
            Elastic_Phase_Dist = NA,
            Phase_Displacement = summary_stats$sd_phase_displacement,
            Warp_Amplitude = summary_stats$sd_warp_amplitude,
            Warp_Velocity_Var = NA
          )

          # Add metadata
          meta_rows <- data.frame(
            # P5.2: AIC and BIC removed -- they were not a likelihood.
            Subject = c("---", "Dispersion_Reduction_G_%", "Geometry", "Method"),
            R_squared = c(NA, summary_stats$dispersion_reduction * 100, NA, NA),
            RMSE = NA, Correlation = NA, MAE = NA,
            Dispersion_Pre = NA, Dispersion_Post = NA, Template_Deformation = NA,
            Full_Distance = NA, Elastic_Amp_Dist = NA, Elastic_Phase_Dist = NA,
            Phase_Displacement = NA,
            Warp_Amplitude = NA, Warp_Velocity_Var = NA
          )
          meta_rows$Subject[3] <- paste("Geometry:", summary_stats$geometry %||% "interval")
          meta_rows$Subject[4] <- paste("Method:", values$warping_results$method)

          # Combine all
          output_df <- rbind(per_subj[, names(summary_row)], summary_row, sd_row, meta_rows)

          write.csv(output_df, file, row.names = FALSE)
        } else {
          write.csv(data.frame(Message = "No fit statistics available"), file, row.names = FALSE)
        }
      }, error = function(e) {
        write.csv(data.frame(Error = e$message), file, row.names = FALSE)
      })
    }
  )

  # Warping download buttons - FIXED
  output$download_warping_plot <- downloadHandler(
    filename = function() {
      paste0("warping_functions_", Sys.Date(), ".png")
    },
    content = function(file) {
      tryCatch({
        png(file, width = 800, height = 600)
        sc <- dance_base_plot_style(input$plot_style %||% "legacy")   # "Plot style" (display only)
        
        if(!is.null(values$warping_results) && !is.null(values$warping_results$warp_functions)) {
          warp_functions <- values$warping_results$warp_functions
          time_points <- values$warping_results$time_points
          
          matplot(time_points, warp_functions[,1:min(30, ncol(warp_functions))], 
                  type = "l", col = sc(dance_group_rgba(DANCE_SERIES1, 0.30)), lty = 1,
                  xlab = "Original Time", ylab = "Warped Time",
                  main = "Time Warping Functions")
          lines(c(0,1), c(0,1), col = sc(DANCE_NEUTRAL), lwd = 2, lty = 2)
          legend("topleft", legend = c("Individual", "Identity"), 
                 col = sc(c(DANCE_SERIES1, DANCE_NEUTRAL)), lty = c(1, 2), lwd = c(1, 2))
        } else {
          plot(1, type = "n", xlab = "", ylab = "", 
               main = "No warping functions available")
        }
        
        dev.off()
      }, error = function(e) {
        png(file)
        plot(1, main = "Error generating plot")
        dev.off()
      })
    }
  )
  
  output$download_alignment_plot <- downloadHandler(
    filename = function() {
      paste0("alignment_comparison_", Sys.Date(), ".png")
    },
    content = function(file) {
      tryCatch({
        png(file, width = 800, height = 600)
        sc <- dance_base_plot_style(input$plot_style %||% "legacy")   # "Plot style" (display only)
        
        if(!is.null(values$fd_obj)) {
          time_points <- seq(0, 1, length.out = 100)
          orig_curves <- eval.fd(time_points, values$fd_obj)
          
          par(mfrow = c(1, 2))
          
          # Original curves
          matplot(time_points, orig_curves[,1:min(30, ncol(orig_curves))], 
                  type = "l", col = sc(rgb(1, 0.4, 0.4, 0.3)), lty = 1,
                  xlab = "Time", ylab = "Value", main = "Original Curves")
          lines(time_points, rowMeans(orig_curves), col = sc("darkred"), lwd = 3)
          
          # Aligned curves
          if(!is.null(values$warping_results) && !is.null(values$warping_results$registered_curves)) {
            aligned_curves <- values$warping_results$registered_curves
            matplot(time_points, aligned_curves[,1:min(30, ncol(aligned_curves))], 
                    type = "l", col = sc(rgb(0.4, 0.4, 1, 0.3)), lty = 1,
                    xlab = "Time", ylab = "Value", main = "Aligned Curves")
            lines(time_points, rowMeans(aligned_curves), col = sc("darkblue"), lwd = 3)
          } else {
            plot(1, type = "n", main = "No aligned curves available")
          }
        } else {
          plot(1, type = "n", main = "No data available")
        }
        
        dev.off()
      }, error = function(e) {
        png(file)
        plot(1, main = "Error generating plot")
        dev.off()
      })
    }
  )

  # ============================================================================
  # WARPING FIT STATISTICS CALCULATION
  # ============================================================================
  # Calculates fit statistics comparing raw vs warped data per subject and averaged
  # Descriptive registration diagnostics: transformation magnitude, pre/post
  # dispersion, and SRVF distances. NOT a variance decomposition (P5.3) and
  # NOT a model-selection criterion (P5.2).
  # ============================================================================

  # AUDIT (P5.2/P5.3/P5.4): this panel presented three things it had not
  # earned. See the notes at each site below. The function now needs to know
  # WHICH registration produced the warps, because a translation and an
  # endpoint-preserving reparameterisation are different geometries and the
  # same formula is not valid in both.
  calculate_warping_fit_statistics <- function(original_curves, registered_curves,
                                                warp_functions, time_points,
                                                method = NULL, shifts = NULL,
                                                periodic = FALSE) {
    # Calculate comprehensive fit statistics for time warping alignment
    #
    # Args:
    #   original_curves: matrix (n_time x n_subjects) of original data
    #   registered_curves: matrix (n_time x n_subjects) of warped data
    #   warp_functions: matrix (n_time x n_subjects) of warping functions h(t)
    #   time_points: vector of time points
    #
    # Returns:
    #   List with per-subject and averaged fit statistics

    tryCatch({
      n_time <- nrow(original_curves)
      n_subjects <- ncol(original_curves)
      dt <- diff(time_points[1:2])  # Time step for integration

      # Initialize per-subject statistics vectors
      r_squared <- numeric(n_subjects)
      rmse <- numeric(n_subjects)
      correlation <- numeric(n_subjects)
      mae <- numeric(n_subjects)

      # Pre/post registration dispersion (P5.3 -- not a variance decomposition)
      disp_pre  <- numeric(n_subjects)
      disp_post <- numeric(n_subjects)
      template_deformation <- numeric(n_subjects)

      # Elastic distances (SRVF)
      full_dist <- numeric(n_subjects)
      elastic_amp_dist <- numeric(n_subjects)
      elastic_phase_dist <- numeric(n_subjects)
      phase_displacement <- numeric(n_subjects)   # P5.4, in the right geometry
      n_invalid_warp <- 0L

      # P5.4: which geometry are we in? A translation is not an
      # endpoint-preserving reparameterisation and does not admit the same
      # phase metric.
      geom <- if (identical(method, "linear_shift")) "shift" else "interval"

      # Warping intensity metrics
      warp_amplitude <- numeric(n_subjects)
      warp_velocity_var <- numeric(n_subjects)  # Variance of warping derivative

      # Calculate mean curves
      orig_mean <- rowMeans(original_curves, na.rm = TRUE)
      reg_mean <- rowMeans(registered_curves, na.rm = TRUE)

      # Calculate SRVF (Square Root Velocity Function) for elastic analysis
      # q(t) = sign(f'(t)) * sqrt(|f'(t)|)
      calc_srvf <- function(f, t) {
        n <- length(f)
        df <- diff(f) / diff(t)
        df <- c(df[1], df)  # Pad to same length
        sign(df) * sqrt(abs(df))
      }

      # Calculate SRVF of registered mean
      reg_mean_srvf <- calc_srvf(reg_mean, time_points)

      for(i in 1:n_subjects) {
        orig_i <- original_curves[,i]
        reg_i <- registered_curves[,i]
        warp_i <- warp_functions[,i]

        # Handle any NA values
        valid_idx <- !is.na(orig_i) & !is.na(reg_i)
        if(sum(valid_idx) < 3) {
          r_squared[i] <- NA
          rmse[i] <- NA
          correlation[i] <- NA
          mae[i] <- NA
          next
        }

        # ---- Basic Fit Statistics ----
        # Using FUNCTIONAL R² via integrals (L²-norm based)
        # R² = 1 - ∫(f(t) - g(t))² dt / ∫(f(t) - f̄)² dt
        # where f = original curve, g = warped curve, f̄ = mean of f over domain
        # This measures: "How much of the total squared energy of f is captured by g?"

        # f̄ = mean of original curve over the domain (scalar)
        f_bar <- mean(orig_i[valid_idx])

        # Numerator: ∫(f - g)² dt (integrated squared difference between original and warped)
        ss_res_functional <- sum((orig_i[valid_idx] - reg_i[valid_idx])^2) * dt

        # Denominator: ∫(f - f̄)² dt (integrated squared deviation from mean)
        ss_tot_functional <- sum((orig_i[valid_idx] - f_bar)^2) * dt

        # Functional R² (always between 0 and 1 when g approximates f well)
        # Note: Can still be negative if warped curve is worse than using the mean
        # but we clamp to 0 as a floor since negative R² is not meaningful here
        r_squared[i] <- if(ss_tot_functional > 0) {
          max(0, 1 - ss_res_functional / ss_tot_functional)
        } else {
          NA
        }

        # Correlation between original and warped (information preservation)
        if(var(orig_i[valid_idx]) > 0 && var(reg_i[valid_idx]) > 0) {
          correlation[i] <- cor(orig_i[valid_idx], reg_i[valid_idx])
        } else {
          correlation[i] <- NA
        }

        # RMSE: Distance from warped curve to ORIGINAL curve (not group mean)
        rmse[i] <- sqrt(mean((orig_i[valid_idx] - reg_i[valid_idx])^2))

        # MAE: Mean absolute error from warped curve to ORIGINAL curve
        mae[i] <- mean(abs(orig_i[valid_idx] - reg_i[valid_idx]))

        # ---- Between-curve dispersion, before and after registration -------
        #
        # AUDIT (P5.3): these three quantities were computed separately and
        # presented under the heading "Variance Decomposition (EFDA-style)",
        # with a "variance explained by warping" derived from the first two.
        # They are NOT a decomposition: nothing here establishes
        # V_total = V_amplitude + V_phase, the three are not orthogonal, and
        # they do not sum. Calling them a decomposition, and naming a published
        # methodology, claims a property that was never demonstrated.
        #
        # What they honestly are: the integrated squared deviation of each
        # curve from the sample mean, BEFORE registration and AFTER it, plus a
        # third descriptive quantity (how far the template moves when pushed
        # through this subject's warp). The first two are reported as pre- and
        # post-registration dispersion, and their ratio as a relative
        # reduction. The third is kept, renamed, and explicitly NOT presented
        # as a component of anything.
        disp_pre[i]  <- sum((orig_i - orig_mean)^2) * dt
        disp_post[i] <- sum((reg_i  - reg_mean)^2)  * dt

        warped_mean_i <- approx(time_points, reg_mean, xout = warp_i, rule = 2)$y
        template_deformation[i] <- sum((warped_mean_i - reg_mean)^2) * dt

        # ---- Elastic (SRVF) distances ----

        # Full distance: L2 distance between aligned curve and mean
        full_dist[i] <- sqrt(sum((reg_i - reg_mean)^2) * dt)

        # Elastic amplitude distance: L2 distance in SRVF space
        reg_i_srvf <- calc_srvf(reg_i, time_points)
        elastic_amp_dist[i] <- sqrt(sum((reg_i_srvf - reg_mean_srvf)^2) * dt)

        # ---- Phase displacement, in the geometry that applies --------------
        #
        # AUDIT (P5.4): the Fisher-Rao phase distance from the identity,
        #     d(h, id) = arccos( integral sqrt(h\'(t)) dt ),
        # is valid for an ENDPOINT-PRESERVING monotone reparameterisation of
        # [0,1]. It was applied to every warp type this module produces, and
        # for two of them it is meaningless. Measured on a 100-point grid:
        #
        #   non-periodic shift h(t) = t - s:  h' = 1 everywhere, so psi = 1 and
        #     the distance is 0.000000 for EVERY s -- including a quarter of the
        #     domain. The metric is identically blind to translation.
        #   periodic shift (wrapped):  the wrap puts one large negative step in
        #     the difference quotient, which the line above set to zero. The
        #     result is 0.142254 for every s -- INCLUDING s = 0. An unshifted
        #     curve was reported as having the same nonzero phase distance as a
        #     quarter-cycle shift. That number is pure artefact of the
        #     discontinuity; setting a negative derivative to zero does not turn
        #     a rotation into a Fisher-Rao warp.
        #
        # So the phase summary is now computed per geometry, and the elastic
        # distance is reported only where it means something.
        warp_deriv <- c(diff(warp_i) / diff(time_points), 0)

        if (identical(geom, "shift")) {
          # A translation has no Fisher-Rao phase distance from the identity
          # that distinguishes it from the identity. Report the displacement.
          elastic_phase_dist[i] <- NA_real_
          s_i <- if (!is.null(shifts) && length(shifts) >= i) shifts[i] else
                 mean(time_points - warp_i, na.rm = TRUE)
          phase_displacement[i] <- if (isTRUE(periodic)) {
            # circular: wrap to [-span/2, span/2] and report the magnitude
            span <- diff(range(time_points))
            d <- ((s_i + span / 2) %% span) - span / 2
            abs(d)
          } else abs(s_i)
        } else {
          # Endpoint-preserving monotone warp: check that it IS one before
          # computing a metric that assumes it. A warp that fails these is
          # reported as NA rather than silently repaired by clipping.
          endpoints_ok <- abs(warp_i[1] - time_points[1]) < 1e-6 &&
                          abs(warp_i[length(warp_i)] - time_points[length(time_points)]) < 1e-6
          monotone_ok  <- all(diff(warp_i) > -1e-12)
          if (endpoints_ok && monotone_ok) {
            psi_i <- sqrt(pmax(0, warp_deriv))
            psi_integral <- sum(psi_i) * dt
            elastic_phase_dist[i] <- acos(min(1, max(-1, psi_integral)))
          } else {
            elastic_phase_dist[i] <- NA_real_
            n_invalid_warp <- n_invalid_warp + 1L
          }
          phase_displacement[i] <- sqrt(mean((warp_i - time_points)^2))
        }
        warp_deriv[warp_deriv < 0] <- 0   # only for the velocity summary below

        # ---- Warping Intensity Metrics ----
        #
        # AUDIT (P8.2): both of these were computed with the same formula for
        # every warp type, and both are artefacts on a PERIODIC shift. A wrapped
        # warp h(t) = (t - s) mod 1 is a correct registration of a cycle -- t = 1
        # and t = 0 are the same instant -- but its representation on [0,1]
        # contains one jump, and an RMS distance from the identity reads that
        # jump as deformation. Measured on a 100-point grid:
        #
        #   s = 0.00  RMS|h - t| = 0.1000   (the true displacement is ZERO)
        #   s = 0.05             = 0.2179
        #   s = 0.10             = 0.3000
        #   s = 0.25             = 0.4330
        #
        # So an unshifted curve was reported with the warping amplitude of a
        # real 0.1 shift -- 2.4 hours on a 24-hour day -- and every value was
        # inflated and non-monotone in s. The velocity variance is worse still:
        # the jump gives var(h') = 98 whatever the shift, including zero.
        #
        # This is not only cosmetic. dance_warp_params() feeds warp_amplitude into
        # the group comparison on warping parameters, so a "do the groups differ
        # in phase" test on periodic-shift data was testing this artefact.
        #
        # A translation's intensity is its displacement, and for a periodic one
        # that is the SHORTEST circular displacement. An endpoint-preserving
        # warp keeps the RMS distance, which is what it means there.
        # P9.1: the same definition as the per-subject table and the group
        # comparison, from server/04_helpers_fd.R. phase_displacement[i] is
        # exactly what dance_warp_amplitude() returns for a shift, computed above.
        if (identical(geom, "shift")) {
          warp_amplitude[i]    <- phase_displacement[i]   # |s|, circular if periodic
          warp_velocity_var[i] <- if (isTRUE(periodic)) NA_real_ else
                                  var(warp_deriv, na.rm = TRUE)
        } else {
          warp_amplitude[i]    <- sqrt(mean((warp_i - time_points)^2))
          warp_velocity_var[i] <- var(warp_deriv, na.rm = TRUE)
        }
      }

      # ---- AIC / BIC: REMOVED --------------------------------------------
      #
      # AUDIT (P5.2): this block computed
      #     residual_var <- mean(rmse^2)
      #     log_lik <- -n_obs/2 * (log(2*pi) + log(residual_var) + 1)
      #     AIC <- -2*log_lik + 2*k_params;  k_params <- 2 * n_subjects
      # and the tab told the user "Lower AIC/BIC values indicate better model
      # fit. Compare these values across different warping methods to select
      # the optimal alignment approach." Both halves are wrong.
      #
      # First, `rmse` here is the distance between each curve and its OWN
      # registered version -- how much the registration MOVED the curve, not
      # how well it aligned the curve with anything. Deforming the time axis is
      # exactly what registration is for, so a good registration can and should
      # have a large value; treating it as residual error means the criterion
      # rewards doing nothing. Second, there is no likelihood here: no
      # probability model for the observed functional data under a candidate
      # registration was ever written down, so -2 log L + 2k is a formula
      # applied to a number that is not a log-likelihood. Third, k_params was
      # hard-coded at 2 per subject regardless of method, while a shift fits
      # one parameter per subject, a parametric warp fits one, and a landmark
      # warp fits as many as there are landmarks -- so the penalty term did not
      # even distinguish the methods it was being used to compare.
      #
      # An AIC that cannot be computed is not replaced by a worse AIC. The
      # criterion is gone, and the panel reports the descriptive quantities
      # below, which mean what they say. Restoring model selection here needs a
      # probabilistic registration model with an actual likelihood; that is a
      # separate piece of work, not a relabelling.

      # ---- Pre/post registration dispersion (P5.3) ------------------------
      # V_pre  = sum_i integral (x_i(t)      - xbar(t))^2   dt
      # V_post = sum_i integral (x_i(h_i(t)) - xbar_R(t))^2 dt
      # G      = 1 - V_post / V_pre
      # G is the RELATIVE REDUCTION IN BETWEEN-CURVE DISPERSION after
      # registration. It is not "variance explained by warping" in the sense of
      # an additive phase/amplitude split, and it is not called that any more.
      total_disp_pre  <- sum(disp_pre,  na.rm = TRUE)
      total_disp_post <- sum(disp_post, na.rm = TRUE)
      total_template_deformation <- sum(template_deformation, na.rm = TRUE)

      dispersion_reduction <- if(total_disp_pre > 0) {
        1 - total_disp_post / total_disp_pre
      } else {
        NA
      }

      # Return comprehensive statistics
      return(list(
        # Per-subject statistics
        per_subject = data.frame(
          Subject = 1:n_subjects,
          R_squared = round(r_squared, 4),
          RMSE = round(rmse, 4),
          Correlation = round(correlation, 4),
          MAE = round(mae, 4),
          Dispersion_Pre = round(disp_pre, 4),
          Dispersion_Post = round(disp_post, 4),
          Template_Deformation = round(template_deformation, 4),
          Full_Distance = round(full_dist, 4),
          Elastic_Amp_Dist = round(elastic_amp_dist, 4),
          Elastic_Phase_Dist = round(elastic_phase_dist, 4),
          Phase_Displacement = round(phase_displacement, 4),
          Warp_Amplitude = round(warp_amplitude, 4),
          Warp_Velocity_Var = round(warp_velocity_var, 6)
        ),

        # Averaged statistics
        summary = list(
          # Basic fit statistics (mean ± SD)
          mean_r_squared = mean(r_squared, na.rm = TRUE),
          sd_r_squared = sd(r_squared, na.rm = TRUE),
          mean_rmse = mean(rmse, na.rm = TRUE),
          sd_rmse = sd(rmse, na.rm = TRUE),
          mean_correlation = mean(correlation, na.rm = TRUE),
          sd_correlation = sd(correlation, na.rm = TRUE),
          mean_mae = mean(mae, na.rm = TRUE),
          sd_mae = sd(mae, na.rm = TRUE),

          # Pre/post registration dispersion (P5.3 -- NOT a decomposition)
          total_dispersion_pre  = total_disp_pre,
          total_dispersion_post = total_disp_post,
          total_template_deformation = total_template_deformation,
          dispersion_reduction  = dispersion_reduction,

          # Elastic distances (averaged)
          mean_full_distance = mean(full_dist, na.rm = TRUE),
          sd_full_distance = sd(full_dist, na.rm = TRUE),
          mean_elastic_amp_dist = mean(elastic_amp_dist, na.rm = TRUE),
          mean_elastic_phase_dist = mean(elastic_phase_dist, na.rm = TRUE),
          n_elastic_phase_valid = sum(!is.na(elastic_phase_dist)),
          n_invalid_warp = n_invalid_warp,

          # Phase displacement in the geometry that applies (P5.4)
          geometry = geom,
          periodic = isTRUE(periodic),
          mean_phase_displacement = mean(phase_displacement, na.rm = TRUE),
          sd_phase_displacement = sd(phase_displacement, na.rm = TRUE),

          # Warping intensity
          mean_warp_amplitude = mean(warp_amplitude, na.rm = TRUE),
          sd_warp_amplitude = sd(warp_amplitude, na.rm = TRUE)
          # AIC / BIC / log-likelihood / n_parameters removed at P5.2 -- see
          # the note above. They were not a likelihood.
        ),

        n_subjects = n_subjects,
        n_valid = sum(!is.na(r_squared))
      ))

    }, error = function(e) {
      cat("Error in calculate_warping_fit_statistics:", e$message, "\n")
      return(NULL)
    })
  }

  # AUDIT (P11.1/P11.2): linear_shift_alignment(), parametric_alignment(),
  # landmark_alignment_simple() and dance_landmark_warp() moved to
  # server/05_helpers_warp.R. They are pure, so they can be shared by the app,
  # the tests and the exported script -- see the header of that file for what
  # went wrong while they lived here.

  
  

  # All remaining outputs (pairwise, warping, landmark, export) - these are already included
  # but I'll ensure warping_plot and alignment_comparison_plot are here
  
  output$warping_plot <- renderPlotly({
    if(is.null(values$warping_results)) {
      return(plot_ly(type = 'scatter', mode = 'lines') %>% 
               layout(title = "Run time-warped PCA first"))
    }
    
    tryCatch({
      warp_results <- values$warping_results
      
      if(is.null(warp_results$warp_functions)) {
        return(plot_ly(type = 'scatter', mode = 'lines') %>% 
                 layout(title = "No warping functions available"))
      }
      
      warp_functions <- warp_results$warp_functions
      n_time <- nrow(warp_functions)
      n_curves <- ncol(warp_functions)
      
      time_points <- if(!is.null(warp_results$time_points)) {
        warp_results$time_points
      } else {
        seq(0, 1, length.out = n_time)
      }
      hover_times <- hover_time_labels(time_points)

      n_display <- if(!is.null(input$n_curves_display)) {
        min(input$n_curves_display, n_curves)
      } else {
        min(30, n_curves)
      }
      
      # AUDIT (P7.2): the "Display options" checkboxes sat directly above this
      # plot and were read nowhere in the server. Both now do what they say.
      .opt <- input$display_options
      show_curves <- is.null(.opt) || "curves" %in% .opt
      show_means  <- is.null(.opt) || "means"  %in% .opt

      p <- plot_ly(type = 'scatter', mode = 'lines')

      for(i in if (show_curves) seq_len(n_display) else integer(0)) {
        p <- p %>% add_trace(
          x = time_points,
          y = warp_functions[,i],
          type = 'scatter',
          mode = 'lines',
          name = paste("Subject", i),
          line = list(color = 'rgba(100, 100, 200, 0.3)', width = 1),
          showlegend = FALSE,
          hovertemplate = paste("Subject", i, "<br>t: %{customdata}<br>h(t): %{y:.3f}<extra></extra>"),
          customdata = hover_times
        )
      }
      
      p <- p %>% add_trace(
        x = c(0, 1), 
        y = c(0, 1),
        type = 'scatter',
        mode = 'lines',
        name = "Identity (no warping)",
        line = list(color = DANCE_NEUTRAL, width = 2, dash = 'dash'),
        hovertemplate = "Identity line<extra></extra>"
      )
      
      if(show_means && n_display > 0) {
        mean_warp <- rowMeans(warp_functions[,1:n_display, drop = FALSE])
        p <- p %>% add_trace(
          x = time_points,
          y = mean_warp,
          type = 'scatter',
          mode = 'lines',
          name = "Mean warping",
          line = list(color = 'black', width = 3),
          hovertemplate = "Mean warping<br>t: %{customdata}<br>h(t): %{y:.3f}<extra></extra>",
          customdata = hover_times
        )
      }
      
      p %>% layout(
        # Reserve room under the title: the warping functions run the full
        # height of the panel, so a title with the default top margin sits on
        # the topmost curve.
        title = list(text = "Time warping functions", x = 0.5, xanchor = "center"),
        margin = list(t = 60),
        xaxis = list(title = "Original Time (t)", range = c(0, 1)),
        yaxis = list(title = "Warped Time h(t)", range = c(0, 1)),
        hovermode = 'x'
      )
      
    }, error = function(e) {
      cat("Warping plot error:", e$message, "\n")
      plot_ly(type = 'scatter', mode = 'lines') %>% 
        layout(title = paste("Error:", e$message))
    })
  })
  
  output$alignment_comparison_plot <- renderPlotly({
    if(is.null(values$fd_obj)) {
      return(plot_ly(type = 'scatter', mode = 'lines') %>% 
               layout(title = "No data available"))
    }
    
    tryCatch({
      n_time <- if(!is.null(values$warping_results) && !is.null(values$warping_results$time_points)) {
        length(values$warping_results$time_points)
      } else {
        100
      }
      
      time_points <- if(!is.null(values$warping_results) && !is.null(values$warping_results$time_points)) {
        values$warping_results$time_points
      } else {
        seq(0, 1, length.out = n_time)
      }
      hover_times <- hover_time_labels(time_points)

      n_display <- if(!is.null(input$n_curves_display)) {
        min(input$n_curves_display, ncol(values$fd_obj$coefs))
      } else {
        min(30, ncol(values$fd_obj$coefs))
      }
      
      orig_curves <- eval.fd(time_points, values$fd_obj)
      n_show <- min(n_display, ncol(orig_curves))
      
      p <- plot_ly(type = 'scatter', mode = 'lines')
      
      for(i in 1:n_show) {
        p <- p %>% add_trace(
          x = time_points,
          y = orig_curves[,i],
          type = 'scatter',
          mode = 'lines',
          line = list(color = 'rgba(255, 100, 100, 0.2)', width = 1),
          showlegend = (i == 1),
          legendgroup = "original",
          name = "Original curves",
          hoverinfo = 'skip'
        )
      }
      
      orig_mean <- rowMeans(orig_curves[,1:n_show, drop = FALSE])
      p <- p %>% add_trace(
        x = time_points,
        y = orig_mean,
        type = 'scatter',
        mode = 'lines',
        line = list(color = 'darkred', width = 3),
        name = "Original mean",
        hovertemplate = "Original mean<br>Time: %{customdata}<br>Value: %{y:.3f}<extra></extra>",
        customdata = hover_times
      )
      
      if(!is.null(values$warping_results) && !is.null(values$warping_results$registered_curves)) {
        aligned_curves <- values$warping_results$registered_curves
        
        if(ncol(aligned_curves) >= n_show && nrow(aligned_curves) == length(time_points)) {
          for(i in 1:n_show) {
            p <- p %>% add_trace(
              x = time_points,
              y = aligned_curves[,i],
              type = 'scatter',
              mode = 'lines',
              line = list(color = 'rgba(100, 100, 255, 0.2)', width = 1),
              showlegend = (i == 1),
              legendgroup = "aligned",
              name = "Aligned curves",
              hoverinfo = 'skip'
            )
          }
          
          aligned_mean <- rowMeans(aligned_curves[,1:n_show, drop = FALSE])
          p <- p %>% add_trace(
            x = time_points,
            y = aligned_mean,
            type = 'scatter',
            mode = 'lines',
            line = list(color = 'darkblue', width = 3),
            name = "Aligned mean",
            hovertemplate = "Aligned mean<br>Time: %{customdata}<br>Value: %{y:.3f}<extra></extra>",
            customdata = hover_times
          )
        }
      }
      
      p <- p %>% layout(
        title = "Original vs Aligned Curves",
        yaxis = list(title = "Value"),
        hovermode = 'x'
      )
      p <- format_plotly_time_axis(p, tick_step_hours = as.numeric(input$tick_freq_settings))
      p
      
    }, error = function(e) {
      cat("Alignment plot error:", e$message, "\n")
      plot_ly(type = 'scatter', mode = 'lines') %>% 
        layout(title = paste("Error:", e$message))
    })
  })
  
  # Landmark plot
  output$landmark_plot <- renderPlotly({
    req(values$data)
    
    tryCatch({
      n_time <- ncol(values$data)
      time_points <- seq(0, 1, length.out = n_time)
      
      # Determine what to plot
      # MERGED APP: NULL-safe ordering (see tools/port_fck.py). Neither input
      # is created by any UI, so both are NULL and the original test raised
      # "invalid length zero argument" instead of drawing the mean curve.
      if(is.null(input$selected_subject) || is.null(input$landmark_target) ||
         input$landmark_target == "mean") {
        # Plot mean curve
        if(!is.null(values$fd_obj)) {
          mean_curve <- rowMeans(eval.fd(time_points, values$fd_obj))
        } else {
          mean_curve <- colMeans(values$data, na.rm = TRUE)
        }
        
        p <- plot_ly(source = "landmark_source") %>%
          add_trace(x = time_points, y = mean_curve, 
                    type = 'scatter', mode = 'lines',
                    name = 'Mean curve',
                    line = list(color = DANCE_EMPHASIS, width = 2))
        
        title_text <- "Click to add landmarks on mean curve"
      } else {
        # Plot individual subject
        subj_idx <- as.numeric(input$selected_subject)
        subj_curve <- values$data[subj_idx,]
        
        p <- plot_ly(source = "landmark_source") %>%
          add_trace(x = time_points, y = subj_curve,
                    type = 'scatter', mode = 'lines',
                    name = paste('Subject', subj_idx),
                    line = list(color = DANCE_SERIES1, width = 2))
        
        title_text <- paste("Click to add landmarks for Subject", subj_idx)
      }
      
      # Add existing landmarks if any
      if(!is.null(values$landmark_points) && nrow(values$landmark_points) > 0) {
        p <- p %>% add_trace(x = values$landmark_points$x,
                             y = values$landmark_points$y,
                             type = 'scatter', mode = 'markers',
                             marker = list(color = DANCE_SERIES2, size = 10),
                             name = 'Landmarks')
      }
      
      p <- p %>% 
        layout(title = title_text,
               yaxis = list(title = "Value"),
               hovermode = 'closest',
               clickmode = 'event+select') %>%
        config(displayModeBar = FALSE)
      
      # Apply time label formatting (uses existing helper function)
      p <- format_plotly_time_axis(p, tick_step_hours = as.numeric(input$tick_freq_settings))
      p
      
    }, error = function(e) {
      plot_ly() %>% layout(title = paste("Error:", e$message))
    })
  })
  
  # Handle landmark clicks
  observeEvent(event_data("plotly_click", source = "landmark_source"), {
    click <- event_data("plotly_click", source = "landmark_source")
    if(!is.null(click)) {
      # Only add landmark if it's a click on the curve, not on existing landmarks
      if(is.null(click$curveNumber) || click$curveNumber == 0) {
        # AUDIT (P7.2): "Maximum number of landmarks" was read nowhere in the
        # server -- a control that stated a limit and enforced none. Found by
        # the same sweep that caught the dead permutation box (P7.1).
        cap <- suppressWarnings(as.integer(input$max_landmarks))
        if (!is.finite(cap) || cap < 2) cap <- 20L
        n_have <- if (is.null(values$landmark_points)) 0L else nrow(values$landmark_points)
        if (n_have >= cap) {
          showNotification(sprintf(
            "Maximum of %d landmarks reached. Clear some, or raise the limit above.", cap),
            duration = 5, type = "warning")
          return()
        }
        new_point <- data.frame(x = click$x, y = click$y)
        values$landmark_points <- rbind(values$landmark_points, new_point)

        showNotification(sprintf("Landmark %d of %d added at t = %s",
                                 n_have + 1L, cap, round(click$x, 3)),
                         duration = 2, type = "message")
      }
    }
  })
  
  # Start landmark selection
  observeEvent(input$start_landmark, {
    values$landmark_points <- data.frame(x = numeric(), y = numeric())
    showNotification("Landmarks cleared. Click on the plot to add new landmarks.", 
                     duration = 3, type = "message")
  })
  
  # Clear landmarks
  observeEvent(input$clear_landmarks, {
    values$landmark_points <- data.frame(x = numeric(), y = numeric())
    showNotification("Landmarks cleared", duration = 2)
  })
  
  # Add landmark info display
  output$landmark_info <- renderPrint({
    if(!is.null(values$landmark_points) && nrow(values$landmark_points) > 0) {
      cat("Current landmarks:\n")
      for(i in 1:nrow(values$landmark_points)) {
        cat(sprintf("  Landmark %d: t = %.3f\n", i, values$landmark_points$x[i]))
      }
    } else {
      cat("No landmarks defined. Click on the plot to add landmarks.")
    }
  })
