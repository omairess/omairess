# ==========================================================================
# server/90_export.R
#
# PORTED VERBATIM by tools/port_fck.py — do not hand-edit the ranges
# below without updating that script's manifest.  Provenance:
#   WaPaa1_3.R lines 8914-9929  (all WaPaa exports + the reproducible-code generator)
#   CIRCAREG.R lines 7192-7198  (FoSR coefficient export -> export_fosr_coefs_csv)
#   CIRCAREG.R lines 7209-7262  (harmonic parameter + summary exports)
# ==========================================================================
  # Export functions
  output$export_scores_csv <- downloadHandler(
    filename = function() paste0("pca_scores_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$pca_results) && !is.null(values$pca_results$scores)) {
        scores_df <- data.frame(
          Subject = 1:nrow(values$pca_results$scores),
          values$pca_results$scores
        )
        colnames(scores_df)[-1] <- paste0("PC", 1:ncol(values$pca_results$scores))
        if(!is.null(values$group_labels)) {
          scores_df$Group <- values$group_labels
        }
        write.csv(scores_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No PCA scores available"), file, row.names = FALSE)
      }
    }
  )
  
  output$export_loadings_csv <- downloadHandler(
    filename = function() paste0("pca_loadings_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$pca_results) && !is.null(values$pca_results$harmonics)) {
        time_points <- seq(0, 1, length.out = 100)
        # P19.16: `harmonics` is an fd object, whose length() is 3 whatever
        # nharm was (the P6.3 defect, which survived here): five components
        # exported as three and two failed with "subscript out of bounds".
        n_pc <- dance_n_harmonics(values$pca_results)
        loadings_mat <- eval.fd(time_points, values$pca_results$harmonics)
        loadings_mat <- matrix(as.numeric(loadings_mat), nrow = 100, ncol = n_pc)
        loadings_df <- data.frame(Time = time_points, loadings_mat)
        colnames(loadings_df)[-1] <- paste0("PC", 1:ncol(loadings_mat))
        write.csv(loadings_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No loadings available"), file, row.names = FALSE)
      }
    }
  )
  
  output$export_warping_csv <- downloadHandler(
    filename = function() paste0("warping_results_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$warping_results) && !is.null(values$warping_results$warp_functions)) {
        warp_df <- data.frame(
          Time = values$warping_results$time_points,
          values$warping_results$warp_functions
        )
        colnames(warp_df)[-1] <- paste0("Subject", 1:(ncol(warp_df)-1))
        write.csv(warp_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No warping results available"), file, row.names = FALSE)
      }
    }
  )
  
  output$export_fanova_results_csv <- downloadHandler(
    filename = function() paste0("fanova_results_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$fanova_results)) {
        res <- values$fanova_results
        results_df <- data.frame(
          Time = res$time_points,
          F_statistic = res$F_stat,
          p_value_raw = res$p_values_pointwise,
          p_value_adjusted = res$p_values_adjusted,
          significant = res$sig_regions,
          eta_squared = res$eta_squared
        )
        
        for(i in 1:res$n_groups) {
          results_df[paste0("Mean_", res$groups[i])] <- res$group_means[,i]
        }
        
        write.csv(results_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No FANOVA results available"), file, row.names = FALSE)
      }
    }
  )
  
  output$export_pairwise_results_csv <- downloadHandler(
    filename = function() paste0("pairwise_results_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$pairwise_results)) {
        results_list <- list()
        
        for(pair_name in values$pairwise_results$pair_names) {
          pair_result <- values$pairwise_results$results[[pair_name]]
          
          results_list[[pair_name]] <- data.frame(
            Time = values$pairwise_results$time_points,
            Mean_Diff = pair_result$mean_diff,
            t_stat = pair_result$t_stat,
            p_raw = pair_result$p_values_pointwise,
            p_adj = pair_result$p_values_adjusted,
            Cohen_d = pair_result$cohens_d,
            CI_lower = pair_result$ci_lower,
            CI_upper = pair_result$ci_upper,
            Significant = pair_result$sig_regions
          )
        }
        
        all_results <- do.call(rbind, results_list)
        all_results$Comparison <- rep(names(results_list), each = length(values$pairwise_results$time_points))
        
        write.csv(all_results, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No pairwise results available"), file, row.names = FALSE)
      }
    }
  )

  # Export cluster membership
  output$export_cluster_membership_csv <- downloadHandler(
    filename = function() paste0("cluster_membership_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$clustering_results)) {
        membership_df <- data.frame(
          Subject_ID = 1:length(values$clustering_results$cluster_assignments),
          Cluster = values$clustering_results$cluster_assignments
        )

        # Add group labels if available
        if(!is.null(values$group_labels)) {
          membership_df$Group <- values$group_labels
        }

        write.csv(membership_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No clustering results available"), file, row.names = FALSE)
      }
    }
  )

  # Export cluster mean functions
  output$export_cluster_means_csv <- downloadHandler(
    filename = function() paste0("cluster_means_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$clustering_results)) {
        means_df <- as.data.frame(values$clustering_results$cluster_means)

        # Use time labels if available
        if(!is.null(values$time_labels) && length(values$time_labels) == ncol(means_df)) {
          colnames(means_df) <- values$time_labels
        } else {
          colnames(means_df) <- paste0("T", 1:ncol(means_df))
        }

        # Add cluster ID column
        means_df <- cbind(Cluster = 1:nrow(means_df), means_df)

        write.csv(means_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No clustering results available"), file, row.names = FALSE)
      }
    }
  )

  # Export cluster statistics
  output$export_cluster_stats_csv <- downloadHandler(
    filename = function() paste0("cluster_statistics_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$clustering_results)) {
        r <- values$clustering_results

        stats_df <- data.frame(
          Cluster = 1:r$k,
          Size = r$cluster_sizes,
          Percentage = round(100 * r$cluster_sizes / sum(r$cluster_sizes), 2),
          Within_SS = r$wcss_per_cluster,
          Avg_Within_SS = r$wcss_per_cluster / r$cluster_sizes
        )

        # Add overall statistics
        overall_stats <- data.frame(
          Metric = c("Total_SS", "Between_SS", "Within_SS", "R_Squared",
                     "Avg_Silhouette", "Calinski_Harabasz"),
          Value = c(r$total_ss, r$between_ss, r$total_wcss, r$r_squared,
                    ifelse(is.na(r$silhouette_width), NA, r$silhouette_width),
                    r$ch_index)
        )

        # Write both tables to separate sheets would require xlsx package
        # For CSV, concatenate with a separator
        write.csv(stats_df, file, row.names = FALSE)
        write("", file, append = TRUE)
        write("Overall Statistics:", file, append = TRUE)
        write.table(overall_stats, file, append = TRUE, sep = ",",
                    row.names = FALSE, col.names = TRUE)
      } else {
        write.csv(data.frame(Message = "No clustering results available"), file, row.names = FALSE)
      }
    }
  )

  # Export silhouette data
  output$export_silhouette_csv <- downloadHandler(
    filename = function() paste0("silhouette_data_", Sys.Date(), ".csv"),
    content = function(file) {
      if(!is.null(values$clustering_results) &&
         !is.null(values$clustering_results$silhouette_data)) {
        sil_data <- values$clustering_results$silhouette_data

        sil_df <- data.frame(
          Subject_ID = 1:nrow(sil_data),
          Cluster = sil_data[, 1],
          Neighbor = sil_data[, 2],
          Silhouette_Width = sil_data[, 3]
        )

        # Add group labels if available
        if(!is.null(values$group_labels)) {
          sil_df$Group <- values$group_labels
        }

        write.csv(sil_df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No silhouette data available"), file, row.names = FALSE)
      }
    }
  )

  # Export cluster-group composition
  output$export_cluster_group_csv <- downloadHandler(
    filename = function() {
      group_var_name <- get_cluster_group_var_name()
      paste0("cluster_", group_var_name, "_composition_", Sys.Date(), ".csv")
    },
    content = function(file) {
      if(!is.null(values$clustering_results) && !is.null(values$group_labels)) {
        clusters <- values$clustering_results$cluster_assignments
        groups <- get_cluster_group_labels()
        group_var_name <- get_cluster_group_var_name()

        # Create contingency table
        cont_table <- table(Cluster = clusters, Group = groups)

        # Calculate percentages for each cluster
        cluster_pcts <- prop.table(cont_table, margin = 1) * 100

        # Create export dataframe
        export_df <- data.frame(Cluster = rownames(cont_table))

        # Add metadata row with group variable name
        attr(export_df, "group_variable") <- group_var_name

        # Add count and percentage columns for each group
        for(g in colnames(cont_table)) {
          export_df[[paste0(g, "_Count")]] <- cont_table[, g]
          export_df[[paste0(g, "_Percent")]] <- round(cluster_pcts[, g], 2)
        }

        # Add total column
        export_df$Total <- rowSums(cont_table)

        # Add group variable name as comment in first row
        write.csv(export_df, file, row.names = FALSE)

        # Append metadata
        cat(paste0("\n# Group Variable: ", group_var_name, "\n"), file = file, append = TRUE)
      } else {
        write.csv(data.frame(Message = "No group composition data available"), file, row.names = FALSE)
      }
    }
  )

  # Export smoothed curves - Wide format
  output$export_smoothed_csv <- downloadHandler(
    filename = function() paste0("smoothed_curves_", Sys.Date(), ".csv"),
    content = function(file) {
      tryCatch({
        if(!is.null(values$smooth_data)) {
          # Export smooth_data directly (already smoothed curves)
          df_export <- as.data.frame(values$smooth_data)
          
          # Use original time labels directly (no interpolation!)
          if(!is.null(values$time_labels) && length(values$time_labels) == ncol(values$smooth_data)) {
            colnames(df_export) <- values$time_labels
          } else {
            colnames(df_export) <- paste0("T", 1:ncol(df_export))
          }
          
          # Add subject IDs
          df_export <- cbind(Subject = 1:nrow(df_export), df_export)
          
          # Add group labels if available
          if(!is.null(values$group_labels) && length(values$group_labels) == nrow(df_export)) {
            df_export <- cbind(Group = values$group_labels, df_export)
          }
          
          write.csv(df_export, file, row.names = FALSE)
          cat("Successfully exported smoothed curves (wide format) to:", file, "\n")
          cat("Exported", nrow(df_export), "subjects with", ncol(values$smooth_data), "time points\n")
          
        } else {
          write.csv(data.frame(Message = "No smoothed data available. Please apply smoothing first."), 
                    file, row.names = FALSE)
          cat("No smoothed data available for export\n")
        }
      }, error = function(e) {
        cat("Error in export_smoothed_csv:", e$message, "\n")
        write.csv(data.frame(Error = paste("Export failed:", e$message)), 
                  file, row.names = FALSE)
      })
    }
  )
  
  # Export smoothed curves - Long format
  output$export_smoothed_long_csv <- downloadHandler(
    filename = function() paste0("smoothed_curves_long_", Sys.Date(), ".csv"),
    content = function(file) {
      tryCatch({
        if(!is.null(values$smooth_data)) {
          n_subjects <- nrow(values$smooth_data)
          n_time <- ncol(values$smooth_data)
          
          # Use original time labels directly (no interpolation!)
          if(!is.null(values$time_labels) && length(values$time_labels) == n_time) {
            time_labels_use <- values$time_labels
          } else {
            time_labels_use <- 1:n_time
          }
          
          # Create normalized time grid
          time_normalized <- seq(0, 1, length.out = n_time)
          
          # Convert to long format
          df_long <- data.frame(
            Subject = rep(1:n_subjects, each = n_time),
            Time = rep(time_labels_use, times = n_subjects),
            Time_Normalized = rep(time_normalized, times = n_subjects),
            Value = as.vector(t(values$smooth_data))
          )
          
          # Add group labels if available
          if(!is.null(values$group_labels) && length(values$group_labels) == n_subjects) {
            df_long$Group <- rep(values$group_labels, each = n_time)
            # Reorder columns
            df_long <- df_long[, c("Subject", "Group", "Time", "Time_Normalized", "Value")]
          }
          
          write.csv(df_long, file, row.names = FALSE)
          cat("Successfully exported smoothed curves (long format) to:", file, "\n")
          cat("Exported", n_subjects, "subjects ×", n_time, "time points =", nrow(df_long), "rows\n")
          
        } else {
          write.csv(data.frame(Message = "No smoothed data available. Please apply smoothing first."), 
                    file, row.names = FALSE)
          cat("No smoothed data available for export\n")
        }
      }, error = function(e) {
        cat("Error in export_smoothed_long_csv:", e$message, "\n")
        write.csv(data.frame(Error = paste("Export failed:", e$message)), 
                  file, row.names = FALSE)
      })
    }
  )
  
  output$export_plots <- downloadHandler(
    filename = function() paste0("all_plots_", Sys.Date(), ".pdf"),
    content = function(file) {
      pdf(file, width = 10, height = 8)
      dance_base_plot_style(input$plot_style %||% "legacy")   # "Plot style" (display only)
      
      if(!is.null(values$data)) {
        plot(1:10, main = "Plots export not fully implemented")
        text(5, 5, "Export functionality to be implemented", cex = 2)
      }
      
      dev.off()
    }
  )
  
  output$export_fanova_plots <- downloadHandler(
    filename = function() paste0("fanova_plots_", Sys.Date(), ".pdf"),
    content = function(file) {
      pdf(file, width = 10, height = 8)
      # the figures follow the "Plot style" chosen in the sidebar (display only)
      sc <- dance_base_plot_style(input$plot_style %||% "legacy")
      
      if(!is.null(values$fanova_results)) {
        res <- values$fanova_results
        par(mfrow = c(2, 2))
        
        matplot(res$time_points, res$group_means, type = "l", 
                col = sc(1:res$n_groups), lwd = 2,
                xlab = "Time", ylab = "Value",
                main = "Group Mean Functions")
        legend("topright", legend = res$groups, col = sc(1:res$n_groups), lty = 1, lwd = 2)
        
        plot(res$time_points, res$F_stat, type = "l", col = sc("blue"), lwd = 2,
             xlab = "Time", ylab = "F-statistic",
             main = "Pointwise F-statistics")
        
        plot(res$time_points, res$p_values_adjusted, type = "l", col = sc("darkgreen"), lwd = 2,
             xlab = "Time", ylab = "p-value", log = "y",
             main = "Adjusted p-values")
        
        plot(res$time_points, res$eta_squared, type = "l", col = sc("purple"), lwd = 2,
             xlab = "Time", ylab = "η²",
             main = "Effect Size (η²)")
      }
      
      dev.off()
    }
  )
  
  output$export_pairwise_plots <- downloadHandler(
    filename = function() paste0("pairwise_plots_", Sys.Date(), ".pdf"),
    content = function(file) {
      pdf(file, width = 10, height = 8)
      sc <- dance_base_plot_style(input$plot_style %||% "legacy")   # "Plot style" (display only)
      
      if(!is.null(values$pairwise_results)) {
        par(mfrow = c(2, 2))
        
        for(pair_name in values$pairwise_results$pair_names[1:min(4, length(values$pairwise_results$pair_names))]) {
          pair_result <- values$pairwise_results$results[[pair_name]]
          time_points <- values$pairwise_results$time_points
          
          plot(time_points, pair_result$mean_diff, type = "l", col = sc("blue"), lwd = 2,
               xlab = "Time", ylab = "Mean Difference",
               main = pair_name)
          abline(h = 0, lty = 2, col = sc("black"))
          
          lines(time_points, pair_result$ci_lower, col = sc("lightblue"), lty = 2)
          lines(time_points, pair_result$ci_upper, col = sc("lightblue"), lty = 2)
        }
      }
      
      dev.off()
    }
  )
  
  # ============================================================================
  # ANALYSIS CODE GENERATION
  # ============================================================================
  # Generate reproducible R code for all performed analyses

  generate_analysis_code <- function(full = TRUE) {
    # Generate comprehensive R code for reproducing the analysis
    # Args:
    #   full: If TRUE, generate complete code; if FALSE, generate preview (truncated)

    code_lines <- c()

    # Helper to add lines
    add <- function(...) {
      code_lines <<- c(code_lines, paste0(...))
    }

    add("# =============================================================================")
    add("# FUNCTIONAL DATA ANALYSIS - REPRODUCIBLE CODE")
    add("# Generated from DANCE")
    add("# Date: ", Sys.Date())
    # where the data came from; the data themselves are written below as values
    if (!is.null(values$data_source$file))
      add("# Data: ", values$data_source$file,
          if (!is.null(values$data_source$sheet)) paste0(", sheet \"", values$data_source$sheet, "\"") else "",
          " (the values are written into this script; the file is not read)")
    add("# =============================================================================")
    add("#")
    # AUDIT (P2.2): a script that names no versions is not reproducible, it is
    # only re-runnable. The estimators below come from fda and mgcv, both
    # of which change across releases. The environment this analysis actually ran
    # in is stamped here and CHECKED at the top of the script, so a rerun that
    # would silently produce different numbers says so instead.
    add("# THE ENVIRONMENT THIS ANALYSIS RAN IN")
    add("#   ", R.version.string)
    .pk <- c("fda", "mgcv", "fda.usc", "minpack.lm", "cluster", "effectsize",
             "ggplot2", "plotly", "dplyr")
    .have <- character(0)
    for (.p in .pk) {
      .v <- tryCatch(as.character(utils::packageVersion(.p)), error = function(e) NA_character_)
      if (!is.na(.v)) { add(sprintf("#   %-12s %s", .p, .v)); .have <- c(.have, sprintf('%s = "%s"', .p, .v)) }
    }
    add("# =============================================================================")
    add("")
    add("# Re-running under different package versions can change these numbers.")
    add("# This reports any that differ; it does not stop the script.")
    add(sprintf("dance_recorded_versions <- c(%s)", paste(.have, collapse = ", ")))
    add("dance_check_env <- function(recorded) {")
    add("  now <- vapply(names(recorded), function(p)")
    add("    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_),")
    add("    character(1))")
    add("  diff <- which(!is.na(now) & now != recorded)")
    add("  if (length(diff)) {")
    add("    message('NOTE: package versions differ from the run that produced these results:')")
    add("    for (i in diff) message(sprintf('  %-12s recorded %s, installed %s',")
    add("                                    names(recorded)[i], recorded[i], now[i]))")
    add("  }")
    add("  miss <- names(recorded)[is.na(now)]")
    add("  if (length(miss)) message('NOTE: not installed: ', paste(miss, collapse = ', '))")
    add("  invisible(NULL)")
    add("}")
    add("dance_check_env(dance_recorded_versions)")
    add("")
    add("# EFFECT SIZES come from the effectsize package (without it they are NA):")
    add("# partial eta-squared from each F or t and its df (approximate for a Welch or")
    add("# mixed-model test), Cohen's d (pooled SD; d_z when paired), rank")
    add("# epsilon-squared for Kruskal-Wallis, bias-adjusted Cramér's V for a table.")
    add("# 95% intervals. Size words (conventions, not properties of the data):")
    for (.r in c("eta2", "d", "V")) add("#   ", DANCE_ES_RULES_TEXT[[.r]])
    add("")

    # ---- Kernel emission with its dependency closure --------------------
    #
    # AUDIT (P3.5). Sections 7, 10 and 11 write the app's own estimators into
    # the script with deparse(), so that the exported code IS the
    # implementation and cannot drift from it. That guarantee stopped at the
    # top-level function: the emitted bodies call the app's own helpers, and
    # the script defined none of them. Measured on this build, the closure is
    #   perform_functional_anova -> dance_l2_norm
    #   perform_rm_fanova        -> dance_l2_norm, dance_rmfanova_global, dance_rm_design
    #   fit_cosinor              -> 11 helpers, via fit_cosinor_nonlinear
    # so the exported cosinor script died at "could not find function
    # dance_r_squared" on the first subject, and the fANOVA script at
    # dance_l2_norm. A script that stops on line one is not a reproducibility
    # guarantee; it is a claim of one.
    #
    # The closure is computed HERE, at export time, from the live function
    # objects via codetools::findGlobals -- not from a hand-maintained list,
    # which is the thing that went stale in the first place. Adding a helper
    # call to any kernel automatically adds its definition to the export.
    # environment() here would be this call's own frame, in which nothing is
    # defined; the app's helpers live in the environment the generator was
    # DEFINED in, i.e. the server function environment app.R sources into.
    kernel_env  <- environment(generate_analysis_code)
    emitted_fns <- character(0)

    # A name counts as "the app's own" when it resolves to a function whose
    # enclosing environment is this server environment -- which is exactly how
    # app.R sources server/*.R. Base and package functions are excluded by the
    # same test, so library() calls still cover them.
    dance_is_app_fn <- function(nm) {
      o <- tryCatch(get0(nm, envir = kernel_env, inherits = TRUE),
                    error = function(e) NULL)
      is.function(o) && !is.null(environment(o)) &&
        identical(environment(o), kernel_env)
    }

    # The names a function refers to: codetools::findGlobals when it is
    # installed (it ships with R as a recommended package), otherwise every
    # symbol in the body and the default arguments. That is a superset, and
    # the tests around it keep only the app's own objects, so an extra name
    # costs nothing; without the fallback a missing codetools emitted the
    # requested function alone and the script died at its first helper.
    dance_globals_of <- function(obj) {
      g <- if (requireNamespace("codetools", quietly = TRUE))
        tryCatch(codetools::findGlobals(obj, merge = TRUE), error = function(e) NULL) else NULL
      if (is.null(g))
        g <- unique(c(all.names(body(obj)),
                      unlist(lapply(as.list(formals(obj)), function(x)
                        if (is.language(x)) all.names(x) else character(0)))))
      g
    }

    # An app CONSTANT a kernel reads (DANCE_TRAJ_TRENDS and the like): written
    # out as its value, since emitting functions alone left them undefined.
    dance_is_app_const <- function(nm) {
      if (!grepl("^DANCE_", nm) || !exists(nm, envir = kernel_env, inherits = FALSE)) return(FALSE)
      o <- get(nm, envir = kernel_env, inherits = FALSE)
      !is.function(o) && (is.atomic(o) || (is.list(o) && all(vapply(o, is.atomic, logical(1)))))
    }
    emitted_consts <- character(0)

    # Post-order: a helper is emitted before anything that calls it.
    dance_fn_order <- function(nm, seen = character(0), stack = character(0)) {
      if (nm %in% seen || nm %in% stack) return(seen)
      stack <- c(stack, nm)
      obj <- tryCatch(get(nm, envir = kernel_env), error = function(e) NULL)
      if (!is.function(obj)) return(seen)
      for (d in Filter(dance_is_app_fn, dance_globals_of(obj))) seen <- dance_fn_order(d, seen, stack)
      c(seen, nm)
    }

    emit_kernel <- function(nm) {
      for (f in dance_fn_order(nm)) {
        if (f %in% emitted_fns) next
        obj <- tryCatch(get(f, envir = kernel_env), error = function(e) NULL)
        if (!is.function(obj)) next
        for (cn in setdiff(Filter(dance_is_app_const, dance_globals_of(obj)), emitted_consts)) {
          emitted_consts <<- c(emitted_consts, cn)
          add(cn, " <- ", paste(deparse(get(cn, envir = kernel_env, inherits = FALSE)), collapse = "\n"))
          add("")
        }
        emitted_fns <<- c(emitted_fns, f)
        # Non-syntactic names (the app defines `%||%` this way) need backticks
        # on the left of the assignment or the emitted script does not parse.
        lhs <- if (identical(f, make.names(f))) f else paste0("`", f, "`")
        add(paste(lhs, "<-", paste(deparse(obj), collapse = "\n")))
        add("")
      }
    }

    # P18.2: one way to write a literal vector into the script. deparse() is what
    # this generator already uses for functions, and it round-trips a character
    # or numeric vector exactly, including the NAs a covariate can carry.
    dance_export_vec <- function(x) {
      if (is.null(x)) return("NULL")
      if (is.factor(x)) x <- as.character(x)
      paste(deparse(x, width.cutoff = 500), collapse = "\n")
    }

    # fit_cosinor_nonlinear uses %||%, which app.R defines outside any of the
    # emitted functions, so findGlobals cannot reach it. Define it once here.
    add("# The app's null-coalescing operator, used by the estimators below.")
    add('if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a')
    add("")

    # ---- SECTION 1: LIBRARIES ----
    add("# -----------------------------------------------------------------------------")
    add("# 1. LOAD REQUIRED LIBRARIES")
    add("# -----------------------------------------------------------------------------")
    add("library(fda)        # Functional data analysis")
    add("library(mgcv)       # GAM smoothing with REML")
    add("library(ggplot2)    # Plotting")
    add("library(dplyr)      # Data manipulation")

    # P3.5: the repeated-measures kernel calls dance_rmfanova_global(), which
    # calls rmfanova::. It is only reached when run_global_test is TRUE, but
    # the script should say so rather than fail at that line.
    if(!is.null(values$fanova_results) && !is.null(values$fanova_results$design) &&
       values$fanova_results$design == "within") {
      add("# rmfanova is needed ONLY if you set run_global_test = TRUE below.")
      add("# The pointwise procedure does not use it.")
      add("if (!requireNamespace('rmfanova', quietly = TRUE))")
      add("  message('NOTE: rmfanova is not installed; the global RM test will be skipped.')")
    }

    if(!is.null(values$clustering_results)) {
      add("library(cluster)    # Clustering diagnostics")
      add("library(fda.usc)    # Functional clustering")
    }
    # P3.5: fit_cosinor_nonlinear() calls minpack.lm::nlsLM and nls.lm, and it
    # is now emitted whenever the cosinor kernel is (it is in fit_cosinor's
    # dependency closure), not only for the exp_sat trend.
    if(!is.null(values$harmonic_model)) {
      add("library(minpack.lm) # Robust non-linear fits used by the cosinor kernel")
    }
    add("")

    # ---- SECTION 2: DATA LOADING ----
    add("# -----------------------------------------------------------------------------")
    add("# 2. LOAD AND PREPARE DATA")
    add("# -----------------------------------------------------------------------------")

    if(!is.null(values$data)) {
      n_subj <- nrow(values$data)
      n_time <- ncol(values$data)

      add("# Data dimensions: ", n_subj, " subjects x ", n_time, " time points")
      add("")
      add("# Load your data (replace with your actual file path)")
      add("# The data should be a matrix with subjects in rows and time points in columns")
      add("#")
      add("# P3.8: if an object called dance_input_data is already in the session,")
      add("# the script uses it instead of reading the file. That is how")
      add("# tests/export_roundtrip_test.R runs this script against the same data")
      add("# the app used and checks the numbers agree; it changes nothing for a")
      add("# normal run, where no such object exists.")
      add("if (exists('dance_input_data')) {")
      add("  data_matrix <- as.matrix(dance_input_data)")
      add("} else {")
      add("  data_matrix <- as.matrix(read.csv('your_data.csv', row.names = 1))")
      # The participant/group selection made on the Data Import tab. The script
      # carries the rows that were analysed, so a file holding every imported
      # curve is cut down to the same set rather than analysed whole.
      fr_x <- values$import_full
      if (!is.null(fr_x) && !dance_filter_is_empty(values$row_filter) &&
          !is.null(values$row_index)) {
        # row_index numbers rows of the imported frame, which can hold rows the
        # import step dropped (all missing), so the frame's size -- not the
        # number of curves in it -- is what a whole file is recognised by
        n_full <- if (!is.null(values$uploaded_data)) nrow(values$uploaded_data) else nrow(fr_x$data)
        fk_x <- dance_filter_keep(fr_x, values$row_filter$excluded_ids %||% character(0),
                                  values$row_filter$excluded_levels %||% list())
        add("  # Participant/group selection made on the Data Import tab:")
        for (ln in dance_filter_describe(fr_x, fk_x, values$row_filter))
          add("  #   ", trimws(ln))
        add("  # The rows analysed, numbered as rows of the imported (subjects-in-rows) data.")
        add("  # If your file holds every imported curve, it is reduced to these:")
        add("  analysed_rows <- c(")
        ri <- as.integer(values$row_index)
        for (ci in split(seq_along(ri), ceiling(seq_along(ri) / 20)))
          add("    ", paste(ri[ci], collapse = ", "), if (max(ci) < length(ri)) "," else "")
        add("  )")
        add("  if (nrow(data_matrix) == ", n_full, ") data_matrix <- data_matrix[analysed_rows, , drop = FALSE]")
      }
      add("}")
      add("")
      # The cosinor always fits the observations as imported, and the regression
      # does when nothing was smoothed; both sections read them as raw_data,
      # which was never defined -- so they stopped at their first line.
      add("# The observations as imported, before any smoothing")
      add("raw_data <- data_matrix")
      add("")
      add("# Number of subjects and time points")
      add("n_subjects <- nrow(data_matrix)  # ", n_subj)
      add("n_time <- ncol(data_matrix)      # ", n_time)
      add("")
      add("# Create normalized time grid [0, 1]")
      add("time_points <- seq(0, 1, length.out = n_time)")
      add("")

      # Time labels if available
      if(!is.null(values$time_labels)) {
        time_labels_str <- paste0("c('", paste(head(values$time_labels, 5), collapse = "', '"),
                                  if(length(values$time_labels) > 5) "', ..." else "'", ")")
        add("# Original time labels: ", time_labels_str)
        add("")
      }

      # Group labels
      if(!is.null(values$group_labels)) {
        groups <- levels(values$group_labels)
        group_counts <- table(values$group_labels)
        add("# Group structure")
        # P3.8: the group vector used to be truncated to ten entries with a
        # literal ", ..." pasted in, which does not parse and, when it did,
        # described a different design from the one analysed. Emit all of it.
        add("group_labels <- factor(c(")
        gl <- as.character(values$group_labels)
        for (ci in split(seq_along(gl), ceiling(seq_along(gl) / 12))) {
          # a missing group stays missing (NA), not a group called 'NA'
          add("  ", paste(ifelse(is.na(gl[ci]), "NA", paste0("'", gl[ci], "'")), collapse = ", "),
              if (max(ci) < length(gl)) "," else "")
        }
        add("))")
        add("# Groups: ", paste(names(group_counts), " (n=", group_counts, ")", sep = "", collapse = ", "))
        add("")
      }

      # P3.8: the repeated-measures design vectors. Section 7's within branch
      # called perform_rm_fanova(fd_obj, subject_id, rm_factor, ...) with
      # neither of those objects ever defined in the script.
      fr <- values$fanova_results
      if(!is.null(fr) && identical(fr$design, "within") &&
         !is.null(fr$subject_id) && !is.null(fr$rm_factor)) {
        add("# Repeated-measures design (one entry per curve, in data_matrix row order)")
        for (nm in c("subject_id", "rm_factor")) {
          v <- as.character(fr[[nm]])
          add(nm, " <- c(")
          for (ci in split(seq_along(v), ceiling(seq_along(v) / 12)))
            add("  ", paste0("'", v[ci], "'", collapse = ", "),
                if (max(ci) < length(v)) "," else "")
          add(")")
        }
        add("rm_factor <- factor(rm_factor)")
        add("")
      }

      # P3.8: the scalar covariates. Section 11 (FoSR) indexed `covariates`,
      # which the script never defined either.
      if(!is.null(values$covariates) && !is.null(values$reg_model)) {
        cv <- values$covariates
        add("# Scalar covariates (subjects in rows, same order as data_matrix)")
        add("if (exists('dance_input_covariates')) {")
        add("  covariates <- as.data.frame(dance_input_covariates)")
        add("} else {")
        add("  covariates <- data.frame(")
        for (j in seq_along(cv)) {
          col <- cv[[j]]
          lit <- if (is.numeric(col))
            paste(signif(col, 10), collapse = ", ")
          else
            paste0("'", as.character(col), "'", collapse = ", ")
          add(sprintf("    `%s` = %s(c(%s))%s", names(cv)[j],
                      if (is.numeric(col)) "as.numeric" else "factor",
                      lit, if (j < length(cv)) "," else ""))
        }
        add("    , stringsAsFactors = FALSE)")
        add("}")
        add("")
      }
    }

    # ---- SECTION 3: SMOOTHING ----
    # Only with curves selected at Data Import (an FMER model of a long table
    # has none, and the steps below all start from the curve matrix).
    if (!is.null(values$data)) {
    add("# -----------------------------------------------------------------------------")
    add("# 3. SMOOTHING / FUNCTIONAL DATA OBJECT CREATION")
    add("# -----------------------------------------------------------------------------")

    if(!is.null(values$smooth_fit_metrics)) {
      metrics <- values$smooth_fit_metrics
      # THE APP'S OWN SMOOTHING, through dance_smooth_curves() and the axis and
      # basis helpers it uses (server/04_helpers_fd.R): the B-spline or Fourier
      # basis, the cycle of a Fourier basis, the real-time axis, the per-curve
      # fits that fill the gaps, the held ends and the bounds. The script used to
      # retype a simpler smooth (every curve at once on 0-1), so a cyclic or a
      # real-time run, or any run with missing values, was not reproducible.
      st <- metrics$settings %||% list(
        method = input$smooth_method %||% "auto",
        nb = dance_smoothing_nbasis(input, ncol(values$data)),
        lambda = if (identical(input$smooth_method, "manual")) 10^(-(input$smooth_factor %||% 1)) else NA_real_,
        use_real_time = isTRUE(input$use_real_time), cyclic = isTRUE(input$is_cyclic),
        allow_extrapolation = isTRUE(input$allow_extrapolation),
        bounds = if (isTRUE(input$constrain_bounds)) c(input$min_bound, input$max_bound) else NULL)
      smooth_method <- st$method
      for (k in c("dance_smoothing_axis_from", "dance_smoothing_basis", "dance_smooth_curves"))
        emit_kernel(k)
      add("# Smoothing method: ", switch(smooth_method,
          none = "none (each curve is its data points joined by straight lines)",
          auto = "automatic: lambda chosen by GCV (dance_auto_lambda), the app's own search",
          manual = sprintf("manual, lambda = %s", format(st$lambda, digits = 6))))
      add("# Basis: ", if (isTRUE(st$cyclic)) sprintf("Fourier (cyclic), %s functions, one cycle = %s %s (%s)",
                                                       metrics$n_basis %||% "--",
                                                       format(signif(metrics$cyclic_period, 6)),
                                                       if (isTRUE(st$use_real_time)) "h" else "columns",
                                                       metrics$cyclic_period_source %||% "")
                   else if (identical(smooth_method, "none")) "order-2 B-spline, a knot at every time point"
                   else sprintf("B-spline, %s functions", st$nb))
      add("# Time axis: ", if (isTRUE(st$use_real_time)) "real clock time (hours from the column names)" else "column index")
      if (!identical(smooth_method, "none"))
        add("# Outside each curve's observed range: ",
            if (isTRUE(st$allow_extrapolation)) "carried by the fitted curve" else "held flat at its first/last observation",
            if (length(st$bounds) == 2L) sprintf("; values clamped to [%s, %s]", st$bounds[1], st$bounds[2]) else "")
      add("time_labels <- ", dance_export_vec(values$time_labels))
      add("smoothing_axis <- dance_smoothing_axis_from(time_labels, ncol(data_matrix),")
      add("                                            use_real_time = ", isTRUE(st$use_real_time),
          ", cyclic = ", isTRUE(st$cyclic), ")")
      add("basis <- dance_smoothing_basis(smoothing_axis, ", as.integer(st$nb), ", \"", smooth_method, "\")")
      add("smoothing <- dance_smooth_curves(data_matrix, smoothing_axis, basis, \"", smooth_method, "\",")
      add("                                 lambda = ", if (identical(smooth_method, "manual")) sprintf("%.17g", st$lambda) else "NULL",
          ", allow_extrapolation = ", isTRUE(st$allow_extrapolation), ",")
      add("                                 bounds = ", dance_export_vec(st$bounds), ")")
      if (identical(smooth_method, "auto"))
        add("cat('GCV-selected lambda:', smoothing$lambda, '(app: ", sprintf("%.10g", st$lambda), ")\\n')")
      add("fd_obj <- smoothing$fd_obj")
      if (!identical(smooth_method, "none")) add("lambda <- smoothing$lambda")
      add("# the smoothed curves at the observed times, as the app's analyses read them")
      add("smooth_curves <- smoothing$smooth_mat")
      add("")

      if (!identical(smooth_method, "none")) {
      # Fit statistics
      add("# Smoothing fit statistics in the app:")
      add("#   Mean R²: ", sprintf("%.4f", metrics$mean_r_squared),
          " (SD: ", sprintf("%.4f", metrics$sd_r_squared), ")")
      add("#   Mean RMSE: ", sprintf("%.4f", metrics$mean_rmse),
          " (SD: ", sprintf("%.4f", metrics$sd_rmse), ")")
      add("")
      }
    } else if (!is.null(values$fd_obj)) {
      # NO SMOOTHING STEP, BUT AN ANALYSIS RAN: the app then built its curves
      # as the data points joined by straight lines (dance_ensure_fd_obj), and
      # the script must build the same curves. It used to fit a 20-basis GCV
      # smooth here instead, so every functional analysis it reran was on
      # different curves from the app's.
      add("# No smoothing step was applied in the app: each curve is its data points")
      add("# joined by straight lines (an order-2 B-spline basis with a knot at every")
      add("# time point), the representation the app's analyses used.")
      emit_kernel("dance_fd_no_smoothing")
      add("fd_obj <- dance_fd_no_smoothing(data_matrix, time_points)")
      add("")
    } else {
      # P3.5b: this fallback carried the same false label as the auto branch --
      # "# REML optimization" on lambda = 0, which is the UNPENALISED fit.
      # smooth.basis() neither searches for lambda nor uses REML.
      add("# No smoothing had been applied in the app when this was exported.")
      add("# Starting point, with lambda selected by GCV the way the app selects it:")
      add("n_basis <- 20")
      add("basis <- create.bspline.basis(rangeval = c(0, 1), nbasis = n_basis)")
      emit_kernel("dance_auto_lambda")
      add("lambda <- dance_auto_lambda(data_matrix, time_points, basis)$lambda")
      add("cat('GCV-selected lambda:', lambda, '\\n')")
      add("fd_par <- fdPar(basis, Lfdobj = 2, lambda = lambda)")
      add("smooth_result <- smooth.basis(time_points, t(data_matrix), fd_par)")
      add("fd_obj <- smooth_result$fd")
      add("")
    }

    if (is.null(values$smooth_fit_metrics)) {
      add("# Evaluate smoothed curves")
      add("smooth_curves <- eval.fd(time_points, fd_obj)")
      add("smooth_curves <- t(smooth_curves)  # Back to subjects x time format")
      add("")
    }
    }   # curves selected

    # ---- SECTION 4: TIME WARPING ----
    if(!is.null(values$warping_results)) {
      add("# -----------------------------------------------------------------------------")
      add("# 4. TIME WARPING / CURVE REGISTRATION")
      add("# -----------------------------------------------------------------------------")

      warp_method <- values$warping_results$method
      add("# Warping method: ", warp_method)
      add("")

      # AUDIT (P11.1): this block used to write the registration algorithms out
      # with add("..."), by hand, and the hand-written copy had not been touched
      # since before P0.8. Measured, live estimator against exported script, on
      # a periodic profile with known displacements: the export recovered about
      # a twelfth of each shift and REVERSED ITS SIGN (0.05 -> +0.0050 where the
      # app gives -0.0505), because it still carried the 0.1 and 0.5 attenuation
      # constants and had no periodic branch at all; registered curves differed
      # by up to 2.17 on curves of range +/-1.4. The parametric copy was the
      # pre-P4.1 code: on curves needing NO warping it pinned the quadratic
      # family at the range boundary and deformed the time axis by 0.4999 of the
      # domain (the app gives 0.0003), and the `logistic` family the UI offers
      # was missing from its switch entirely, so it silently fell through to the
      # identity. The landmark branch emitted a comment and no code, leaving
      # `registered_curves` undefined for the lines below to use.
      #
      # So "Export R code" did not reproduce the analysis for ANY of the three
      # methods. The generator has had the right machinery all along --
      # emit_kernel() deparses the app's own function objects and pulls in their
      # helper closure via codetools::findGlobals -- and sections 7, 10 and 11
      # use it. This section could not, because the kernels were buried inside
      # server/40_fpca.R. They now live in server/05_helpers_warp.R as pure
      # top-level functions, so the exported script gets the REAL estimator and
      # the two cannot drift apart again.
      add("# The registration kernel below is the app's own function, written out")
      add("# by deparse(). It is not a re-implementation: there is exactly one")
      add("# definition (server/05_helpers_warp.R) and this is it.")
      add("")

      if(warp_method == "linear_shift") {
        periodic <- if(!is.null(input$periodic_shift)) input$periodic_shift else FALSE
        allow_dilation <- if(!is.null(input$allow_dilation)) input$allow_dilation else FALSE
        dilation_range <- if(!is.null(input$dilation_range)) input$dilation_range else c(0.95, 1.05)
        reference <- if(!is.null(input$shift_reference)) input$shift_reference else "mean"

        add("# Linear shift alignment. Settings used for the reported analysis:")
        add("#   Reference: ", reference)
        add("#   Periodic: ", periodic)
        add("#   Allow dilation: ", allow_dilation)
        add("")
        emit_kernel("linear_shift_alignment")
        add("warp_result <- linear_shift_alignment(fd_obj,")
        add("                                      periodic = ", periodic, ",")
        add("                                      allow_dilation = ", allow_dilation, ",")
        add("                                      dilation_range = c(", dilation_range[1],
            ", ", dilation_range[2], "),")
        add("                                      reference = '", reference, "',")
        add("                                      time_points = time_points)")
        add("registered_curves <- warp_result$registered_curves")
        add("shifts <- warp_result$shifts")
        add("")

      } else if(warp_method == "parametric") {
        family <- if(!is.null(input$parametric_family)) input$parametric_family else "power"
        param_range <- if(!is.null(input$param_range)) input$param_range else c(0.5, 2)
        symmetric <- if(!is.null(input$symmetric_warp)) input$symmetric_warp else FALSE

        add("# Parametric alignment. Settings used for the reported analysis:")
        add("#   Family: ", family)
        add("#   Parameter range requested: [", param_range[1], ", ", param_range[2], "]")
        add("# The kernel clamps that range to the interval on which the family is a")
        add("# strictly increasing bijection AND widens it to contain the identity, so")
        add("# 'this curve needs no warping' is always reachable. The range it")
        add("# actually used is returned in warp_result$param_range_used.")
        add("")
        emit_kernel("parametric_alignment")
        add("warp_result <- parametric_alignment(fd_obj,")
        add("                                    family = '", family, "',")
        add("                                    param_range = c(", param_range[1],
            ", ", param_range[2], "),")
        add("                                    symmetric = ", symmetric, ",")
        add("                                    time_points = time_points)")
        add("registered_curves <- warp_result$registered_curves")
        add("alpha_values <- warp_result$alpha_values")
        add("")

      } else if(warp_method == "landmark") {
        lm_pts <- values$landmark_points
        add("# Landmark alignment.")
        if(!is.null(lm_pts) && nrow(lm_pts) > 0) {
          add("# Manual landmarks, as placed in the app:")
          add("landmark_points <- data.frame(x = c(",
              paste(sprintf("%.6f", lm_pts$x), collapse = ", "), "))")
        } else {
          add("# No manual landmarks were placed, so the kernel detects them")
          add("# automatically from the sample mean curve (deterministically).")
          add("landmark_points <- NULL")
        }
        add("# Curves whose detected landmarks cross cannot define a monotone warp;")
        add("# the kernel leaves those UNREGISTERED and names them in")
        add("# warp_result$rejection_warning.")
        add("")
        emit_kernel("landmark_alignment_simple")
        add("warp_result <- landmark_alignment_simple(fd_obj, c(0.25, 0.5, 0.75),")
        add("                                         time_points,")
        add("                                         landmark_points = landmark_points)")
        add("registered_curves <- warp_result$registered_curves")
        add("if (!is.null(warp_result$rejection_warning)) warning(warp_result$rejection_warning)")
        add("")
      }

      # Warping fit statistics.
      #
      # AUDIT (P11.1): this comment block asked the summary for AIC, BIC and
      # variance_explained_by_warping. None of the three has existed since P5.2
      # and P5.3 -- the first two because no likelihood is specified for a
      # registration, the third because the pre/post dispersion change is NOT a
      # phase/amplitude decomposition and reporting it as "variance explained"
      # is the overstatement P5.3 removed. Because add() pastes its arguments,
      # sprintf("%.2f", NULL) is character(0) and paste0() of it is character(0),
      # so all three lines silently produced NOTHING rather than erroring: the
      # export had been quietly dropping them for five rounds. Fields are now
      # read with [["..."]], which does not partial-match (P6.2), and only
      # fields that exist are written.
      if(!is.null(values$warping_results$fit_statistics)) {
        stats <- values$warping_results$fit_statistics$summary
        put <- function(label, key, fmt = "%.4f", scale = 1) {
          v <- stats[[key]]
          if (!is.null(v) && length(v) == 1 && is.finite(v))
            add("#   ", label, ": ", sprintf(fmt, v * scale))
        }
        add("# Warping fit statistics (transformation magnitude, not evidence of")
        add("# improved alignment -- see the registration notes):")
        put("Mean R² (original vs registered)", "mean_r_squared")
        put("Mean RMSE", "mean_rmse")
        put("Mean correlation", "mean_correlation")
        put("Between-curve dispersion, pre-registration", "total_dispersion_pre")
        put("Between-curve dispersion, post-registration", "total_dispersion_post")
        put("Mean phase displacement", "mean_phase_displacement")
        add("#   Phase geometry: ", if (isTRUE(stats[["periodic"]])) "circular" else "linear")
        add("")
      }

      # AUDIT (P11.1): this used to re-smooth the registered curves onto a fresh
      # B-spline basis with nbasis = min(20, n_time - 2) -- the SAME duplicated
      # basis-count rule P10.2 removed from the diagnostics path, and hardcoded
      # to B-splines even when the analysis had been run on a Fourier basis, so
      # a periodic analysis was re-expanded in a non-periodic basis. The kernel
      # already returns regfd, smoothed onto fd_obj's own basis. Use it.
      add("# The kernel returns the registered curves already expressed in the")
      add("# same basis the analysis used, so there is no second smoothing step")
      add("# and no second basis rule to keep in step with the first.")
      add("reg_fd <- warp_result$regfd")
      add("")

      # each participant's warp, by group, and the amplitude/phase decomposition
      # -- the same functions the app reports them with
      ax <- dance_smoothing_axis(input, values)
      add("# Each participant's registration estimate, in the data's time units")
      emit_kernel("dance_warp_estimates")
      add("warp_ids <- if (!is.null(rownames(data_matrix))) rownames(data_matrix) else seq_len(nrow(data_matrix))")
      add(sprintf("warp_est <- dance_warp_estimates(warp_result, as.character(warp_ids), span = %s, unit = \"%s\")",
                  format(diff(ax$t_rng), digits = 15), if (isTRUE(ax$using_real_time)) "h" else "time steps"))
      add("print(warp_est)")
      if (!is.null(values$group_labels)) {
        emit_kernel("dance_warp_group_test")
        add("print(dance_warp_group_test(warp_est$estimate, group_labels,")
        add("                            circular = isTRUE(attr(warp_est, 'circular')), cycle = attr(warp_est, 'span')))")
      }
      add("# Amplitude/phase decomposition (Kneip & Ramsay 2008), where it is defined")
      emit_kernel("dance_amp_phase")
      add("print(dance_amp_phase(fd_obj, warp_result)[c('ok', 'MS.amp', 'MS.pha', 'RSQR', 'C', 'message')])")
      add("")
    }

    # ---- SECTION 4b: TIMING BETWEEN PARTICIPANTS (shape-invariant model) ----
    sm <- values$shift_model
    if (isTRUE(sm$ok)) {
      ax <- dance_smoothing_axis(input, values)
      add("# -----------------------------------------------------------------------------")
      add("# 4b. TIMING BETWEEN PARTICIPANTS: SHAPE-INVARIANT MODEL")
      add("# -----------------------------------------------------------------------------")
      add("# One common curve (natural spline), moved up or down and shifted in time per")
      add("# participant (nlme, ML); the SD of the shifts, and the likelihood ratio against")
      add("# no shifts (half the chi-square(1) tail: SD = 0 is on the boundary).")
      emit_kernel("dance_shift_model")
      add("shift_times <- c(", paste(format(ax$t_full, digits = 15), collapse = ", "), ")   # ",
          if (isTRUE(ax$using_real_time)) "hours" else "time steps")
      add("shift_fit <- dance_shift_model(data_matrix, shift_times, df = ", sm$df, ")")
      add("print(unlist(shift_fit[c('sd_shift', 'sd_shift_ci')]))")
      add("print(unlist(shift_fit$lrt)); print(shift_fit$AIC); print(shift_fit$BIC)")
      add("print(shift_fit$shifts)")
      add("")
    }

    # ---- SECTION 5: PCA ----
    if(!is.null(values$pca_results)) {
      add("# -----------------------------------------------------------------------------")
      if(!is.null(values$warping_results)) {
        add("# 5. TIME-WARPED PRINCIPAL COMPONENT ANALYSIS")
      } else {
        add("# 5. FUNCTIONAL PRINCIPAL COMPONENT ANALYSIS")
      }
      add("# -----------------------------------------------------------------------------")

      n_comp <- ncol(values$pca_results$scores)
      varprop <- values$pca_results$varprop[1:n_comp]

      add("# Number of components: ", n_comp)
      add("# Variance explained:")
      for(i in 1:min(n_comp, 5)) {
        add("#   PC", i, ": ", sprintf("%.2f%%", varprop[i] * 100),
            " (cumulative: ", sprintf("%.2f%%", sum(varprop[1:i]) * 100), ")")
      }
      add("")

      add("# Perform functional PCA (the app's dance_fpca: fda::pca.fd, then fda::varmx.pca.fd")
      add("# when a VARIMAX rotation was asked for)")
      pca_rot <- if (identical(values$pca_results$rotation, "varimax")) "varimax" else "none"
      add("# Rotation: ", if (pca_rot == "varimax")
            "VARIMAX -- the rotated components are not ordered by variance and depend on n_components"
          else "none")
      emit_kernel("dance_fpca")
      add("n_components <- ", n_comp)
      if(!is.null(values$warping_results)) {
        add("pca_results <- dance_fpca(reg_fd, n_components, \"", pca_rot, "\")")
      } else {
        add("pca_results <- dance_fpca(fd_obj, n_components, \"", pca_rot, "\")")
      }
      add("")
      add("# Extract results")
      add("scores <- pca_results$scores          # PC scores (n_subjects x n_components)")
      add("varprop <- pca_results$varprop        # Proportion of variance explained")
      add("harmonics <- pca_results$harmonics    # Functional principal components")
      add("")
      add("# View variance explained")
      add("print(round(varprop * 100, 2))")
      add("")
      add("# Plot PC loadings")
      add("par(mfrow = c(1, min(3, n_components)))")
      add("for(i in 1:min(3, n_components)) {")
      add("  plot(harmonics[i], main = paste0('PC', i, ' (', round(varprop[i]*100, 1), '%)'),")
      add("       xlab = 'Time', ylab = 'Loading')")
      add("}")
      add("")
    }

    # ---- SECTION 6: CLUSTERING ----
    if(!is.null(values$clustering_results)) {
      add("# -----------------------------------------------------------------------------")
      add("# 6. FUNCTIONAL K-MEANS CLUSTERING")
      add("# -----------------------------------------------------------------------------")

      k <- values$clustering_results$k
      add("# Number of clusters: ", k)
      add("")

      add("# Prepare data for clustering")
      if(!is.null(values$warping_results)) {
        add("fdata_obj <- fdata(t(registered_curves), argvals = time_points)")
      } else {
        add("fdata_obj <- fdata(t(eval.fd(time_points, fd_obj)), argvals = time_points)")
      }
      add("")
      add("# Perform functional k-means clustering")
      add("set.seed(123)  # For reproducibility")
      add("k_clusters <- ", k)
      add("kmeans_result <- kmeans.fd(fdata_obj, ncl = k_clusters, metric = 'L2')")
      add("")
      add("# Get cluster assignments")
      add("cluster_assignments <- kmeans_result$cluster")
      add("print(table(cluster_assignments))")
      add("")

      # Cluster x group association and its effect size (Cramér's V), on the
      # APP's cluster assignments (k-means starts at random, so a rerun above
      # can label or split the clusters differently).
      if(!is.null(values$group_labels)) {
        cg <- tryCatch(get_cluster_group_labels(), error = function(e) values$group_labels)
        add("# Cluster x group association: chi-square test and bias-adjusted Cramér's V")
        add("# (effectsize), on the clusters the app found. ", dance_es_rules_note("V"))
        emit_kernel("dance_cluster_association")
        add("app_cluster_assignments <- ", dance_export_vec(as.integer(values$clustering_results$cluster_assignments)))
        add("cluster_group_labels <- ", dance_export_vec(as.character(cg)))
        add("cluster_assoc <- dance_cluster_association(app_cluster_assignments, cluster_group_labels)")
        add("print(cluster_assoc[c('chisq', 'df', 'p', 'V', 'V_lo', 'V_hi', 'V_size')])")
        add("")
      }
      if(!is.null(values$clustering_results$r_squared)) {
        add("# Clustering fit statistics:")
        add("#   R² (variance explained): ", sprintf("%.4f", values$clustering_results$r_squared))
        add("#   Within-cluster SS: ", sprintf("%.4f", values$clustering_results$total_wcss))
        add("#   Between-cluster SS: ", sprintf("%.4f", values$clustering_results$between_ss))
      }
      add("")
    }

    # ---- SECTION 7: FUNCTIONAL ANOVA ----
    if(!is.null(values$fanova_results)) {
      add("# -----------------------------------------------------------------------------")
      add("# 7. FUNCTIONAL ANOVA")
      add("# -----------------------------------------------------------------------------")

      design <- if(!is.null(values$fanova_results$design)) values$fanova_results$design else "between"
      n_groups <- values$fanova_results$n_groups

      add("# Design type: ", if(design == "within") "Within-subjects (Repeated Measures)" else "Between-subjects")
      add("# Number of groups: ", n_groups)
      add("")

      # AUDIT (P2.1): this section used to WRITE OUT a reimplementation. For the
      # between-subjects design it emitted
      #     aov_result <- summary(aov(curves_eval[, t] ~ group_labels))
      # and took the parametric p-value, while the app runs a permutation test
      # with FDR adjustment; for repeated measures it emitted a commented
      # sketch of an rmfanova call that matches no version of that API and that
      # the app never made. So "Export analysis code" produced a script whose
      # numbers could differ from the ones on screen -- and after the P0.4
      # residual-SS correction it diverged further, because the exported aov()
      # was closer to the app's OLD behaviour than to its current one.
      #
      # The harmonic export already solved this: it deparses the actual fitting
      # function into the script, so the exported code IS the app's estimator.
      # The same pattern applies here. deparse() of the live closure cannot
      # drift from the implementation, because it is the implementation.
      add("# The estimator below is the app's own function, written out verbatim.")
      add("# It is not a reconstruction: deparse() of the live function object")
      add("# guarantees the exported script computes what the app computed.")
      add("")
      if(design == "between") {
        emit_kernel("perform_functional_anova")
        if(!is.null(values$warping_results)) {
          add("fd_to_analyze <- reg_fd")
        } else {
          add("fd_to_analyze <- fd_obj")
        }
        # THE LABELS THE TEST WAS GIVEN, one per curve: the fANOVA tab's own
        # group variable, NA where a curve has no group or is outside the
        # chosen groups (the kernel leaves those out). Written with deparse,
        # so a missing value stays missing rather than becoming a group "NA".
        fl <- values$fanova_results$labels_for_export
        if (!is.null(fl)) {
          add("# group of each curve for this test (", values$fanova_results$group_var_used %||% "group",
              "); NA = no group, or not among the groups compared")
          add("fanova_group_labels <- factor(", dance_export_vec(fl), ")")
        } else add("fanova_group_labels <- group_labels")
        add(sprintf("fanova_results <- perform_functional_anova(fd_to_analyze, fanova_group_labels, n_permutations = %d, alpha = %s)",
                    values$fanova_results$n_permutations %||% 5000,
                    format(values$fanova_results$alpha %||% 0.05)))
        add("")
        add("cat('Significant time points (FDR-adjusted):',")
        add("    sum(fanova_results$p_values_adjusted < fanova_results$alpha, na.rm = TRUE),")
        add("    'of', length(fanova_results$p_values_adjusted), '\\n')")
        add("")

      } else {
        add("# Pointwise repeated-measures functional ANOVA with within-subject,")
        add("# curve-wise permutation. This does NOT use the rmfanova package: the")
        add("# app never called that API successfully and no longer pretends to.")
        add("")
        emit_kernel("perform_rm_fanova")
        add(sprintf(paste0("fanova_results <- perform_rm_fanova(fd_obj, subject_id, rm_factor,\n",
                           "                                   n_permutations = %d, alpha = %s,\n",
                           "                                   run_global_test = %s)"),
                    values$fanova_results$n_permutations %||% 5000,
                    format(values$fanova_results$alpha %||% 0.05),
                    isTRUE(values$fanova_results$rm_global$ok) ||
                      isTRUE(!is.null(values$fanova_results$rm_global))))
        add("")
      }

      if(!is.null(values$fanova_results$global_p)) {
        add("# For reference, the values this script should reproduce:")
        add("#   Global F-statistic: ", sprintf("%.4f", values$fanova_results$global_f))
        add("#   Global p-value: ", sprintf("%.6f", values$fanova_results$global_p))
        add("")
      }
    }

    # ---- SECTION 8: PAIRWISE COMPARISONS ----
    if(!is.null(values$pairwise_results)) {
      add("# -----------------------------------------------------------------------------")
      add("# 8. PAIRWISE COMPARISONS")
      add("# -----------------------------------------------------------------------------")

      pw   <- values$pairwise_results
      pspec <- pw$spec
      correction <- pw$correction_method

      # AUDIT (P20/R6). This section used to write its OWN version of the
      # post-hoc tests: a loop of independent, unpaired stats::t.test() calls
      # with p.adjust(), over a variable `n_time_eval` that no part of the
      # emitted script ever defined. Three separate failures in one block --
      #
      #   it did not run, because n_time_eval, curves_eval and eval_points were
      #   undefined in the generated file;
      #
      #   it was the wrong test even in principle: the app's post-hoc is a
      #   permutation test with an L2 global statistic, bootstrap pointwise
      #   intervals and Cohen's d, and none of that appeared here; and
      #
      #   it ignored the design entirely, so a WITHIN-subject comparison the app
      #   had run as a paired sign-flip test was exported as an unpaired Welch
      #   test on the same curves.
      #
      # A reader running the script would have got different numbers from the
      # ones on screen with nothing to say why. The kernels are emitted now, as
      # sections 7, 10 and 11 already do, so the exported code IS the app's
      # implementation. Their Shiny progress calls were replaced by an inert
      # callback for exactly this purpose (server/50_fanova.R).
      design <- pspec$design %||% pw$design %||% "between"
      add("# Multiple testing correction: ", correction)
      if (!is.null(pspec$family)) add("# Multiplicity family: ", pspec$family)
      if (!is.null(pspec$description)) add("# What was compared: ", pspec$description)
      if (!is.null(pspec$p_floor))
        add(sprintf("# Smallest attainable permutation p at B = %d: %.4g",
                    pspec$n_permutations %||% pw$n_permutations, pspec$p_floor))
      add("")

      # The post-hoc may have been run on a different variable from the omnibus
      # (the 'custom' source), so the label vectors are written from the stored
      # specification rather than assumed to be the omnibus's.
      add(if (isTRUE(pspec$used_warped_curves)) "fd_for_pairs <- reg_fd"
          else "fd_for_pairs <- fd_obj")
      add("")

      if (identical(design, "within")) {
        emit_kernel("perform_pairwise_comparisons_rm")
        if (!is.null(pspec$subject_id)) {
          add("posthoc_subject_id <- ", dance_export_vec(pspec$subject_id))
          add("posthoc_rm_factor  <- factor(", dance_export_vec(pspec$rm_factor), ")")
        } else {
          add("# The stored result predates the specification record; supply these yourself.")
          add("posthoc_subject_id <- subject_id")
          add("posthoc_rm_factor  <- rm_factor")
        }
        add("")
        add(sprintf(paste0("pairwise_results <- perform_pairwise_comparisons_rm(\n",
                           "  fd_obj = fd_for_pairs, subject_id = posthoc_subject_id,\n",
                           "  rm_factor = posthoc_rm_factor, n_permutations = %d,\n",
                           "  correction_method = '%s', alpha = %s)"),
                    pspec$n_permutations %||% pw$n_permutations %||% 200,
                    tolower(correction), format(pspec$alpha %||% pw$alpha %||% 0.05)))
      } else {
        emit_kernel("perform_pairwise_comparisons")
        if (!is.null(pspec$group_labels))
          add("posthoc_group_labels <- factor(", dance_export_vec(pspec$group_labels), ")")
        else
          add("posthoc_group_labels <- group_labels")
        add("")
        add(sprintf(paste0("pairwise_results <- perform_pairwise_comparisons(\n",
                           "  fd_obj = fd_for_pairs, group_labels = posthoc_group_labels,\n",
                           "  n_permutations = %d, correction_method = '%s', alpha = %s)"),
                    pspec$n_permutations %||% pw$n_permutations %||% 200,
                    tolower(correction), format(pspec$alpha %||% pw$alpha %||% 0.05)))
      }
      add("")
      add("for (nm in names(pairwise_results$results)) {")
      add("  r <- pairwise_results$results[[nm]]")
      add("  cat(sprintf('%s: global L2 = %.4f, p = %.4f (adjusted %.4f); %d of %d points significant\\n',")
      add("              nm, r$L2_stat, r$p_value_L2, r$p_value_L2_adjusted,")
      add("              sum(r$sig_regions, na.rm = TRUE), length(r$sig_regions)))")
      add("}")
      add("")

      # For reference, the values this script should reproduce.
      if(!is.null(pw$results)) {
        add("# Values from the app run this script was exported from:")
        for (nm in names(pw$results)) {
          r <- pw$results[[nm]]
          add(sprintf("#   %-24s global L2 = %.4f, adjusted p = %.4f, %d of %d points significant",
                      nm, r$L2_stat %||% NA_real_, r$p_value_L2_adjusted %||% NA_real_,
                      sum(r$sig_regions, na.rm = TRUE), length(r$sig_regions)))
        }
        add("# Permutation and bootstrap draws are random: expect agreement to Monte Carlo")
        add("# error, not to the last digit, unless you set the same seed.")
      }
      add("")
    }

    # ---- SECTION 9: VISUALIZATION ----
    if (!is.null(values$data)) {        # curves selected at Data Import
    add("# -----------------------------------------------------------------------------")
    add("# 9. VISUALIZATION CODE")
    add("# -----------------------------------------------------------------------------")
    add("")
    add("# Plot all curves with mean")
    add("matplot(time_points, t(smooth_curves), type = 'l', col = 'gray70', lty = 1,")
    add("        xlab = 'Time', ylab = 'Value', main = 'Functional Data')")
    add("lines(time_points, colMeans(smooth_curves), col = 'red', lwd = 3)")
    add("")

    if(!is.null(values$group_labels)) {
      add("# Plot by group")
      add("library(ggplot2)")
      add("plot_data <- data.frame(")
      add("  time = rep(time_points, n_subjects),")
      add("  value = as.vector(t(smooth_curves)),")
      add("  subject = rep(1:n_subjects, each = n_time),")
      add("  group = rep(group_labels, each = n_time)")
      add(")")
      add("")
      add("ggplot(plot_data, aes(x = time, y = value, group = subject, color = group)) +")
      add("  geom_line(alpha = 0.5) +")
      add("  stat_summary(aes(group = group), fun = mean, geom = 'line', linewidth = 2) +")
      add("  theme_minimal() +")
      add("  labs(title = 'Functional Data by Group', x = 'Time', y = 'Value')")
      add("")
    }
    }   # curves selected

    # ---- SECTION 10: HARMONIC (COSINOR) REGRESSION ----
    # The script reruns the analysis the app ran, whichever approach that was.
    # Settings come from the fitted model object (never from the live widgets),
    # the functions are the app's own, emitted verbatim, and the run's
    # assumptions head the section as comments. This section used to refit
    # each participant and stop: a mixed-effects run -- the default -- was not
    # reproduced at all, and the script printed per-participant estimates where
    # the app had reported a mixed model, without a word.
    if(!is.null(values$harmonic_model)) {
      hm <- values$harmonic_model
      st <- hm$dance_settings
      mixed <- identical(hm$approach %||% "two_stage", "mixed") && isTRUE(hm$traj$ok)
      dfm <- input$harmonic_df_method %||% "kr"
      tsp <- hm$tau_spec
      sat <- identical(hm$trend_type, "exp_sat")
      num <- function(x) if (is.null(x) || length(x) != 1L || !is.finite(x)) "NA" else format(x, digits = 15)
      add("# -----------------------------------------------------------------------------")
      add("# 10. HARMONIC (COSINOR) REGRESSION -- ",
          if (mixed) "mixed-effects (one model, all participants)"
          else "two-stage (one fit per participant, then compared)")
      add("# -----------------------------------------------------------------------------")
      add("#")
      add("# What this run assumed -- defaults, conventions and rules of the method, the")
      add("# list the app's summary and report print:")
      for (ln in dance_cosinor_assumptions_text(dance_cosinor_assumptions(hm, hm$traj, dfm)))
        add("#   ", ln)
      add("")
      add(sprintf("period        <- %s", hm$period))
      add(sprintf("n_harmonics   <- %s", hm$n_harmonics))
      add(sprintf('trend_type    <- "%s"', hm$trend_type))
      add("# THE TIME ORIGIN (t = 0): ", dance_origin_text(hm))
      add("# time_vec: hours from the time origin (",
          dance_clock_label(dance_clock_origin(hm), hm$period %||% 24, show_day = FALSE),
          " on the clock), midnight crossings unwrapped; the origin was found with")
      add("# dance_time_origin(clock times, ",
          if (identical(hm$time_origin, "clock")) format(hm$origin_clock) else "NULL",
          ")$shift and subtracted from the clock-linearised sampling times")
      add(sprintf("time_vec      <- c(%s)",
                  paste(signif(as.numeric(hm$time_vec), 10), collapse = ", ")))
      add(sprintf("cosinor_input <- %s   # %s",
                  if(isTRUE(hm$using_smoothed)) "smooth_curves" else "raw_data",
                  if(isTRUE(hm$using_smoothed)) "the smoothed curves"
                  else "the raw observations, as the app fits them"))
      # THE SCALE, as chosen on the settings panel (server/08m_helpers_scale.R)
      emit_kernel("dance_scale_apply"); emit_kernel("dance_scale_spec")
      emit_kernel("dance_unsampled_intervals"); emit_kernel("dance_outcomes_annotate")
      sc_x <- hm$scale %||% dance_scale_spec()
      add(sprintf('cosinor_scale <- dance_scale_spec("%s", %s)   # %s', sc_x$type, format(sc_x$offset),
                  if (dance_scale_is_log(sc_x)) "the analysis is on the natural-log scale, ln(y + c)" else "original values"))
      if (dance_scale_is_log(sc_x)) {
        add("cosinor_scaled <- dance_scale_apply(cosinor_input, cosinor_scale)")
        add("if (!cosinor_scaled$ok) stop(cosinor_scaled$message)")
        add("cosinor_input <- cosinor_scaled$Y   # every fit, test and table below is on the log scale")
      }
      add("# where nothing was sampled (model time); a time reported there is flagged")
      add(sprintf("cosinor_gaps <- dance_unsampled_intervals(time_vec, cosinor_input, %s)",
                  { g <- suppressWarnings(as.numeric(hm$gap_h %||% NA)); if (length(g) == 1L && is.finite(g)) format(g, digits = 15) else "NA" }))
      add(sprintf("origin_shift  <- %s   # clock time of model time 0", format(as.numeric(hm$origin_shift %||% 0))))
      add("")

      if (mixed) {
        ff <- hm$traj
        di <- ff$design_input
        add("# The packages the model and its tests call (with ::, so none is attached):")
        add("for (.p in c(\"lme4\", \"lmerTest\", \"emmeans\"",
            if (identical(dfm, "kr")) ", \"pbkrtest\"" else "",
            if (sat && isTRUE(tsp$sat_cells)) ", \"nlme\"" else "", "))")
        add("  if (!requireNamespace(.p, quietly = TRUE)) stop(\"Install the package \", .p, \" first.\")")
        add("")
        add("# The app's own functions, verbatim:")
        for (k in c("dance_traj_long", "dance_traj_run", "dance_traj_fit_report",
                    "dance_traj_residual_statement",
                    "dance_traj_cell_equations", "dance_traj_level_summary",
                    "dance_traj_tests", "dance_traj_tests_table", "dance_traj_contrasts",
                    "dance_traj_pair_whats", "dance_outcomes_mixed", "dance_outcomes_flat",
                    if (sat) "dance_tau_diagnostics_mixed",
                    if (isTRUE(hm$model_selection_requested)) "dance_traj_model_set"))
          emit_kernel(k)
        add("# The design, one entry per curve (row of cosinor_input):")
        add("cosinor_subject <- ", dance_export_vec(as.character(di$subject)))
        if (length(di$factors)) {
          add("cosinor_factors <- list(")
          nms <- names(di$factors)
          for (j in seq_along(nms))
            add(sprintf("  `%s` = %s%s", nms[j], dance_export_vec(di$factors[[j]]),
                        if (j < length(nms)) "," else ""))
          add(")")
          add("cosinor_roles <- ", dance_export_vec(di$roles))
        } else {
          add("cosinor_factors <- list()")
          add("cosinor_roles <- NULL")
        }
        add("")
        add("traj_frame <- dance_traj_long(cosinor_input, time_vec, cosinor_subject, cosinor_factors)")
        add("traj_fit <- dance_traj_run(traj_frame, period = period, n_harmonics = n_harmonics,")
        add("                           trend = trend_type, roles = cosinor_roles, t0 = 0,")
        add(sprintf('                           tau_mode = "%s", tau_value = %s,',
                    if (identical(tsp$mode, "estimate")) "estimate" else "fixed",
                    num(if (sat) (tsp$value %||% ff$spec$tau) else NA)))
        add(sprintf("                           tau_lo = %s, tau_hi = %s, sat_cells = %s,",
                    num(if (sat) tsp$lo else NA), num(if (sat) tsp$hi else NA),
                    if (sat && isTRUE(tsp$sat_cells)) "TRUE" else "FALSE"))
        add(sprintf("                           residuals = \"%s\", hierarchical_tau = %s)",
                    if (identical(hm$resid_model, "car1")) "car1" else "independent",
                    if (isTRUE(ff$sat$hierarchical_tau_requested)) "TRUE" else "FALSE"))
        add("if (!isTRUE(traj_fit$ok)) stop(traj_fit$message)")
        add("traj_fit$clock_origin <- origin_shift   # model time 0 on the clock, as the app sets it")
        add("cat(dance_traj_fit_report(traj_fit), \"\\n\")")
        add("cat(dance_traj_residual_statement(traj_fit), \"\\n\")")
        if (identical(hm$resid_model, "car1")) {
          add("# independent against AR(1) residuals: the one pair of fitted models (same observations,")
          add("# fixed effects and random structure) the likelihood ratio, AIC and BIC come from")
          add("print(traj_fit$residual_ar$comparison)")
        }
        if (sat)
          add("cat(\"tau used by the trajectory model:\", traj_fit$spec$tau, \"h (\", traj_fit$tau_mode, \")\\n\")")
        add("print(summary(traj_fit$model)$coefficients)   # the fixed effects")
        add("")
        add("# Per design cell: the fitted equation, and the intercept, time-averaged midline level and change")
        add("print(dance_traj_cell_equations(traj_fit)$table)")
        add("print(dance_traj_level_summary(traj_fit)$table)")
        add("")
        add("# The comparison tab's tests: each factorial effect on the whole trajectory,")
        add("# and the component blocks of the design, as marginal contrasts")
        add(sprintf("traj_tests <- dance_traj_tests(traj_fit, df_method = \"%s\")", dfm))
        add("print(dance_traj_tests_table(traj_tests))")
        add("")
        add("# The three questions -- overall level, rhythmicity, accumulation -- with the")
        add("# omnibus test above them: the tables of the comparison tab and the report")
        add("traj_outcomes <- dance_outcomes_mixed(traj_fit, traj_tests)")
        add("traj_outcomes <- dance_outcomes_annotate(traj_outcomes, cosinor_scale, cosinor_gaps, origin_shift, time_vec, period)")
        add("print(dance_outcomes_flat(traj_outcomes)[, c(\"domain\", \"outcome\", \"cell\", \"estimate\", \"lo\", \"hi\",")
        add("                                            \"statistic\", \"df1\", \"df2\", \"p\")])")
        if (sat) {
          add("print(dance_tau_diagnostics_mixed(traj_fit)$rows)   # is tau identified?")
        }
        if (isTRUE(hm$model_selection_requested)) {
          add("")
          add("# The model comparison over every structure, by maximum likelihood")
          add(sprintf("traj_models <- dance_traj_model_set(traj_frame, period = period, k_max = %dL,",
                      as.integer(hm$model_selection_k_max %||% 1L)))
          add("                                   design_terms = traj_fit$spec$design_terms, t0 = traj_fit$spec$t0,")
          add("                                   roles = cosinor_roles, phi = traj_fit$phi %||% 0,")
          add(sprintf("                                   tau_mode = \"%s\", tau_value = %s, tau_lo = %s, tau_hi = %s)",
                      if (identical(tsp$mode, "estimate")) "estimate" else "fixed",
                      num(tsp$value), num(tsp$lo), num(tsp$hi)))
          add("print(traj_models[, c(\"model\", \"structure\", \"k\", \"AICc\", \"dAICc\", \"weight\")])")
        }
        if (sat && isTRUE(tsp$sat_cells)) {
          add("")
          add("# A, tau and A/tau per cell (nonlinear mixed model), and one tau vs per cell")
          add("print(traj_fit$sat$table)")
          add("print(unlist(traj_fit$sat$lrt[c(\"statistic\", \"df\", \"p\", \"tau_common\")]))")
        }
        add("")
        add("# Pairwise tables, as on the comparison tab: every quantity, whole design,")
        add(sprintf("# %s-adjusted within each quantity", input$harmonic_traj_adjust %||% "holm"))
        add("traj_pairwise <- list()")
        add("for (w in dance_traj_pair_whats(traj_fit)) {")
        add(sprintf("  r <- dance_traj_contrasts(traj_fit, w, adjust = \"%s\", df_method = \"%s\")",
                    input$harmonic_traj_adjust %||% "holm", dfm))
        add("  if (!isTRUE(r$ok)) next")
        add("  traj_pairwise[[w]] <- r$table")
        add("  cat(\"\\n==\", r$label, \"==\\n\", r$unit, \"\\n\")")
        add("  print(r$table[intersect(c(\"cell1\", \"cell2\", \"estimate\", \"lo\", \"hi\", \"statistic\",")
        add("                            \"df1\", \"df2\", \"p_raw\", \"p_adj\"), names(r$table))])")
        add("}")
        add("")
      } else {
        add("# The app's own functions, verbatim:")
        for (k in c("dance_ts_fit_all", "dance_ts_gate", "dance_ts_frame", "dance_ts_level_summary",
                    "dance_ts_group_rhythm", "dance_ts_coef_cols", "dance_ts_manova",
                    "dance_ts_components", "dance_ts_pairwise", "dance_ts_pair_whats",
                    "dance_outcomes_ts", "dance_outcomes_flat",
                    if (sat && !identical(tsp$mode, "fixed")) "dance_tau_diagnostics_ts",
                    if (sat) "dance_ts_sat_summary",
                    if (!is.null(hm$boot_results)) "dance_ts_bootstrap",
                    if (!is.null(hm$model_selection)) "dance_ts_model_set"))
          emit_kernel(k)
        if(!is.null(st)) {
          add(sprintf("use_bounds    <- %s", isTRUE(st$use_bounds)))
          for(nm in c("mesor_min", "mesor_max", "amplitude_min", "amplitude_max",
                      "A_sat_min", "A_sat_max", "tau_min", "tau_max", "tau_fixed")) {
            v <- st[[nm]]
            add(sprintf("%-13s <- %s", nm,
                        if(is.null(v) || !is.finite(v)) "NA" else format(v)))
          }
        } else {
          add("use_bounds    <- FALSE")
          for (nm in c("mesor_min", "mesor_max", "amplitude_max", "A_sat_min", "A_sat_max",
                       "tau_max", "tau_fixed")) add(sprintf("%-13s <- NA", nm))
          add("amplitude_min <- 0")
          add("tau_min       <- 0.5")
        }
        add("")
        add("# Every participant's cosinor, with one trend origin for all (t = 0):")
        add("ts_fit <- dance_ts_fit_all(cosinor_input, time_vec, period = period,")
        add("                           n_harmonics = n_harmonics, trend_type = trend_type,")
        add("                           use_bounds = use_bounds, mesor_min = mesor_min,")
        add("                           mesor_max = mesor_max, amplitude_min = amplitude_min,")
        add("                           amplitude_max = amplitude_max, A_sat_min = A_sat_min,")
        add("                           A_sat_max = A_sat_max, tau_min = tau_min, tau_max = tau_max,")
        add("                           tau_fixed = tau_fixed, t_origin = 0)")
        add("cosinor_fits <- ts_fit$fits")
        add("# Which fits enter the summaries (non-converged never; on a bound: ",
            if (isTRUE(hm$fit_audit$include_boundary %||% TRUE)) "included" else "excluded", ")")
        add(sprintf("ts_gate <- dance_ts_gate(ts_fit$params, ts_fit$fits, n_attempted = nrow(cosinor_input),"))
        add(sprintf("                         include_boundary = %s)",
                    if (isTRUE(hm$fit_audit$include_boundary %||% TRUE)) "TRUE" else "FALSE"))
        add("ts_params <- ts_fit$params[ts_gate$keep, , drop = FALSE]")
        add("str(ts_gate$fit_audit[c(\"n_attempted\", \"n_converged\", \"n_boundary\",")
        add("                        \"n_nonconverged\", \"n_failed\", \"n_summarised\")])")
        add("")
        add("ts_model <- list(individual_params = ts_params, individual_fits = ts_fit$fits,")
        add("                 period = period, n_harmonics = n_harmonics, trend_type = trend_type,")
        add("                 time_vec = time_vec, t_offset = 0, origin_shift = origin_shift,")
        add(sprintf("                 tau_spec = list(mode = \"%s\", value = %s, lo = %s, hi = %s),",
                    if (identical(tsp$mode, "fixed")) "fixed" else "estimate",
                    num(tsp$value), num(tsp$lo), num(tsp$hi)))
        add(sprintf("                 dv_units = %s)",
                    if (is.null(hm$dv_units)) "NULL" else dance_export_vec(hm$dv_units)))
        gv <- hm$group_var_name
        gvals <- if (!is.null(gv)) values$covariates[[gv]] else NULL
        add("# group of each curve (row of cosinor_input)",
            if (!is.null(gv)) paste0(": ", gv) else ": none, one pooled sample")
        add("ts_groups <- ", if (is.null(gvals)) "NULL" else dance_export_vec(gvals))
        add("ts_df <- dance_ts_frame(ts_model, ts_groups)")
        add("")
        add("# Intercept, midline level and change per group (means with t intervals), and each")
        add("# harmonic's vector-mean amplitude and acrophase")
        add("print(dance_ts_level_summary(ts_df, ts_model)$table)")
        add("for (h in seq_len(n_harmonics)) print(dance_ts_group_rhythm(ts_df, ts_model, h))")
        if (sat) add("print(dance_ts_sat_summary(ts_df, ts_model)$table)   # A, tau, A/tau per group")
        # The three questions, as on the comparison tab and in the report --
        # with one group, its estimates and its tests against zero
        add("ts_outcomes <- dance_outcomes_ts(ts_df, ts_model)")
        add("ts_outcomes <- dance_outcomes_annotate(ts_outcomes, cosinor_scale, cosinor_gaps, origin_shift, time_vec, period)")
        add("print(dance_outcomes_flat(ts_outcomes)[, c(\"domain\", \"outcome\", \"cell\", \"estimate\", \"lo\", \"hi\",")
        add("                                          \"statistic\", \"df1\", \"df2\", \"p\")])")
        if (!is.null(gvals)) {
          add("")
          add("# The comparison tab's tests, on the per-participant estimates")
          add("print(unlist(dance_ts_manova(ts_df, dance_ts_coef_cols(ts_model))[c(\"F\", \"df1\", \"df2\", \"p\", \"method\")]))")
          add("ts_components <- dance_ts_components(ts_df, ts_model)")
          if (sat && !identical(tsp$mode, "fixed"))
            add("print(dance_tau_diagnostics_ts(ts_model)$rows)   # is tau identified?")
          add("print(do.call(rbind, lapply(ts_components, function(r) data.frame(")
          add("  test = r$label, F = if (isTRUE(r$ok)) r$F else NA, df1 = if (isTRUE(r$ok)) r$df1 else NA,")
          add("  df2 = if (isTRUE(r$ok)) r$df2 else NA, p = if (isTRUE(r$ok)) r$p else NA,")
          add("  method = if (isTRUE(r$ok)) r$method else r$message))))")
          add("# Pairwise tables, as on the comparison tab: every quantity (Welch t, or")
          add(sprintf("# Watson-Williams for an acrophase), %s-adjusted within each quantity",
                      input$harmonic_traj_adjust %||% "holm"))
          add("ts_pairwise <- list()")
          add("for (w in dance_ts_pair_whats(ts_model)) {")
          add(sprintf("  r <- dance_ts_pairwise(ts_df, ts_model, w, adjust = \"%s\")",
                      input$harmonic_traj_adjust %||% "holm"))
          add("  if (!isTRUE(r$ok)) next")
          add("  ts_pairwise[[w]] <- r$table")
          add("  cat(\"\\n==\", r$label, \"==\\n\", r$unit, \"\\n\")")
          add("  print(r$table[c(\"cell1\", \"cell2\", \"n1\", \"n2\", \"estimate\", \"lo\", \"hi\",")
          add("                  \"statistic\", \"df2\", \"p_raw\", \"p_adj\", \"d\")])")
          add("}")
        }
        if (!is.null(hm$boot_results)) {
          add("")
          add(sprintf("# Bootstrap of the pooled sample (B = %d, seed %s), percentile intervals",
                      as.integer(hm$boot_results$B), format(hm$boot_results$seed %||% 20240601L)))
          add(sprintf("ts_boot <- dance_ts_bootstrap(ts_params, B = %d, period = period, seed = %sL)",
                      as.integer(hm$boot_results$B), format(hm$boot_results$seed %||% 20240601L)))
          add("print(stats::setNames(ts_boot[c(\"mesor_ci\", \"amplitude_ci\", \"acrophase_ci\")],")
          add("                      c(\"intercept_ci\", \"amplitude_ci\", \"acrophase_ci\")))")
        }
        if (!is.null(hm$model_selection)) {
          add("")
          add("# The nested model set, every candidate on the same participants")
          add("ts_models <- dance_ts_model_set(cosinor_input, time_vec, period = period,")
          add("                                n_harmonics = n_harmonics, trend_type = trend_type,")
          add("                                tau_min = tau_min, tau_max = tau_max, tau_fixed = tau_fixed,")
          add(sprintf("                                k_max = %d, t_origin = 0)",
                      as.integer(attr(hm$model_selection, "n_harmonics_max") %||% max(1L, as.integer(hm$n_harmonics)))))
          add("print(ts_models)")
        }
        add("")
        # AUDIT (P3.8, found by tests/export_roundtrip_test.R the first time the
        # exported script was actually RUN): this block read f$amplitude and
        # f$acrophase. fit_cosinor() returns those fields under the names
        # `amplitudes` and `acrophases` -- they are vectors, one entry per
        # harmonic -- so both were NULL, and the script died on
        # "arguments imply differing number of rows: 1, 0" at the first subject.
        # The block also assumed every fit carries a MESOR; a failed fit does not.
        add("# Per participant (successful fits): intercept, first-harmonic amplitude and")
        add("# acrophase (radians; acrophase_hour in hours from t = 0), R-squared, p.")
        add("ok <- vapply(cosinor_fits, function(f) isTRUE(f$success), logical(1))")
        add("cosinor_params <- do.call(rbind, lapply(which(ok), function(i) {")
        add("  f  <- cosinor_fits[[i]]")
        add("  g1 <- function(x) if (length(x)) as.numeric(x)[1] else NA_real_")
        add("  data.frame(subject        = i,")
        add("             intercept      = g1(f$mesor),")
        add("             amplitude      = g1(f$amplitudes),")
        add("             acrophase_rad  = g1(f$acrophases),")
        add("             acrophase_hour = g1(f$acrophases_time),")
        add("             r_squared      = g1(f$r_squared),")
        add("             p_value        = g1(f$p_value))")
        add("}))")
        add("print(head(cosinor_params))")
        if(!is.null(hm$individual_fits)) {
          add(sprintf("# The app fitted %d of %d subjects successfully.",
                      sum(vapply(hm$individual_fits,
                                 function(f) isTRUE(f$success), logical(1))),
                      length(hm$individual_fits)))
        }
        add("")
        add("# NOTE: acrophase is CIRCULAR. Do not average it arithmetically --")
        add("# average the (cos, sin) components, as the app's polar plot does.")
        add("")
      }
      add(if (mixed) "# Not rerun here: the plots."
          else paste("# Not rerun here: the plots, and the ridge diagnostics (the correlation",
                     "of A and tau,\n# and the free-against-held tau check)."))
      add("")
    }

    # ---- SECTION 11: FUNCTION-ON-SCALAR REGRESSION ----
    if(!is.null(values$reg_model) && !is.null(values$reg_model$dance_settings)) {
      st <- values$reg_model$dance_settings
      add("# -----------------------------------------------------------------------------")
      add("# 11. FUNCTION-ON-SCALAR REGRESSION (FoSR)")
      add("# -----------------------------------------------------------------------------")
      add("")
      add(sprintf("fosr_predictors <- c(%s)",
                  paste0('"', st$predictors, '"', collapse = ", ")))
      add(sprintf("Y <- %s   # %d subjects x %d time points",
                  if(isTRUE(st$using_smoothed)) "smooth_curves" else "raw_data",
                  st$n_subjects, st$n_time))
      add("keep   <- complete.cases(covariates[, fosr_predictors, drop = FALSE])")
      add("df_reg <- covariates[keep, , drop = FALSE]")
      add("Y      <- Y[keep, , drop = FALSE]")
      add("")
      if(identical(st$method, "OLS_nosmooth")) {
        # AUDIT (P3.4): this section used to be a HAND-WRITTEN reconstruction
        # of the pointwise-OLS fit, and it had drifted from the app. It emitted
        #     f       <- as.formula(paste('~', paste(fosr_predictors, ...)))
        #     xtx_inv <- solve(crossprod(X))
        # which are precisely the two constructions the P1.4a and P1.4b
        # corrections removed from the GUI -- a formula pasted from uploaded
        # column names and re-parsed, and an inversion of the normal equations
        # with no rank check. It also emitted no standard errors, no p-values
        # and no FDR adjustment, so the script could not reproduce any of the
        # inference on screen; only the bootstrap interval, from a seed the app
        # never used.
        #
        # The estimator now exists as a named function (server/07_helpers_fosr.R)
        # and is written out verbatim, on the same footing as the fANOVA and
        # cosinor kernels. There is no second transcription left to drift.
        add("# Pointwise OLS. The app's own estimator, emitted verbatim:")
        emit_kernel("dance_fit_fosr_ols")
        if(isTRUE(st$use_bootstrap)) {
          add(sprintf("# Residual bootstrap for the percentile interval (B = %d).", st$n_boot))
          add("# The app does not fix a seed, so its interval differs slightly run to")
          add("# run; this script fixes one so the script itself is reproducible.")
          add("# (The p-values are analytical and do NOT depend on the seed.)")
          add("set.seed(1)")
        }
        add(sprintf("fosr_fit <- dance_fit_fosr_ols(Y, df_reg, fosr_predictors,\n                             use_bootstrap = %s, n_boot = %s)",
                    isTRUE(st$use_bootstrap),
                    if(isTRUE(st$use_bootstrap)) format(st$n_boot) else "0"))
        add("")
        add("beta_hat <- fosr_fit$beta.hat        # coefficient curves")
        add("beta_se  <- fosr_fit$beta.se         # analytical SE")
        add("beta_p   <- fosr_fit$beta.p          # FDR-adjusted across time")
        add("if (!is.null(fosr_fit$boot_ci_lower)) {")
        add("  boot_ci_lower <- fosr_fit$boot_ci_lower")
        add("  boot_ci_upper <- fosr_fit$boot_ci_upper")
        add("}")
        add("cat('Coefficients:', paste(rownames(beta_hat), collapse = ', '), '\\n')")
        add("cat('Mean R2 across time:', round(mean(fosr_fit$r2_t, na.rm = TRUE), 3), '\\n')")
        add("")
      } else {
        # AUDIT (P5.8): this was a hand-written reconstruction of the GAM
        # branch and it was wrong twice over. It emitted
        #     gam_formula <- as.formula(paste('value ~ s(time) +',
        #       paste(sprintf('s(time, by = %s)', fosr_predictors), ...)))
        # which pastes UPLOADED COLUMN NAMES back into parsed formula text --
        # the defect P4.3 removed from the live estimator -- and it specified a
        # DIFFERENT model from the app's: no basis, no k, and none of the app's
        # factor main-effect terms. The exported script could not reproduce the
        # numbers on screen, and could fail outright on a column called
        # "Age (years)".
        #
        # The GAM estimator is now a named function too, so it is emitted
        # verbatim on the same footing as the OLS, fANOVA and cosinor kernels.
        add("# Smoothed OLS (GAM). The app's own estimator, emitted verbatim:")
        emit_kernel("dance_fit_fosr_gam")
        add(sprintf("fosr_fit <- dance_fit_fosr_gam(Y, df_reg, fosr_predictors, k = %d)",
                    values$reg_model$gam_k %||% 10))
        add("")
        add("summary(fosr_fit$gam_obj)")
        add("")
        add("beta_hat <- fosr_fit$beta.hat   # coefficient curves")
        add("cat('Mean R2 across time:', round(mean(fosr_fit$r2_t, na.rm = TRUE), 3), '\\n')")
        add("")
        add("# NOTE: the app turns this fit into coefficient curves by prediction")
        add("# contrasts (predict at x = 1 minus predict at x = 0), which is exact")
        add("# for numeric predictors and, for factors, one contrast curve per")
        add("# non-reference level. No pointwise standard error is propagated")
        add("# through those contrasts, so beta.se and beta.p are NA by design")
        add("# -- use summary(gam_obj) above for the term-level tests.")
        add("")
      }
      add(sprintf("# Method as fitted: %s", values$reg_model$method))
      add("")
    }


    # ---- SECTION 12: MIXED (BETWEEN x WITHIN) DESIGN ----
    #
    # AUDIT (P18.2). The mixed module shipped without an export branch, so the
    # script reproduced every analysis family except the newest one -- the same
    # class of reproducibility gap that took several rounds to remove from the
    # warping section. The kernels were written pure precisely so this would be
    # easy, and emit_kernel() resolves their helper closure, so the script gets
    # the app's own functions rather than a description of them.
    if(!is.null(values$mixed_results) && isTRUE(values$mixed_results$ok)) {
      mx <- values$mixed_results
      add("# -----------------------------------------------------------------------------")
      add("# 12. MIXED DESIGN (between x within)")
      add("# -----------------------------------------------------------------------------")
      add("#   between-subject factor: ", mx$between_name)
      add("#   within-subject factor : ", mx$within_name)
      add("#   time axis             : ", mx$time_axis)
      add("")
      add("# Mixed models are fitted to the RAW observations, not to the smoothed")
      add("# curves: the model estimates the temporal structure itself, so feeding it")
      add("# pre-smoothed data would smooth twice and distort the residual model.")
      add("")
      emit_kernel("dance_mixed_long")
      emit_kernel("dance_mixed_check")
      emit_kernel("dance_mixed_balance")

      add("mixed_subject <- ", dance_export_vec(values$subject_ids))
      add("mixed_between <- ", dance_export_vec(values$covariates[[mx$between_name]]))
      add("mixed_within  <- ", dance_export_vec(values$covariates[[mx$within_name]]))
      add("mixed_time    <- ", dance_export_vec(mx$time_values))
      add("")
      add("mixed_long <- dance_mixed_long(raw_data, mixed_time,")
      add("                               subject = mixed_subject,")
      add("                               between = mixed_between,")
      add("                               within  = mixed_within)")
      add("stopifnot(length(dance_mixed_check(mixed_long)) == 0)")
      add("")

      if(identical(mx$kind, "permutation")) {
        emit_kernel("dance_mixed_array")
        emit_kernel("dance_mixed_stats")
        emit_kernel("dance_mixed_permutation")
        add(sprintf("mixed_fit <- dance_mixed_permutation(mixed_long, n_permutations = %d, alpha = %s, correction = '%s')",
                    mx$n_permutations, format(mx$alpha), mx$correction))
        add("for (nm in c('within','between','interaction'))")
        add("  cat(nm, ' global p = ', mixed_fit[[nm]]$global_p, '\\n', sep = '')")
      } else {
        emit_kernel("dance_mixed_fanova")
        emit_kernel("dance_mixed_fanova_curves")
        add(sprintf("mixed_fit <- dance_mixed_fanova(mixed_long, k_time = %d, k_subject = %d, method = '%s')",
                    mx$k_time, mx$k_subject, mx$method))
        add("print(mixed_fit$s_table)")
        add("print(mixed_fit$p_table)")
        add("cat('AIC full', mixed_fit$aic_full, 'vs additive', mixed_fit$aic_additive,")
        add("    ' delta', mixed_fit$aic_delta, '\\n')")
        add("mixed_curves <- dance_mixed_fanova_curves(mixed_fit)")
      }
      add("")
    }

    # ---- SECTION 13: DIM-LIGHT MELATONIN ONSET ----
    # The estimators are the app's own (server/08l_helpers_dlmo.R), written out
    # by emit_kernel(); the hockey-stick is dlmoR's, called the same way.
    dl <- values$dlmo_results
    if (isTRUE(dl$ok)) {
      add("# -----------------------------------------------------------------------------")
      add("# 13. DIM-LIGHT MELATONIN ONSET (DLMO)")
      add("# -----------------------------------------------------------------------------")
      for (ln in dance_dlmo_settings_text(dl)) add("#   ", ln)
      if ("hockey" %in% dl$methods)
        add("if (!requireNamespace('dlmoR', quietly = TRUE)) stop('Install dlmoR: remotes::install_github(\"tscnlab/dlmoR\")')")
      if (dl$has_night || dl$has_group) add("library(lmerTest)   # the within-participant comparisons")
      add("")
      emit_kernel("dance_dlmo_run")
      emit_kernel("dance_dlmo_profiles")
      emit_kernel("dance_dlmo_comparisons")
      emit_kernel("dance_dlmo_agreement")
      add("dlmo_times  <- ", dance_export_vec(dl$times), "   # hours; after midnight > 24")
      add("dlmo_ids    <- ", dance_export_vec(values$subject_ids %||% as.character(seq_len(nrow(values$data)))))
      add("dlmo_night  <- ", if (dl$has_night_var) dance_export_vec(values$covariates[[dl$night_var]]) else "NULL")
      add("dlmo_group  <- ", if (dl$has_group) dance_export_vec(values$covariates[[dl$group_var]]) else "NULL")
      add("dlmo_bed    <- ", if (dl$has_bed) dance_export_vec(dl$bedtime) else "NULL", "   # habitual bedtime, hours of the day")
      add("dlmo_opt    <- ", paste(deparse(dl$opt, width.cutoff = 500), collapse = "\n"))
      add("dlmo_prof   <- dance_dlmo_profiles(raw_data, dlmo_times, dlmo_ids, night = dlmo_night,")
      add("                                   group = dlmo_group, gap_h = ", format(dl$gap_h), ")")
      add("dlmo_tab    <- dance_dlmo_run(dlmo_prof, ", dance_export_vec(dl$methods), ", dlmo_opt, dlmo_bed)")
      add("print(dlmo_tab[, c('id', 'night', 'method', 'threshold', 'dlmo_clock', 'status', 'phase_angle_h')])")
      add("dlmo_run <- list(tab = dlmo_tab, has_group = ", dl$has_group, ", has_night = ", dl$has_night,
          ", has_bed = ", dl$has_bed, ")")
      add("for (m in ", dance_export_vec(dl$methods), ") {")
      add("  cp <- dance_dlmo_comparisons(dlmo_run, m)")
      add("  cat('\\n==', m, '==\\n'); cat(cp$design, '\\n'); print(cp$desc)")
      add("  if (isTRUE(cp$test$ok)) print(cp$test$tests) else cat(cp$test$message, '\\n')")
      add("  if (!is.null(cp$pa_test) && isTRUE(cp$pa_test$ok)) print(cp$pa_test$tests)")
      add("}")
      add("print(dance_dlmo_agreement(dlmo_tab))")
      add("")
    }

    # ---- SECTION 14: FUNCTIONAL MIXED-EFFECTS REGRESSION ----
    # The app's own functions (server/08r-08y), emitted by emit_kernel(); every
    # setting and data vector written as a value. The script refits the same
    # model, recomputes the same outputs (same seed), and reruns the item
    # analyses and the cross-validation that were run in the app.
    fm <- values$fmer_fit; fs <- values$fmer_settings
    if (isTRUE(fm$ok) && !is.null(fs)) {
      add("# -----------------------------------------------------------------------------")
      add("# 14. FUNCTIONAL MIXED-EFFECTS REGRESSION", if (!is.null(fs$hybrid)) " (HYBRID PARAMETRIC-FUNCTIONAL)" else "")
      add("# -----------------------------------------------------------------------------")
      for (ln in paste(dance_fmer_spec_table(fm, list(outcome = fs$outcome))$Item, dance_fmer_spec_table(fm, list(outcome = fs$outcome))$Value, sep = ": "))
        add("#   ", gsub("\n", " ", ln))
      add("library(mgcv)")
      add("")
      emit_kernel("dance_fmer_fit"); emit_kernel("dance_fmer_outputs"); emit_kernel("dance_fmer_report")
      emit_kernel("dance_fmer_long_wide"); emit_kernel("dance_fmer_long_table"); emit_kernel("dance_fmer_time")
      emit_kernel("dance_fmer_parse_windows")
      if (!is.null(fs$hybrid)) emit_kernel("dance_fmer_hybrid_fit")
      it <- values$fmer_items; cvr <- values$fmer_cv
      if (isTRUE(it$ok)) emit_kernel("dance_fmer_items")
      if (isTRUE(cvr$ok)) emit_kernel("dance_fmer_cv")
      ds <- fs$data
      cols <- unique(c(ds$predictors_raw, ds$scenario, ds$cluster, if (isTRUE(it$ok)) it$settings$items))
      if (identical(ds$source, "table")) {
        df <- values$raw_df
        use <- unique(c(ds$tbl$outcome, ds$tbl$time, ds$tbl$id, ds$tbl$curve, ds$tbl$cluster, cols))
        add("# the long table (one row per observation), the columns used")
        add("fmer_table <- data.frame(", paste(sprintf("`%s` = %s", use, vapply(use, function(u) dance_export_vec(df[[u]]), "")), collapse = ",\n  "),
            ", check.names = FALSE, stringsAsFactors = FALSE)")
        add("fmer_long <- dance_fmer_long_table(fmer_table, ", deparse(ds$tbl$outcome), ", ", deparse(ds$tbl$time), ", ", deparse(ds$tbl$id), ", ",
            deparse(ds$tbl$curve), ", ", deparse(ds$tbl$cluster), ", predictors = ", dance_export_vec(cols), ")")
        add("fmer_clock <- isTRUE(attr(fmer_long, 'clock_text'))")
      } else {
        tm <- dance_fmer_times(values$time_clock, values$time_numeric, ncol(values$data))
        cv <- values$covariates
        add("# the curves (raw_data, above) at their recorded times; no smoothing")
        add("fmer_times <- ", dance_export_vec(tm$times), if (tm$clock) "   # clock hours, unwrapped across midnight" else "")
        add("fmer_ids <- ", dance_export_vec(as.character(values$subject_ids %||% rownames(values$data) %||% seq_len(nrow(values$data)))))
        use <- intersect(cols, names(cv %||% data.frame()))
        add("fmer_cov <- ", if (length(use)) paste0("data.frame(", paste(sprintf("`%s` = %s", use, vapply(use, function(u) dance_export_vec(cv[[u]]), "")), collapse = ",\n  "),
                                                   ", check.names = FALSE, stringsAsFactors = FALSE)") else "NULL")
        add("fmer_long <- dance_fmer_long_wide(raw_data, fmer_times, fmer_ids, fmer_cov)")
        if (!is.null(ds$scenario)) { add("fmer_long$.scenario <- factor(fmer_long[[", deparse(ds$scenario), "]])")
                                     add("fmer_long$.curve <- factor(paste(fmer_long$.id, fmer_long$.scenario, sep = '|'))") }
        if (!is.null(ds$cluster)) add("fmer_long$.cluster <- factor(fmer_long[[", deparse(ds$cluster), "]])")
        add("fmer_clock <- ", tm$clock)
      }
      add("fmer_long <- dance_fmer_time(fmer_long, ", deparse(ds$time_type), ", origin = ",
          if (is.null(ds$origin)) "NULL" else paste0("dance_fmer_parse_time(", deparse(ds$origin), ")"), ", period = ", format(ds$period), ", clock = fmer_clock)")
      add("fmer_spec <- ", paste(deparse(fs$spec, width.cutoff = 500), collapse = "\n"))
      add("fmer_predictors <- ", paste(deparse(fs$predictors, width.cutoff = 500), collapse = "\n"))
      if (!is.null(fs$hybrid)) {
        hs <- fs$hybrid; hs$.predictors <- NULL
        add("fmer_hybrid <- ", paste(deparse(hs, width.cutoff = 500), collapse = "\n"))
        add("fmer_fit <- dance_fmer_hybrid_fit(fmer_long, fmer_spec, fmer_predictors, fmer_hybrid)")
      } else {
        add("fmer_interactions <- ", paste(deparse(fs$interactions, width.cutoff = 500), collapse = "\n"))
        add("fmer_fit <- dance_fmer_fit(fmer_long, fmer_spec, fmer_predictors, fmer_interactions)")
      }
      add("if (!isTRUE(fmer_fit$ok)) stop(fmer_fit$message)")
      add("cat(fmer_fit$formula, '\\n')")
      add("fmer_contrasts <- ", paste(deparse(values$fmer_contrasts %||% list(), width.cutoff = 500), collapse = "\n"))
      add("fmer_windows <- dance_fmer_parse_windows(", deparse(input$fmer_windows %||% ""), ", fmer_fit$time, ", deparse(input$fmer_windows_source %||% "user-defined"), ")")
      add("fmer_outputs <- dance_fmer_outputs(fmer_fit, fmer_contrasts, fmer_windows, sd_type = ", deparse(input$fmer_sd_type %||% "conditional"), ")")
      add("print(fmer_outputs$tests)")
      add("if (!is.null(fmer_outputs$decomposition)) print(summary(fmer_outputs$decomposition$icc))")
      if (isTRUE(it$ok)) {
        st <- it$settings
        add("fmer_items <- dance_fmer_items(fmer_long, ", dance_export_vec(st$items), ", fmer_spec, ", paste(deparse(st$base, width.cutoff = 500), collapse = " "),
            ", ", deparse(st$item_type), ", ", deparse(st$mode), ", ", paste(deparse(st$reverse, width.cutoff = 500), collapse = " "), ")")
        add("print(fmer_items$table)")
      }
      if (isTRUE(cvr$ok)) {
        add("fmer_models <- ", paste(deparse(cvr$models, width.cutoff = 500), collapse = "\n"))
        add("fmer_cv <- dance_fmer_cv(fmer_long, fmer_models, ", deparse(cvr$scheme), ", ", cvr$k, ", ", cvr$repeats, ", ", cvr$seed, ")")
        add("print(fmer_cv$summary)")
      }
      add("cat(dance_fmer_report(fmer_fit, fmer_outputs, 'integrated', ", deparse(fs$outcome), ", ", deparse(fs$units),
          if (isTRUE(it$ok)) ", items = fmer_items" else "", if (isTRUE(cvr$ok)) ", cv = fmer_cv" else "", "), sep = '\\n')")
      add("")
    }

    add("# =============================================================================")
    add("# END OF ANALYSIS CODE")
    add("# =============================================================================")

    return(paste(code_lines, collapse = "\n"))
  }

  # Download handler for analysis code
  output$export_code <- downloadHandler(
    filename = function() paste0("fda_analysis_code_", Sys.Date(), ".R"),
    content = function(file) {
      code <- generate_analysis_code(full = TRUE)
      writeLines(code, file)
    }
  )

  # Code preview (truncated version)
  output$code_preview <- renderText({
    tryCatch({
      code <- generate_analysis_code(full = FALSE)

      # For preview, show first ~80 lines
      lines <- strsplit(code, "\n")[[1]]
      if(length(lines) > 80) {
        preview <- c(
          lines[1:80],
          "",
          "# ... (truncated for preview)",
          paste0("# Full code: ", length(lines), " lines"),
          "# Download the R file for complete code"
        )
        paste(preview, collapse = "\n")
      } else {
        code
      }
    }, error = function(e) {
      paste("# Error generating code preview:", e$message)
    })
  })

  output$export_fosr_coefs_csv <- downloadHandler(
    filename = function() paste0("beta_coefficients_", Sys.Date(), ".csv"),
    content = function(file) {
      req(values$reg_model)
      write.csv(values$reg_model$beta.hat, file)
    }
  )

  output$export_harmonic_params <- downloadHandler(
    filename = function() paste0("harmonic_individual_params_", Sys.Date(), ".csv"),
    content = function(file) {
      req(values$harmonic_model)
      write.csv(dance_public_frame(values$harmonic_model$individual_params), file, row.names = FALSE)
    }
  )
  
  # The SAME text as the cosinor tab's summary and its own download button:
  # one function writes it, so this file cannot drift from what is on screen.
  # The copy that used to be built here printed the two-stage intercept as
  # "MESOR" and knew nothing of the mixed-effects approach.
  # Every pairwise table of the fitted cosinor, mixed or two-stage: the same
  # function as the button under the tab's pairwise panel.
  output$export_harmonic_pairwise <- downloadHandler(
    filename = function() sprintf("cosinor_pairwise_%s.csv", Sys.Date()),
    content = function(file) harmonic_pairwise_csv(file))

  # The three questions' estimates and tests: the same table as the
  # comparison tab's "By question" panel and its own download.
  output$export_harmonic_outcomes <- downloadHandler(
    filename = function() sprintf("cosinor_outcomes_by_question_%s.csv", Sys.Date()),
    content = function(file) {
      o <- tryCatch(harmonic_outcomes(), error = function(e) list(ok = FALSE, message = conditionMessage(e)))
      utils::write.csv(dance_outcomes_flat(o), file, row.names = FALSE, na = "")
    })

  output$export_harmonic_summary <- downloadHandler(
    filename = function() paste0("harmonic_summary_", Sys.Date(), ".txt"),
    content = function(file) {
      req(values$harmonic_model)
      writeLines(utils::capture.output(.print_harmonic_summary()), file)
    }
  )
