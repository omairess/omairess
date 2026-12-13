# ==============================================================================
# server/00_state.R — THE shared state bus
#
# Union of the two source apps' reactiveValues (WaPaa1_3.R lines 1125-1147 and
# CIRCAREG.R lines 684-700).  Where both apps stored the same thing under
# different names, the merged app keeps ONE name and tools/port_fck.py renames
# the ported code accordingly:
#
#   CIRCAREG                     merged app
#   ---------------------------  ---------------------------
#   gam_reml_result              gam_reml_fit
#   reml_profile_result          reml_profile
#   cv_result                    cv_results
#
# These are smoothing diagnostics: the merged app runs WaPaa's version of that
# section (a strict superset), so CIRCAREG's names disappear with its duplicate
# code.
#
# THE DATA CONTRACT every analysis tab reads:
#   values$data         numeric matrix, subjects x time points, as selected
#   values$smooth_data  the same matrix after the shared smoothing step
#   values$fd_obj       fda object for the smoothed curves, on a 0-1 range
#                       (fPCA / warping / fANOVA / clustering assume 0-1)
#   values$time_labels  original column names, in file order
#   values$time_numeric column indices 1:n_time (WaPaa's plotting x axis)
#   values$time_clock   real clock hours from the column names, or NULL
#   values$covariates   scalar variables, ORIGINAL types (predictors/response)
#   values$group_variables / $selected_group_vars / $group_labels
#                       the same scalar variables as factors, for grouping
# All of these hold only the participants and groups selected on the Data
# Import tab; the full frame and the selection live in $import_full and
# $row_filter (server/02d_helpers_rowfilter.R).
# ==============================================================================

# shiny does not export %||%, and base R only gained it in 4.4. Defined here so
# every later server file can rely on it.
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

values <- reactiveValues(
  # ---- shared: data ---------------------------------------------------------
  raw_df                = NULL,   # raw imported data frame
  uploaded_data         = NULL,   # same, kept for the RM-ANOVA variable pickers
  data                  = NULL,   # numeric analysis matrix (subjects x time)
  # One participant identifier per ROW of $data, kept aligned through every row
  # filter. NULL when the file carries no recognisable ID column. Its only job
  # is to let an analysis notice that two rows are the same person: the fPCA
  # component ANOVA uses it to detect repeated curves, which make a
  # between-groups test anticonservative.
  subject_ids           = NULL,
  subject_ids_missing   = NULL,   # rows whose identifier cell was empty (server/10_import.R)
  time_labels           = NULL,   # original column names for the time points
  time_numeric          = NULL,   # WaPaa's plotting x coordinates: 1:n_time.
                                  #   NOT clock times — see 03_helpers_clock.R
  time_clock            = NULL,   # real clock hours parsed from the column
                                  #   names, or NULL when they cannot be
                                  #   trusted. This is the one to use when an
                                  #   analysis needs actual elapsed time.
  covariates            = NULL,   # scalar variables, original types
  group_variables       = NULL,   # the same variables coerced to factors
  selected_group_vars   = NULL,   # their names
  group_labels          = NULL,   # primary grouping factor (first selected)
  # ---- shared: which participants and groups are analysed (02d) ------------
  # The fields above hold the rows the analyses SEE. The import step also keeps
  # the whole frame it built, so a participant/group selection can be changed
  # or undone without reading the file again, and the exclusions the analyst
  # made, keyed by participant and by (variable, level) so they re-apply to the
  # same people after a re-confirm. row_index is the raw-frame row of each
  # analysed curve: it keeps the modules that read values$uploaded_data aligned.
  import_full           = NULL,   # dance_import_frame(): every imported curve
  row_filter            = NULL,   # list(excluded_ids, excluded_levels), or NULL
  row_index             = NULL,   # raw-frame row of each row of $data

  # ---- shared: smoothing ----------------------------------------------------
  smooth_data           = NULL,
  fd_obj                = NULL,
  smooth_fit_metrics    = NULL,   # R2 / RMSE / EDF / GCV per subject
  smoothing_avg_metrics = NULL,   # averaged metrics, WaPaa display format

  # ---- shared: smoothing diagnostics ---------------------------------------
  gam_reml_fit          = NULL,
  gam_data_label        = NULL,
  reml_profile          = NULL,
  cv_results            = NULL,
  diagnostic_lambda     = NULL,
  nbasis_gcv            = NULL,

  # ---- F: functional PCA / warping / ANOVA / clustering (from WaPaa) --------
  pca_results           = NULL,
  warping_results       = NULL,
  landmarks             = list(),
  landmark_points       = data.frame(x = numeric(), y = numeric()),
  fanova_results        = NULL,
  fanova_selected_groups = NULL,
  pairwise_results      = NULL,   # post-hoc tests after functional ANOVA
  clustering_results    = NULL,
  cluster_optimization  = NULL,
  selected_curve        = NULL,

  # ---- C: functional / circadian regression (from CIRCAREG) ----------------
  reg_model             = NULL,   # function-on-scalar
  fmer_fit              = NULL,   # functional mixed-effects regression (server/71_fmer.R)
  fmer_settings         = NULL,
  fmer_contrasts        = NULL,
  fmer_items            = NULL,
  fmer_cv               = NULL,
  fmer_insample         = NULL,
  fmer_sens             = NULL,
  fmer_infl             = NULL,
  fmer_boot             = NULL,
  harmonic_model        = NULL,   # cosinor
  dlmo_results          = NULL,   # dim-light melatonin onset (server/76_dlmo.R)
  mixed_results         = NULL,   # mixed (between x within) model
  pca_anova             = NULL,   # component-score ANOVA -- also read by the report
  fanova_selected_groups = NULL,
  gam_reml_fit          = NULL,
  gam_data_label        = NULL
)

# Everything downstream of the shared data step is invalidated whenever the
# data step re-runs.  Both source apps did this partially and for their own
# analyses only; here it is one list so a new selection cannot leave a stale
# cosinor fit sitting next to a fresh fPCA.
# AUDIT (P18.1). Slots were being written by their modules and never cleared
# here, so a result computed on one dataset could survive into the next -- and
# server/93_apa_report.R reads results directly, so a stale slot could put
# dataset A's comparisons into a publication report about dataset B.
#
# The rule this function now follows, and which
# tests/testthat/test-p18-corrections.R enforces structurally rather than by
# name, is: anything a module DERIVES from the data must be cleared when the
# data changes. What survives is only what the data step itself owns.
#
# `keep_smoothing = TRUE` is the re-smoothing call: values$data is untouched
# there, only the curves derived from it. So results that are functions of the
# SMOOTHED curves must go, while the mixed models -- which are fitted to the raw
# observations on purpose (see server/06_helpers_mixed.R) -- remain valid and
# are kept. That is the one asymmetry here, and it is deliberate.
dance_reset_analyses <- function(values, keep_smoothing = FALSE) {
  if (!keep_smoothing) {
    values$smooth_data <- NULL
    values$fd_obj <- NULL
    values$smooth_fit_metrics <- NULL
    values$smoothing_avg_metrics <- NULL
    # smoothing diagnostics describe a dataset, not just a smoothing choice
    values$cv_results <- NULL
    values$nbasis_gcv <- NULL
    values$reml_profile <- NULL
    values$gam_reml_fit <- NULL
    values$gam_data_label <- NULL
    # fitted to values$data, so a re-smooth does not invalidate them but a new
    # dataset or a new variable selection does
    values$mixed_results <- NULL
    values$shift_model <- NULL     # the warping tab's shift model, on the raw data
    values$dlmo_results <- NULL    # DLMO: estimated on the raw samples too
  }
  values$pca_results <- NULL
  values$warping_results <- NULL
  values$fanova_results <- NULL
  values$pairwise_results <- NULL
  values$clustering_results <- NULL
  values$cluster_optimization <- NULL
  values$reg_model <- NULL
  values$fmer_fit <- NULL
  values$fmer_settings <- NULL
  values$fmer_contrasts <- NULL
  values$fmer_items <- NULL
  values$fmer_cv <- NULL
  values$fmer_insample <- NULL
  values$fmer_sens <- NULL
  values$fmer_infl <- NULL
  values$fmer_boot <- NULL
  values$harmonic_model <- NULL
  # P18.1, found by the structural guard rather than by the review: these are
  # analysis results too, and pca_anova is a third one the report reads.
  values$pca_anova <- NULL
  values$fanova_selected_groups <- NULL
  invisible(NULL)
}
