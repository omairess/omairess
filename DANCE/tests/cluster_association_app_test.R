# ==============================================================================
# tests/cluster_association_app_test.R -- cluster x group association
#
# Two groups with different curve shapes, clustered with k-means: the
# association test on the Clustering tab reports the chi-square and the
# bias-adjusted Cramér's V with its size word, and the exported script
# reproduces both on the app's cluster assignments.
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
`%||%` <- function(a, b) if (is.null(a)) b else a
suppressPackageStartupMessages({ library(shiny); library(shinydashboard); library(DT); library(plotly)
  for (p in c("fda", "shinyWidgets")) if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE) })
app_dir <- if (dir.exists("server")) "." else "DANCE"
dance_source <- function(file, envir) { eval(parse(file, encoding = "UTF-8"), envir = envir); invisible(NULL) }
server_files <- sort(list.files(file.path(app_dir, "server"), full.names = TRUE, pattern = "[.]R$"))
failures <- 0L
chk <- function(cond, good, bad) if (isTRUE(cond)) cat("ok  :", good, "\n") else { cat("FAIL:", bad, "\n"); failures <<- failures + 1L }
if (!requireNamespace("effectsize", quietly = TRUE)) { cat("SKIP: effectsize is not installed\n"); quit(status = 0) }

set.seed(11)
tt <- sprintf("%02d:00", 0:23); n <- 30
grp <- rep(c("a", "b"), each = n / 2)
m <- t(sapply(seq_len(n), function(i) 5 + (if (grp[i] == "a") 2 else -2) * cos(2 * pi * (0:23) / 24) + rnorm(24, 0, 0.8)))
m[c(3, 20), ] <- m[c(20, 3), ]                         # two curves in the "wrong" group: V below 1
d <- data.frame(ID = sprintf("P%02d", 1:n), group = grp, round(m, 3)); names(d)[-(1:2)] <- tt
csv <- tempfile(fileext = ".csv"); write.csv(d, csv, row.names = FALSE)

server <- function(input, output, session) for (f in server_files) dance_source(f, envir = environment())
testServer(server, {
  session$setInputs(datafile = list(name = "curves.csv", datapath = csv), header = TRUE, sep = ",",
                    data_format = "wide", load_data = 1)
  session$setInputs(sel_data_vars = tt, sel_cov_vars = "group", subject_id_var = "ID", apply_selection = 1)
  session$setInputs(cluster_data_type = "raw", cluster_standardize = "none", clustering_method = "standard",
                    n_clusters = 2, kmeans_nstart = 10, kmeans_iter = 100, run_clustering = 1)
  cr <- values$clustering_results
  chk(!is.null(cr) && length(cr$cluster_assignments) == n, "the clustering ran", "the clustering did not run")
  txt <- output$cluster_group_test
  a <- dance_cluster_association(cr$cluster_assignments, values$group_labels)
  chk(isTRUE(a$ok) && is.finite(a$V) && grepl("Cramér's V (bias-adjusted) = ", txt, fixed = TRUE) &&
        grepl(a$V_size, txt, fixed = TRUE) && grepl("Funder & Ozer, 2019", txt, fixed = TRUE),
      sprintf("the tab gives Cramér's V = %.2f (%s) with its benchmarks", a$V, a$V_size),
      "the tab's effect size is missing")
  code <- paste(generate_analysis_code(full = TRUE), collapse = "\n")
  env <- new.env(parent = globalenv()); env$dance_input_data <- values$data
  # the script's k-means section needs fda.usc; without it, run the association
  # block alone (it reads the app's assignments, written into the script)
  if (!requireNamespace("fda.usc", quietly = TRUE)) {
    L <- strsplit(code, "\n")[[1]]
    i <- grep("^# Cluster x group association", L)[1]; j <- grep("^print\\(cluster_assoc", L)[1]
    code <- paste(c('`%||%` <- function(a, b) if (is.null(a)) b else a', L[i:j]), collapse = "\n")
    cat("   (fda.usc not installed: running the association block of the script only)\n")
  }
  ok <- tryCatch({ eval(parse(text = code), envir = env); TRUE },
                 error = function(e) { cat("   script error:", conditionMessage(e), "\n"); FALSE })
  sa <- if (ok) env$cluster_assoc else NULL
  chk(ok && !is.null(sa) && isTRUE(all.equal(unlist(sa[c("chisq", "df", "p", "V", "V_lo", "V_hi")]),
                                              unlist(a[c("chisq", "df", "p", "V", "V_lo", "V_hi")]))),
      "the exported script reproduces the chi-square and Cramér's V",
      "the script's association test differs from the app's")
})
cat(if (failures) sprintf("\n%d CHECK(S) FAILED\n", failures) else "\nALL CHECKS PASSED\n")
quit(status = as.integer(failures > 0))
