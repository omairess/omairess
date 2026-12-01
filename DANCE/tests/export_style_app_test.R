# ==============================================================================
# tests/export_style_app_test.R -- exported figures follow the "Plot style"
#
# Legacy (the default) must give exactly the figure the app gave before the
# control existed; Restyled must give the softened one. Checked on the
# alignment PNG export and the group preview, through the app.
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
`%||%` <- function(a, b) if (is.null(a)) b else a
suppressPackageStartupMessages({ library(shiny); library(shinydashboard); library(DT); library(plotly)
  for (p in c("fda", "shinyWidgets")) if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE) })
app_dir <- if (dir.exists("server")) "." else "DANCE"
dance_source <- function(file, envir) { eval(parse(file, encoding = "UTF-8"), envir = envir); invisible(NULL) }
server_files <- sort(list.files(file.path(app_dir, "server"), full.names = TRUE, pattern = "[.]R$"))
server <- function(input, output, session) for (f in server_files) dance_source(f, envir = environment())
failures <- 0L
chk <- function(cond, good, bad) if (isTRUE(cond)) cat("ok  :", good, "\n") else { cat("FAIL:", bad, "\n"); failures <<- failures + 1L }
md5 <- function(f) unname(tools::md5sum(f))
testServer(server, {
  session$setInputs(generate_with_groups = TRUE, n_groups = 3, generate_sample = 1)
  session$setInputs(smooth_method = "manual", n_basis_manual = 12, smooth_factor = 4, is_cyclic = FALSE,
                    use_real_time = FALSE, allow_extrapolation = FALSE, constrain_bounds = FALSE,
                    min_bound = 0, max_bound = 1, n_basis = 12, apply_smooth = 1)
  f0 <- output$download_alignment_plot                       # no style chosen: the old figure
  session$setInputs(plot_style = "legacy"); f1 <- output$download_alignment_plot
  session$setInputs(plot_style = "restyled"); f2 <- output$download_alignment_plot
  chk(md5(f0) == md5(f1), "legacy: the exported PNG is byte-for-byte the figure without the control",
      "legacy changed the exported figure")
  chk(md5(f1) != md5(f2), "restyled: the exported PNG is restyled", "restyled did not change the exported figure")
  session$setInputs(plot_style = "legacy");   p1 <- output$group_preview_plot$src
  session$setInputs(plot_style = "restyled"); p2 <- output$group_preview_plot$src
  chk(!identical(p1, p2), "the group preview follows the style", "the group preview ignores the style")
})
cat(sprintf("\n%s\n", if (failures == 0) "ALL CHECKS PASSED" else sprintf("%d CHECK(S) FAILED", failures)))
if (failures > 0) quit(status = 1)
