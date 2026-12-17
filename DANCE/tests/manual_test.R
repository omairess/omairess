# ==============================================================================
# tests/manual_test.R -- the user manual (www/DANCE_manual.html) matches the app
#
#   * every tab of the sidebar has a section in the manual (a new tab without
#     one fails here);
#   * every link of the table of contents leads to a section;
#   * every on-screen label the manual quotes (<span class="ui">) is a label
#     the app's code actually shows, so a renamed button is caught;
#   * the Help tab shows the manual.
# Needs no packages. Run from DANCE/:  Rscript tests/manual_test.R
# ==============================================================================
app_dir <- if (file.exists("app.R")) "." else "DANCE"
failures <- 0L
chk <- function(cond, good, bad) if (isTRUE(cond)) cat("ok  :", good, "\n") else { cat("FAIL:", bad, "\n"); failures <<- failures + 1L }
rd <- function(f) paste(readLines(file.path(app_dir, f), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
html <- rd("www/DANCE_manual.html")
app <- rd("app.R")

# the sidebar's tabs and the manual section that describes each
section_of <- c(import = "import", preprocess = "smoothing", smooth_diag = "diagnostics", settings = "fpca",
                results = "fpca", fanova = "fanova", pairwise = "posthoc", fosr = "fosr", harmonic = "harmonic",
                dlmo = "dlmo", kmeans = "clustering", export = "export", help = NA)
# (app.R names a tabName only in the sidebar's menu items; the tabs themselves are in ui/)
tabs <- regmatches(app, gregexpr('tabName = "[a-z_]+"', app))[[1]]
tabs <- sub('tabName = "([a-z_]+)"', "\\1", tabs)
chk(length(tabs) >= 12, sprintf("%d sidebar tabs read from app.R", length(tabs)), "the sidebar tabs could not be read")
new <- setdiff(tabs, names(section_of))
chk(!length(new), "every sidebar tab is known to the manual test", paste("tabs with no manual section:", paste(new, collapse = ", ")))
ids <- sub('id="', "", regmatches(html, gregexpr('id="[a-z_]+"', html))[[1]], fixed = TRUE); ids <- sub('"$', "", ids)
want <- stats::na.omit(section_of[intersect(tabs, names(section_of))])
chk(all(want %in% ids), "every tab has its section in the manual", paste("missing sections:", paste(setdiff(want, ids), collapse = ", ")))
FMER <- c("fmer", "hybrid")
chk(all(FMER %in% ids), "the functional mixed-effects and hybrid analyses have sections", "FMER / hybrid sections missing")

# table of contents
links <- sub('href="#', "", regmatches(html, gregexpr('href="#[a-z_]+', html))[[1]], fixed = TRUE)
chk(all(links %in% ids), sprintf("all %d internal links lead to a section", length(links)),
    paste("broken links:", paste(unique(setdiff(links, ids)), collapse = ", ")))

# quoted on-screen labels exist in the app's code (outside the manual)
code <- paste(c(app, vapply(c(list.files(file.path(app_dir, "ui"), full.names = TRUE, pattern = "[.]R$"),
                              list.files(file.path(app_dir, "server"), full.names = TRUE, pattern = "[.]R$")),
                            function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), "")), collapse = "\n")
labs <- regmatches(html, gregexpr('<span class="ui">[^<]+</span>', html))[[1]]
labs <- unique(gsub("&amp;", "&", sub('</span>$', "", sub('^<span class="ui">', "", labs))))
# labels of the operating system or of the window, not of DANCE's code
outside <- c("DANCE", "System Settings → Privacy & Security", "Open Anyway", "Install", "−", "+", "Ticks", "Quit DANCE")
norm <- function(x) gsub("\\s+", " ", tolower(x))
code_n <- norm(gsub("\\\\u00b1", "±", code))
# "Tab → Button" paths: each part must be a label
found <- function(l) all(vapply(strsplit(l, " → ", fixed = TRUE)[[1]], function(p) p %in% outside || grepl(norm(p), code_n, fixed = TRUE), logical(1)))
miss <- labs[!labs %in% outside & !vapply(labs, found, logical(1))]
chk(!length(miss), sprintf("all %d quoted on-screen labels are labels in the app", length(labs)),
    paste("labels not found in the app:", paste(miss, collapse = " | ")))

# the Help tab shows it
help_ui <- rd("ui/95_help.R")
chk(grepl('tags$iframe(src = "DANCE_manual.html"', help_ui, fixed = TRUE) && grepl("ui_tab_help", app, fixed = TRUE) &&
      grepl('tabName = "help"', app, fixed = TRUE), "the Help tab shows the manual", "the Help tab is not wired")

if (failures) { cat(sprintf("\n%d CHECK(S) FAILED\n", failures)); quit(status = 1) } else cat("\nALL CHECKS PASSED\n")
