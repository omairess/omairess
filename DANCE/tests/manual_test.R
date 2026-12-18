# ==============================================================================
# tests/manual_test.R -- the user manual (www/DANCE_manual.html) matches the app
#
#   * every tab of the sidebar has a section in the manual (a new tab without
#     one fails here);
#   * every link of the table of contents leads to a section;
#   * every on-screen label the manual quotes (<span class="ui">, and every
#     choice it quotes, <span class="opt">) is a label the app's code actually
#     shows, so a renamed button is caught;
#   * every fixed choice of every drop-down and option list in the app (the
#     literal choices of selectInput, radioButtons, checkboxGroupInput,
#     pickerInput, selectizeInput) is explained in the manual, so a new choice
#     without an explanation fails here;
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
                results = "fpcaresults", fanova = "fanova", pairwise = "posthoc", fosr = "fosr", harmonic = "harmonic",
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
dec <- function(x) gsub("&amp;", "&", gsub("&lt;", "<", gsub("&gt;", ">", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)
labs <- regmatches(html, gregexpr('<span class="(ui|opt)">[^<]+</span>', html))[[1]]
labs <- unique(dec(sub('</span>$', "", sub('^<span class="(ui|opt)">', "", labs))))
# labels of the operating system or of the window, not of DANCE's code
outside <- c("DANCE", "System Settings → Privacy & Security", "Open Anyway", "Install", "−", "+", "Ticks", "Quit DANCE")
norm <- function(x) gsub("\\s+", " ", tolower(x))
# R sources write some characters as \uXXXX escapes: decode them before comparing
unesc <- function(x) {
  m <- gregexpr("\\\\u[0-9a-fA-F]{4}", x)[[1]]
  if (m[1] == -1) return(x)
  hx <- regmatches(x, list(m))[[1]]
  for (h in unique(hx)) x <- gsub(h, intToUtf8(strtoi(substring(h, 3), 16L)), x, fixed = TRUE)
  x
}
code_n <- norm(unesc(code))
# "Tab → Button" paths: each part must be a label
found <- function(l) all(vapply(strsplit(l, " → ", fixed = TRUE)[[1]], function(p) p %in% outside || grepl(norm(p), code_n, fixed = TRUE), logical(1)))
miss <- labs[!labs %in% outside & !vapply(labs, found, logical(1))]
chk(!length(miss), sprintf("all %d quoted on-screen labels are labels in the app", length(labs)),
    paste("labels not found in the app:", paste(miss, collapse = " | ")))

# every fixed choice of every drop-down / option list is explained
choice_fns <- c("selectInput", "radioButtons", "checkboxGroupInput", "pickerInput", "selectizeInput")
choice_labels <- character(0)
grab <- function(e) {
  if (!is.call(e)) { if (is.expression(e) || is.list(e)) for (i in seq_along(e)) tryCatch(grab(e[[i]]), error = function(err) NULL); return(invisible()) }
  f <- e[[1]]; fname <- if (is.name(f)) as.character(f) else if (is.call(f) && identical(f[[1]], as.name("::"))) as.character(f[[3]]) else ""
  if (fname %in% choice_fns) {
    a <- as.list(e)[-1]; nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
    pos <- which(!nzchar(nm))
    ch <- if ("choices" %in% nm) a[["choices"]] else if (length(pos) >= 3) a[[pos[3]]] else NULL
    if (is.call(ch) && (identical(ch[[1]], as.name("c")) || identical(ch[[1]], as.name("list")))) {
      cl <- as.list(ch)[-1]; cn <- names(cl); if (is.null(cn)) cn <- rep("", length(cl))
      for (i in seq_along(cl)) {
        lab <- if (nzchar(cn[i])) cn[i] else if (is.character(cl[[i]])) cl[[i]] else NA_character_
        if (!is.na(lab) && !(is.character(cl[[i]]) && !nzchar(cn[i]) && FALSE)) choice_labels <<- c(choice_labels, lab)
      }
    }
  }
  l <- as.list(e)[-1]; for (i in seq_along(l)) tryCatch(grab(l[[i]]), error = function(err) NULL)
}
for (f in c(list.files(file.path(app_dir, "ui"), full.names = TRUE, pattern = "[.]R$"),
            list.files(file.path(app_dir, "server"), full.names = TRUE, pattern = "^[1-9].*[.]R$"), file.path(app_dir, "app.R")))
  grab(parse(f, keep.source = FALSE, encoding = "UTF-8"))
# choice lists kept as named constants (choices = CONSTANT[...]): their labels too
const <- new.env()
for (f in c("09_helpers_pcanova", "08l_helpers_dlmo"))
  tryCatch(sys.source(file.path(app_dir, "server", paste0(f, ".R")), envir = const), error = function(e) NULL)
choice_labels <- c(choice_labels, names(const$DANCE_PC_CORRECTIONS), unname(const$DANCE_DLMO_METHOD_LABEL))
chk(length(const$DANCE_PC_CORRECTIONS) >= 9 && length(const$DANCE_DLMO_METHOD_LABEL) == 3,
    "the constant choice lists (corrections, DLMO methods) are read", "a constant choice list could not be read")
choice_labels <- unique(choice_labels)
# a number (rows to show) and an empty "(choose)" entry explain themselves
choice_labels <- choice_labels[nzchar(trimws(choice_labels)) & !grepl("^[0-9.]+$", choice_labels)]
text_n <- norm(dec(gsub("<[^>]+>", " ", html)))
unexplained <- choice_labels[!vapply(choice_labels, function(l) grepl(norm(l), text_n, fixed = TRUE), logical(1))]
chk(length(choice_labels) > 150 && !length(unexplained),
    sprintf("all %d fixed choices of the app's drop-downs and option lists are explained", length(choice_labels)),
    paste("choices not in the manual:", paste(unexplained, collapse = " | ")))

# the Help tab shows it
help_ui <- rd("ui/95_help.R")
chk(grepl('tags$iframe(src = "DANCE_manual.html"', help_ui, fixed = TRUE) && grepl("ui_tab_help", app, fixed = TRUE) &&
      grepl('tabName = "help"', app, fixed = TRUE), "the Help tab shows the manual", "the Help tab is not wired")

if (failures) { cat(sprintf("\n%d CHECK(S) FAILED\n", failures)); quit(status = 1) } else cat("\nALL CHECKS PASSED\n")
