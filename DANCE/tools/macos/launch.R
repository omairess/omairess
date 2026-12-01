# ==============================================================================
# DANCE.app/Contents/Resources/launch.R -- start DANCE as a desktop app
#
#   Rscript launch.R <app directory> <support directory>
#
# 1. Packages go into the user's own library, <support>/library
#    (~/Library/Application Support/DANCE/library), so nothing needs
#    administrator rights and the system R library is not touched.
# 2. The packages DANCE needs are read from app.R itself (required_packages,
#    optional_packages, github_packages): one list, the app's own.
# 3. Missing ones are NAMED and installed ONLY ON A YES, as app.R itself does
#    (P2.2 / P21): a dialog lists each one with what it is for. The versions
#    installed are written to the log. Optional packages the user declined are
#    not offered again (delete <support>/declined to be asked again).
# 4. DANCE starts on a free local port and opens in the default browser; it
#    stops a few seconds after the last DANCE tab is closed (app.R).
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
app_dir <- normalizePath(args[1]); support <- args[2]
lib <- file.path(support, "library")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
on_mac <- nzchar(Sys.which("osascript"))
cat("R", as.character(getRversion()), "| library:", lib, "\n")

# ---- the app's own package lists ---------------------------------------------
pk <- new.env()
for (x in parse(file.path(app_dir, "app.R"), encoding = "UTF-8"))
  if (is.call(x) && identical(as.character(x[[1]]), "<-") && is.name(x[[2]]) &&
      as.character(x[[2]]) %in% c("required_packages", "optional_packages", "github_packages"))
    eval(x, pk)
have <- function(p) requireNamespace(p, quietly = TRUE)
miss_req <- pk$required_packages[!vapply(pk$required_packages, have, logical(1))]
opt <- pk$optional_packages
declined_file <- file.path(support, "declined")
declined <- if (file.exists(declined_file)) readLines(declined_file) else character(0)
miss_opt <- setdiff(names(opt)[!vapply(names(opt), have, logical(1))], declined)

dialog <- function(text, buttons = c("OK"), default = length(buttons)) {
  if (!on_mac) { cat(text, "\n"); return(Sys.getenv("DANCE_ANSWER", buttons[default])) }
  esc <- function(s) gsub("\"", "\\\\\"", s)
  scr <- sprintf('display dialog "%s" with title "DANCE" buttons {%s} default button %d',
                 esc(text), paste(sprintf('"%s"', esc(buttons)), collapse = ", "), default)
  out <- tryCatch(system2("osascript", c("-e", shQuote(scr)), stdout = TRUE, stderr = FALSE),
                  error = function(e) "", warning = function(w) "")
  b <- sub("^button returned:", "", out[grepl("^button returned:", out)])
  if (length(b)) b else buttons[1]
}
notify <- function(text) if (on_mac)
  try(system2("osascript", c("-e", shQuote(sprintf('display notification "%s" with title "DANCE"', text)))),
      silent = TRUE)

# ---- offer to install, once, everything at once ------------------------------
if (length(miss_req) || length(miss_opt)) {
  txt <- c(if (length(miss_req)) c("Needed to start:", paste0("  ", miss_req)),
           if (length(miss_opt)) c("", "Optional (each one only switches a feature on):",
                                   sprintf("  %s: %s", miss_opt, opt[miss_opt])),
           "", sprintf("They will be downloaded from CRAN%s and installed into",
                       if (any(miss_opt %in% names(pk$github_packages))) " (dlmoR from GitHub)" else ""),
           "~/Library/Application Support/DANCE/library.",
           "The first time, this takes a few minutes.")
  ans <- dialog(paste(c("DANCE needs some R packages that are not installed.", "", txt), collapse = "\n"),
                c(if (length(miss_req)) "Quit" else "Not now", "Install"), 2)
  if (identical(ans, "Install")) {
    todo <- c(miss_req, miss_opt)
    cran <- setdiff(todo, names(pk$github_packages)); gh <- intersect(todo, names(pk$github_packages))
    notify("Installing R packages. DANCE opens when this is done.")
    if (length(cran)) try(utils::install.packages(cran, lib = lib, dependencies = c("Depends", "Imports", "LinkingTo")))
    if (length(gh)) {
      if (!have("remotes")) try(utils::install.packages("remotes", lib = lib))
      for (p in gh) try(remotes::install_github(pk$github_packages[[p]], upgrade = "never", lib = lib))
    }
    got <- todo[vapply(todo, have, logical(1))]
    if (length(got)) cat("Installed:", paste(sprintf("%s %s", got, vapply(got, function(p)
      as.character(utils::packageVersion(p)), "")), collapse = ", "), "\n")
    miss_req <- miss_req[!vapply(miss_req, have, logical(1))]
  } else if (length(miss_opt)) {
    writeLines(unique(c(declined, miss_opt)), declined_file)       # not offered again
  }
  if (length(miss_req)) {
    dialog(paste0("DANCE cannot start without: ", paste(miss_req, collapse = ", "),
                  ".\n\nOpen DANCE again to install them, or see ~/Library/Logs/DANCE.log."))
    quit(status = 1, save = "no")
  }
}

# ---- start --------------------------------------------------------------------
Sys.setenv(DANCE_NO_INSTALL = "1")          # app.R: nothing to ask here, it was asked above
options(dance.desktop = TRUE)               # app.R: stop when the last tab closes
port <- httpuv::randomPort()
running <- file.path(support, "running")
writeLines(paste(Sys.getpid(), port), running)
on.exit(unlink(running), add = TRUE)
setwd(app_dir)
cat("DANCE at http://127.0.0.1:", port, "\n", sep = "")
shiny::runApp(app_dir, port = port, host = "127.0.0.1",
              launch.browser = !identical(Sys.getenv("DANCE_NO_BROWSER"), "1"))
unlink(running)
