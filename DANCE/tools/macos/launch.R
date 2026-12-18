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
# 4. DANCE starts on a free local port and opens in an app window (Chrome,
#    Edge, Brave, Chromium or Vivaldi), or in the default browser without one;
#    it stops when its window closes (app.R, and the window watch below).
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
options(dance.desktop = TRUE)               # app.R: stop when the last window closes
port <- httpuv::randomPort()
url <- sprintf("http://127.0.0.1:%d", port)
running <- file.path(support, "running")
# "<process> <port> <build>": the launcher reuses this copy only for the same build
build_id <- tryCatch(readLines(file.path(dirname(app_dir), "BUILD"), warn = FALSE)[1], error = function(e) "unknown")
writeLines(paste(Sys.getpid(), port, build_id), running)
cat("DANCE build", build_id, "\n")
setwd(app_dir)
cat("DANCE at ", url, "\n", sep = "")

# THE WINDOW. With Chrome, Edge, Brave, Chromium or Vivaldi installed (the
# launcher finds it and passes DANCE_APP_BROWSER), DANCE opens in that
# browser's app mode: a window of its own, no tabs, no address bar, with a
# profile of its own (<support>/window) so it never mixes with the user's
# browsing. Its process is DANCE's: when DANCE stops the window is closed, and
# when the window's browser is quit (Cmd+Q) DANCE stops. Without one of those
# browsers, or with <support>/use-default-browser present, DANCE opens in the
# default browser as a tab.
browser_bin <- Sys.getenv("DANCE_APP_BROWSER")
if (file.exists(file.path(support, "use-default-browser"))) browser_bin <- ""
no_browser <- identical(Sys.getenv("DANCE_NO_BROWSER"), "1")
win_pid <- NA_integer_
prof <- file.path(support, "window")
# THE WINDOW'S PROCESSES are found by the profile directory only DANCE uses
# (it is on every one of their command lines). Not by one process id: Chrome
# can replace its first process while starting. The pattern must not begin
# with "-", or pgrep reads it as an option -- which, on macOS, made every
# search fail and DANCE take its own window for closed.
# The pattern is written "[u]ser-data-dir=": pgrep runs inside a shell whose
# own command line holds the pattern, and "[u]" keeps that shell from matching
# itself (otherwise the window would never be seen to close).
prof_pattern <- paste0("[u]ser-data-dir=", prof)
window_pids <- function() {
  out <- suppressWarnings(tryCatch(system2("pgrep", c("-f", shQuote(prof_pattern)), stdout = TRUE, stderr = FALSE),
                                   error = function(e) character(0)))
  out <- suppressWarnings(as.integer(out)); out[is.finite(out) & out != Sys.getpid()]
}
close_window <- function() {
  p <- window_pids()
  if (length(p)) { tools::pskill(p); cat("Closed the DANCE window\n") }
}
open_window <- function() {
  if (no_browser) return(invisible())
  if (nzchar(browser_bin) && file.exists(browser_bin)) {
    args <- c(paste0("--app=", url), paste0("--user-data-dir=", prof), "--no-first-run",
              "--no-default-browser-check", "--window-size=1440,920",
              strsplit(Sys.getenv("DANCE_APP_BROWSER_ARGS"), " ", fixed = TRUE)[[1]])
    args <- args[nzchar(args)]
    if (identical(Sys.info()[["sysname"]], "Darwin")) {
      # Through LaunchServices ("open -n"), so the window is the browser's own
      # app -- focused, in the Dock, and not counted as part of the background
      # DANCE.app (whose processes macOS may throttle).
      bundle <- dirname(dirname(dirname(browser_bin)))            # .../Google Chrome.app
      system2("open", c("-n", "-a", shQuote(bundle), "--args", shQuote(args)))
    } else {
      system(sprintf("%s %s >/dev/null 2>&1 &", shQuote(browser_bin), paste(shQuote(args), collapse = " ")))
    }
    pid <- integer(0)
    for (i in 1:30) { pid <- window_pids(); if (length(pid)) break; Sys.sleep(0.5) }
    win_pid <<- if (length(pid)) min(pid) else NA_integer_
    cat(sprintf("Opened an app window with %s (process %s)\n", basename(browser_bin), win_pid))
    writeLines(as.character(win_pid), file.path(support, "window.pid"))   # for the launcher's own clean-up
    # The window's browser quit (Cmd+Q): none of its processes is left. Only
    # once the window has been seen, after a 20-second start, and on two
    # checks in a row; if it is never seen, nothing is stopped this way (the
    # window closing still stops DANCE, app.R).
    seen <- length(pid) > 0; misses <- 0L
    watch <- function() {
      n <- length(window_pids())
      if (n) { seen <<- TRUE; misses <<- 0L } else if (seen) misses <<- misses + 1L
      if (seen && misses >= 2L) {
        cat(format(Sys.time(), "%H:%M:%S"), "DANCE: the window's browser quit; stopping\n")
        shiny::stopApp(); return(invisible())
      }
      later::later(watch, 3)
    }
    later::later(watch, 20)
  } else {
    cat("Opening in the default browser\n")
    utils::browseURL(url)
  }
}
later::later(open_window, 0.5)               # once the server is listening

tryCatch(shiny::runApp(app_dir, port = port, host = "127.0.0.1", launch.browser = FALSE),
         finally = {
           unlink(running)
           if (nzchar(browser_bin)) close_window()
           unlink(file.path(support, "window.pid"))
           cat(format(Sys.time(), "%H:%M:%S"), "DANCE: stopped\n")
         })
