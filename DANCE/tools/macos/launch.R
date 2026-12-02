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
writeLines(paste(Sys.getpid(), port), running)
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
alive <- function(pid) is.finite(pid) && isTRUE(tryCatch(tools::pskill(pid, 0L), error = function(e) FALSE))
open_window <- function() {
  if (no_browser) return(invisible())
  if (nzchar(browser_bin) && file.exists(browser_bin)) {
    prof <- file.path(support, "window")
    args <- c(paste0("--app=", url), paste0("--user-data-dir=", prof), "--no-first-run",
              "--no-default-browser-check", "--window-size=1440,920",
              strsplit(Sys.getenv("DANCE_APP_BROWSER_ARGS"), " ", fixed = TRUE)[[1]])
    args <- args[nzchar(args)]
    if (identical(Sys.info()[["sysname"]], "Darwin")) {
      # Through LaunchServices ("open -n"), so the window is the browser's own
      # app -- focused, in the Dock, and not counted as part of the background
      # DANCE.app (whose processes macOS may throttle). Its main process is then
      # found by the profile only DANCE uses.
      bundle <- dirname(dirname(dirname(browser_bin)))            # .../Google Chrome.app
      system2("open", c("-n", "-a", shQuote(bundle), "--args", shQuote(args)))
      pid <- character(0)
      for (i in 1:30) {
        pid <- suppressWarnings(system2("pgrep", c("-o", "-f", shQuote(paste0("--user-data-dir=", prof))),
                                        stdout = TRUE, stderr = FALSE))
        if (length(pid)) break
        Sys.sleep(0.5)
      }
    } else {
      pid <- suppressWarnings(system(sprintf("%s %s >/dev/null 2>&1 & echo $!", shQuote(browser_bin),
                                             paste(shQuote(args), collapse = " ")), intern = TRUE))
    }
    win_pid <<- suppressWarnings(as.integer(pid[length(pid)]))
    cat(sprintf("Opened an app window with %s (process %s)\n", basename(browser_bin), win_pid))
    writeLines(as.character(win_pid), file.path(support, "window.pid"))   # for the launcher's own clean-up
    watch <- function() {
      if (!alive(win_pid)) { cat(format(Sys.time(), "%H:%M:%S"), "DANCE: the window's browser quit; stopping\n")
                             shiny::stopApp(); return(invisible()) }
      later::later(watch, 2)
    }
    later::later(watch, 5)
  } else {
    cat("Opening in the default browser\n")
    utils::browseURL(url)
  }
}
later::later(open_window, 0.5)               # once the server is listening

tryCatch(shiny::runApp(app_dir, port = port, host = "127.0.0.1", launch.browser = FALSE),
         finally = {
           unlink(running)
           if (alive(win_pid)) { tools::pskill(win_pid); cat("Closed the DANCE window\n") }
           unlink(file.path(support, "window.pid"))
           cat(format(Sys.time(), "%H:%M:%S"), "DANCE: stopped\n")
         })
