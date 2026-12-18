# ==============================================================================
# tests/macos_app_test.R -- the macOS app bundle (tools/macos)
#
# Builds DANCE.app, checks its structure, and runs its launcher the way the
# Finder would (on Linux the macOS dialogs are replaced by the console and an
# answer given in DANCE_ANSWER): the package lists are read from app.R, an
# optional package that is declined is remembered, the app answers on its port,
# a second launch does not start a second copy, and DANCE stops by itself once
# its last browser tab has been closed.
# ==============================================================================
.libPaths(c("~/Rlib", .libPaths()))
failures <- 0L
chk <- function(cond, good, bad) if (isTRUE(cond)) cat("ok  :", good, "\n") else { cat("FAIL:", bad, "\n"); failures <<- failures + 1L }
app_dir <- normalizePath(if (dir.exists("server")) "." else "DANCE")
out <- file.path(tempdir(), "macbuild"); unlink(out, recursive = TRUE)
res <- system2("bash", c(file.path(app_dir, "tools", "macos", "build_app.sh"), out), stdout = TRUE, stderr = TRUE)
app <- file.path(out, "DANCE.app")
chk(dir.exists(app) && file.exists(file.path(out, "DANCE-macOS.zip")), "DANCE.app and DANCE-macOS.zip built",
    paste("the build failed:", paste(tail(res, 5), collapse = " / ")))

exe <- file.path(app, "Contents", "MacOS", "DANCE")
plist <- paste(readLines(file.path(app, "Contents", "Info.plist")), collapse = "\n")
chk(file.access(exe, 1) == 0 && grepl("<key>CFBundleExecutable</key><string>DANCE</string>", plist, fixed = TRUE) &&
      grepl("<key>CFBundleIconFile</key><string>DANCE</string>", plist, fixed = TRUE) &&
      file.exists(file.path(app, "Contents", "Resources", "DANCE.icns")) &&
      grepl("<key>LSUIElement</key><true/>", plist, fixed = TRUE) &&
      grepl("<key>NSAppSleepDisabled</key><true/>", plist, fixed = TRUE),
    "an executable launcher, an Info.plist naming it, the icon, no Dock icon (LSUIElement) and no App Nap",
    "the bundle's launcher, Info.plist or icon is wrong")
chk(identical(readBin(file.path(app, "Contents", "Resources", "DANCE.icns"), "raw", 4), charToRaw("icns")),
    "the icon is an icns file", "the icon is not an icns file")
chk(all(file.exists(file.path(app, "Contents", "Resources", "app", c("app.R", "server", "ui", "www/dance-theme.css")))),
    "the app itself is inside the bundle", "the app files are missing from the bundle")
zl <- system2("unzip", c("-Z", file.path(out, "DANCE-macOS.zip")), stdout = TRUE)
chk(any(grepl("^-rwx.*DANCE.app/Contents/MacOS/DANCE$", zl)), "the zip keeps the launcher executable",
    "the zip lost the launcher's executable bit")

# ---- the launcher, as the Finder would run it --------------------------------
home <- file.path(tempdir(), "home"); unlink(home, recursive = TRUE); dir.create(home)
sup <- file.path(home, "Library", "Application Support", "DANCE")
logf <- file.path(home, "Library", "Logs", "DANCE.log")
env <- c(HOME = home, R_LIBS = paste(.libPaths(), collapse = ":"), DANCE_NO_BROWSER = "1",
         DANCE_ANSWER = "Not now", LANG = "C.UTF-8")
lo <- file.path(tempdir(), "launch.out")
cmd <- sprintf("%s %s > %s 2>&1; echo EXIT $? >> %s",
               paste(sprintf("%s=%s", names(env), shQuote(env)), collapse = " "), shQuote(exe), shQuote(lo), shQuote(lo))
system2("bash", c("-c", shQuote(cmd)), wait = FALSE, stdout = FALSE, stderr = FALSE)
run_file <- file.path(sup, "running"); t0 <- Sys.time()
while (!(file.exists(run_file) && file.exists(logf) && any(grepl("Listening", readLines(logf, warn = FALSE)))) &&
       difftime(Sys.time(), t0, units = "secs") < 240) Sys.sleep(1)
port <- if (file.exists(run_file)) strsplit(readLines(run_file), " ")[[1]][2] else NA
ok_http <- !is.na(port) && tryCatch({ con <- url(sprintf("http://127.0.0.1:%s/", port)); x <- readLines(con, warn = FALSE); close(con)
                                      any(grepl("DANCE", x)) }, error = function(e) FALSE)
chk(ok_http, sprintf("DANCE answers on its own port (%s)", port), "DANCE did not start")
req <- new.env()
for (x in parse(file.path(app_dir, "app.R"), encoding = "UTF-8"))
  if (is.call(x) && identical(as.character(x[[1]]), "<-") && is.name(x[[2]]) &&
      as.character(x[[2]]) %in% c("optional_packages")) eval(x, req)
missing_opt <- names(req$optional_packages)[!vapply(names(req$optional_packages), requireNamespace, logical(1), quietly = TRUE)]
dec <- if (file.exists(file.path(sup, "declined"))) readLines(file.path(sup, "declined")) else character(0)
chk(setequal(dec, missing_opt), sprintf("the declined optional packages are remembered (%s)", paste(dec, collapse = ", ")),
    "the declined packages were not recorded as asked")
second <- system2("bash", c("-c", shQuote(sprintf("HOME=%s %s", shQuote(home), shQuote(exe)))), stdout = TRUE, stderr = TRUE)
chk(any(grepl(sprintf("running at http://127.0.0.1:%s", port), second)), "a second launch opens the running copy",
    "a second launch did not find the running copy")
# a browser opens the app and closes it: DANCE stops by itself
js <- file.path(tempdir(), "close.js")
writeLines(c("const { chromium } = require('playwright');",
             "(async () => { const b = await chromium.launch(); const p = await b.newPage();",
             sprintf("  await p.goto('http://127.0.0.1:%s'); await p.waitForTimeout(6000); await p.close(); await b.close(); })();", port)), js)
has_pw <- nzchar(Sys.which("node")) &&
  identical(suppressWarnings(system2("node", c("-e", shQuote("require('playwright')")), stdout = FALSE, stderr = FALSE)), 0L)
if (has_pw && !is.na(port)) {
  system2("node", js)
  t1 <- Sys.time()
  while (!any(grepl("^EXIT", if (file.exists(lo)) readLines(lo, warn = FALSE) else "")) &&
         difftime(Sys.time(), t1, units = "secs") < 40) Sys.sleep(1)
  el <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  chk(any(grepl("^EXIT 0$", readLines(lo, warn = FALSE))) && !file.exists(run_file),
      sprintf("DANCE stopped by itself %.0f s after its tab closed, cleanly", el),
      "DANCE did not stop after its tab was closed")
  chk(any(grepl("no window open for 10 s; stopping", readLines(logf, warn = FALSE))),
      "the log records why DANCE stopped when its window closed", "the log does not say why DANCE stopped")
} else cat("skip: node with playwright, or the port, is unavailable; the stop is not checked\n")
# ---- the app window (Chromium app mode), and stopping when its browser quits -----
start_launcher <- function(extra_env, tag) {
  # a fresh log for each phase, so a wait never matches an earlier phase's lines
  unlink(c(run_file, logf)); lo2 <- file.path(tempdir(), paste0("launch_", tag, ".out")); unlink(lo2)
  e <- c(HOME = home, R_LIBS = paste(.libPaths(), collapse = ":"), DANCE_ANSWER = "Not now", LANG = "C.UTF-8", extra_env)
  cmd <- sprintf("%s %s > %s 2>&1; echo EXIT $? >> %s",
                 paste(sprintf("%s=%s", names(e), shQuote(e)), collapse = " "), shQuote(exe), shQuote(lo2), shQuote(lo2))
  system2("bash", c("-c", shQuote(cmd)), wait = FALSE, stdout = FALSE, stderr = FALSE)
  t0 <- Sys.time()
  while (!(file.exists(run_file) && file.exists(logf) && any(grepl("Listening", readLines(logf, warn = FALSE)))) &&
         difftime(Sys.time(), t0, units = "secs") < 120) Sys.sleep(1)
  lo2
}
wait_exit <- function(lo2, secs = 40) {
  t0 <- Sys.time()
  while (!any(grepl("^EXIT", if (file.exists(lo2)) readLines(lo2, warn = FALSE) else "")) &&
         difftime(Sys.time(), t0, units = "secs") < secs) Sys.sleep(1)
  list(code = grep("^EXIT", readLines(lo2, warn = FALSE), value = TRUE), secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
chrome <- Sys.glob("/opt/pw-browsers/chromium*/chrome-linux*/chrome")[1]
if (!is.na(chrome)) {
  lo2 <- start_launcher(c(DANCE_APP_BROWSER = chrome, DANCE_APP_BROWSER_ARGS = "--headless=new --no-sandbox"), "window")
  t0 <- Sys.time()
  while (!any(grepl("window opened; 1 open", if (file.exists(logf)) readLines(logf, warn = FALSE) else "")) &&
         difftime(Sys.time(), t0, units = "secs") < 60) Sys.sleep(1)
  lg <- readLines(logf, warn = FALSE)
  wpid <- as.integer(sub(".*\\(process ([0-9]+) ?\\).*", "\\1", tail(grep("Opened an app window", lg, value = TRUE), 1)))
  chk(length(wpid) == 1 && any(grepl("window opened; 1 open", lg)),
      "DANCE opens in its own app window, which connects", "the app window did not open or connect")
  # REGRESSION: on macOS the window search once failed, and DANCE took its own
  # open window for closed and stopped 4 s after starting. With the window
  # open, it must still be running half a minute later.
  chk(!any(grepl("process NA", lg)), "the window's process is found", "the window's process was not found")
  Sys.sleep(30)
  chk(file.exists(run_file) && !any(grepl("stopping", readLines(logf, warn = FALSE))),
      "with its window open, DANCE is still running 30 s later", "DANCE stopped although its window was open")
  if (length(wpid) == 1 && is.finite(wpid)) tools::pskill(wpid)        # the user quits the window's browser
  r <- wait_exit(lo2)
  chk(identical(r$code, "EXIT 0") && any(grepl("the window's browser quit; stopping", readLines(logf, warn = FALSE))),
      sprintf("quitting the window's browser stops DANCE (%.0f s)", r$secs), "DANCE kept running after its window's browser quit")
} else cat("skip: no Chromium here; the app window is not checked\n")

# ---- the launcher itself stopped from outside: R and the window go with it -----------
if (!is.na(chrome)) {
  lo4 <- start_launcher(c(DANCE_APP_BROWSER = chrome, DANCE_APP_BROWSER_ARGS = "--headless=new --no-sandbox"), "term")
  t0 <- Sys.time()
  while (!file.exists(file.path(sup, "window.pid")) && difftime(Sys.time(), t0, units = "secs") < 60) Sys.sleep(1)
  wp <- as.integer(readLines(file.path(sup, "window.pid")))
  lp <- as.integer(system2("pgrep", c("-f", shQuote(paste0("^/bin/bash ", exe))), stdout = TRUE))
  for (x in lp) tools::pskill(x)                                  # as logout or Activity Monitor would
  Sys.sleep(3)
  alive <- function(p) isTRUE(tools::pskill(p, 0L))
  chk(length(lp) >= 1 && !alive(wp) && !file.exists(run_file),
      "stopping the launcher from outside also stops DANCE and closes its window",
      "the launcher was stopped but DANCE or its window kept running")
}

# ---- the Quit DANCE button ---------------------------------------------------------
if (has_pw) {
  lo3 <- start_launcher(c(DANCE_NO_BROWSER = "1"), "quit")
  port3 <- strsplit(readLines(run_file), " ")[[1]][2]
  js3 <- file.path(tempdir(), "quit.js")
  writeLines(c("const { chromium } = require('playwright');",
               "(async () => { const b = await chromium.launch(); const p = await b.newPage();",
               sprintf("  await p.goto('http://127.0.0.1:%s'); await p.waitForTimeout(5000);", port3),
               "  const errs = []; p.on('pageerror', e => errs.push(e.message));",
               "  await p.click('#dance_quit'); await p.waitForTimeout(2000);",
               "  console.log('BODY:' + (await p.textContent('body')).replace(/\\s+/g, ' '));",
               "  console.log('ERRS:' + errs.join(' ; ')); await b.close(); })();"), js3)
  out3 <- system2("node", js3, stdout = TRUE, stderr = TRUE, env = paste0("NODE_PATH=", Sys.getenv("NODE_PATH")))
  r <- wait_exit(lo3, 20)
  chk(identical(r$code, "EXIT 0") && any(grepl("Quit DANCE pressed; stopping", readLines(logf, warn = FALSE))),
      "the Quit DANCE button stops DANCE at once", "the Quit DANCE button did not stop DANCE")
  chk(any(grepl("BODY:.*DANCE has stopped", out3)) && !any(grepl("handler must be a function", out3)),
      "the window then says DANCE has stopped (the message handler is registered)",
      sprintf("the window was not told DANCE stopped: %s", paste(out3, collapse = " | ")))
}

# ---- a DANCE left running from another build is stopped, not reused --------------
# (a user's Mac opened an older version still running in the background, whose
# window then went grey when it stopped)
loA <- start_launcher(c(DANCE_NO_BROWSER = "1"), "old")
ra <- strsplit(readLines(run_file), " ")[[1]]
chk(length(ra) == 3 && identical(ra[3], readLines(file.path(app, "Contents", "Resources", "BUILD"))[1]),
    "the running file records the build", "the running file does not record the build")
writeLines(paste(ra[1], ra[2], "an-older-build"), run_file)        # as if an older version were running
loB <- file.path(tempdir(), "launch_new.out"); unlink(loB)
eB <- c(HOME = home, R_LIBS = paste(.libPaths(), collapse = ":"), DANCE_ANSWER = "Not now", LANG = "C.UTF-8", DANCE_NO_BROWSER = "1")
system2("bash", c("-c", shQuote(sprintf("%s %s > %s 2>&1; echo EXIT $? >> %s", paste(sprintf("%s=%s", names(eB), shQuote(eB)), collapse = " "),
                                        shQuote(exe), shQuote(loB), shQuote(loB)))), wait = FALSE, stdout = FALSE, stderr = FALSE)
t0 <- Sys.time(); rb <- ra
while (difftime(Sys.time(), t0, units = "secs") < 120) {
  rb <- if (file.exists(run_file)) strsplit(readLines(run_file), " ")[[1]] else rb
  if (length(rb) == 3 && rb[1] != ra[1] && any(grepl(sprintf("Listening on http://127.0.0.1:%s", rb[2]), readLines(logf, warn = FALSE)))) break
  Sys.sleep(1)
}
lgB <- readLines(logf, warn = FALSE)
chk(!isTRUE(tools::pskill(as.integer(ra[1]), 0L)) && rb[1] != ra[1] && any(grepl("stopping an earlier DANCE", lgB)),
    "a DANCE from another build is stopped and a fresh one started", "the launcher reused (or kept) a DANCE from another build")
try(tools::pskill(as.integer(rb[1])), silent = TRUE); wait_exit(loB, 20)

# never leave a DANCE running behind the test
system2("pkill", c("-f", shQuote(exe)), stdout = FALSE, stderr = FALSE)
if (file.exists(run_file)) try(tools::pskill(as.integer(strsplit(readLines(run_file), " ")[[1]][1])), silent = TRUE)
cat(sprintf("\n%s\n", if (failures == 0) "ALL CHECKS PASSED" else sprintf("%d CHECK(S) FAILED", failures)))
if (failures > 0) quit(status = 1)
