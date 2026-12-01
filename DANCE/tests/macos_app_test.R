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
      grepl("<key>LSUIElement</key><true/>", plist, fixed = TRUE),
    "an executable launcher, an Info.plist naming it, the icon, and no Dock icon (LSUIElement)",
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
system2("bash", c("-c", shQuote(cmd)), wait = FALSE)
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
} else cat("skip: node with playwright, or the port, is unavailable; the stop is not checked\n")
# never leave a DANCE running behind the test
if (file.exists(run_file)) try(tools::pskill(as.integer(strsplit(readLines(run_file), " ")[[1]][1])), silent = TRUE)
cat(sprintf("\n%s\n", if (failures == 0) "ALL CHECKS PASSED" else sprintf("%d CHECK(S) FAILED", failures)))
if (failures > 0) quit(status = 1)
