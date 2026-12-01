# ==============================================================================
# tests/testthat/test-theme.R -- the look (www/dance-theme.css) is display only
#
# The stylesheet and its fonts are bundled: no request leaves the app for them,
# and the fonts carry their licence. The stylesheet may change colour, type,
# corners and shadows, but must not hide anything or change what a control does.
# ==============================================================================
app_dir <- if (dir.exists("server")) "." else if (dir.exists("../../server")) "../.." else "DANCE"
css_file <- file.path(app_dir, "www", "dance-theme.css")

test_that("the stylesheet and its fonts are bundled, with their licences", {
  expect_true(file.exists(css_file))
  for (f in c("nunito-latin.woff2", "quicksand-latin.woff2", "OFL-Nunito.txt", "OFL-Quicksand.txt"))
    expect_true(file.exists(file.path(app_dir, "www", "fonts", f)), info = f)
  expect_match(paste(readLines(file.path(app_dir, "www", "fonts", "OFL-Nunito.txt")), collapse = " "),
               "SIL Open Font License")
})

test_that("the stylesheet loads nothing from outside the app and hides nothing", {
  css <- paste(readLines(css_file, warn = FALSE), collapse = "\n")
  css <- gsub("/\\*.*?\\*/", "", css, perl = TRUE)            # rules only, not comments
  expect_false(grepl("https?://|@import", css))
  expect_false(grepl("display\\s*:\\s*none|visibility\\s*:\\s*hidden|pointer-events\\s*:\\s*none", css))
  urls <- regmatches(css, gregexpr("url\\('([^']+)'\\)", css))[[1]]
  for (u in sub("url\\('([^']+)'\\)", "\\1", urls))
    expect_true(file.exists(file.path(app_dir, "www", u)), info = u)
})

test_that("the app links the stylesheet through its own resource path", {
  th <- paste(readLines(file.path(app_dir, "ui", "00_theme.R"), warn = FALSE), collapse = "\n")
  expect_match(th, 'addResourcePath("dance-assets"', fixed = TRUE)
  expect_match(th, 'href = "dance-assets/dance-theme.css"', fixed = TRUE)
})
