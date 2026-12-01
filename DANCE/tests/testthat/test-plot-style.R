# ==============================================================================
# tests/testthat/test-plot-style.R -- "Plot style": legacy (default) or restyled
#
# Display only. "Legacy" leaves every colour and the base-R graphics state as
# they were. "Restyled" softens each colour by one rule, written twice -- in R
# for the base-R plots (dance_soften_color) and in JavaScript for the plotly
# plots (www/dance-plot-style.js) -- so the two are checked against each other.
# Groups must stay distinguishable: each keeps its own hue.
# ==============================================================================
app_dir <- if (dir.exists("server")) "." else if (dir.exists("../../server")) "../.." else "DANCE"
ev <- new.env()
sys.source(file.path(app_dir, "server", "02b_helpers_palette.R"), envir = ev)

cols <- c(ev$DANCE_GROUP_COLORS, ev$DANCE_GROUP_COLORS_EXTRA, "red", "black", "#1F6B4A", "gray70",
          "darkgreen", "lightblue", "#c0392b", "#52514e", "#00b0be80")

test_that("legacy changes nothing", {
  st <- ev$dance_base_plot_style("legacy")
  expect_identical(st(cols), cols)
  op <- graphics::par(no.readonly = TRUE); grDevices::pdf(NULL)
  p0 <- graphics::par(no.readonly = TRUE); ev$dance_base_plot_style("legacy"); p1 <- graphics::par(no.readonly = TRUE)
  grDevices::dev.off()
  expect_identical(p0, p1)
})

test_that("restyled keeps white, transparency and alpha, and every group's own hue", {
  s <- ev$dance_soften_color(c("white", "transparent", "#00b0be80", NA))
  expect_equal(toupper(s[1]), "#FFFFFFFF"); expect_identical(s[2], "transparent"); expect_true(is.na(s[4]))
  expect_equal(grDevices::col2rgb(s[3], alpha = TRUE)[4], 128)
  hue <- function(x) grDevices::rgb2hsv(grDevices::col2rgb(x))[1, ]
  g <- ev$DANCE_GROUP_COLORS
  expect_lt(max(abs(hue(ev$dance_soften_color(g)) - hue(g))), 0.01)       # the same hue
  expect_equal(length(unique(ev$dance_soften_color(g))), length(g))       # still four colours
})

test_that("the R rule and the JavaScript rule give the same colours", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node is not installed")
  js <- normalizePath(file.path(app_dir, "www", "dance-plot-style.js"))
  hexes <- grDevices::rgb(t(grDevices::col2rgb(cols)), maxColorValue = 255)   # the JS side reads hex
  drv <- tempfile(fileext = ".js")
  writeLines(c(
    "var noop = function () {};",
    "global.document = { readyState: 'complete', body: { classList: { contains: function () { return false; }, toggle: noop, add: noop } },",
    "  createElement: function () { return { getContext: function () { return {}; } }; },",
    "  querySelectorAll: function () { return []; }, querySelector: function () { return null; }, addEventListener: noop };",
    "global.window = global; global.localStorage = { getItem: function () { return null; }, setItem: noop };",
    sprintf("require(%s);", deparse(js)),
    sprintf("var cols = %s;", jsonlite::toJSON(hexes)),
    "console.log(cols.map(function (c) { return window.dancePlotStyle.soften(c); }).join('\\n'));"), drv)
  out <- system2(node, drv, stdout = TRUE, stderr = TRUE)
  expect_length(out, length(hexes))
  rgb_js <- t(vapply(regmatches(out, regexpr("[0-9]+,[0-9]+,[0-9]+", out)), function(v) as.numeric(strsplit(v, ",")[[1]]), numeric(3)))
  rgb_r <- t(grDevices::col2rgb(ev$dance_soften_color(hexes)))
  expect_lte(max(abs(rgb_js - rgb_r)), 1)                                 # rounding only
})
