# ==============================================================================
# server/02b_helpers_palette.R — ONE group palette for the whole app
#
# WHY THIS EXISTS
# ---------------
# Seven different palettes were in use: 'red'/'blue'/'green' in the fPCA tab,
# Set1 in FoSR, a Brewer-ish set in clustering, firebrick/steelblue/forestgreen
# in the harmonic fit plot, a pastel set in its group-comparison overlay, and
# DANCE_DENSITY_COLORS in the polar density tab. The same age band was a different
# colour in every figure, which makes cross-reading them slow and error-prone.
#
# COLOUR FOLLOWS THE ENTITY, NEVER ITS RANK
# -----------------------------------------
# The subtler half of the problem: every one of those palettes was indexed by
# POSITION. Filter one group out, or sort the levels differently in one tab, and
# the survivors are repainted -- so "the blue group" means different things in
# two figures on the same screen. dance_group_colors() keys on the LEVEL NAME
# through a stable sorted level set, so a group keeps its colour no matter what
# is filtered, dropped or reordered.
#
# THE PALETTE ITSELF: "ALTERNATING LIGHT/DARK PAIRS"
# --------------------------------------------------
# The reporter supplied this palette, as four hue families each with a light and
# a medium member:
#
#     Light Blue  #8fd7d7   Med Blue   #00b0be
#     Light Pink  #ff8ca1   Med Pink   #f45f74
#     Light Green #bdd373   Med Green  #98c127
#     Light Orange#ffcd8e   Med Orange #ffb255
#
# ORDERING. Taken in the order listed, slots 1 and 2 would be the light and the
# medium BLUE -- two series that differ by OKLab dE 14.9 and read as one group
# split in two. A palette of this shape is built to be used one ROW at a time:
# the four hue families are the categorical dimension, light/dark is the
# alternation within a family. So the mediums take slots 1-4 and the lights take
# slots 5-8, which means slot k and slot k+4 are the two members of one family
# and the common 2-, 3- and 4-group figures get the four maximally separated
# hues.
#
# WHAT THE VALIDATOR SAYS ABOUT IT (light mode, --pairs all, the right mode
# here: a scatter or an overlay compares every pair, not just neighbours)
#
#   4 slots, mediums (the reporter's data has four age bands):
#     [FAIL] Lightness band    #ffb255 L 0.820, above the 0.77 ceiling
#     [PASS] Chroma floor
#     [FAIL] CVD separation    #ffb255 <-> #98c127  dE 3.2 (protan)
#     [PASS] Normal-vision     worst dE 16.5
#     [WARN] Contrast          3 of 4 below 3:1 vs the surface
#
#   8 slots: adds a chroma failure (#8fd7d7 C 0.072 and #ffcd8e C 0.098 read as
#   gray), and every light/medium pair within a family is below the 15 dE
#   normal-vision floor -- 7.2 for the two oranges. That is inherent to the
#   design: the pairs are MEANT to read as related. It is not a defect of the
#   palette, it is what the palette is for. Past four groups this app therefore
#   carries identity in LINE DASH as well as hue, and the figures say so.
#
# THE ONE THING THAT MATTERS FOR THIS DATASET is the medium green against the
# medium orange: dE 3.2 under protanopia means two of the four age bands are the
# same colour for roughly 1 in 12 male readers. DANCE_PALETTE_VARIANT switches
# between:
#
#   "supplied" (default) -- the eight hexes exactly as given.
#   "cvd_safe"           -- the same four hue families with the orange deepened
#                           (#ffb255 -> #d38400, same OKLCH hue angle 68.6, L
#                           0.82 -> 0.68) and the green nudged (#98c127 ->
#                           #9ec055). That clears every hard check: lightness
#                           PASS, chroma PASS, normal-vision PASS (worst 15.2),
#                           CVD at the 8.0 target boundary (WARN, relieved by
#                           the legend and the tables every one of these figures
#                           carries).
#
# Change the one constant below to switch; nothing else in the app needs to
# know. The app is light-mode only (shinydashboard on a light surface), so the
# light validation is the applicable one.
# ==============================================================================

# "supplied" = the reporter's hexes verbatim; "cvd_safe" = green/orange
# re-stepped so all-pairs CVD separation clears. See the header.
DANCE_PALETTE_VARIANT <- "supplied"

# The four hue families, medium member -- slots 1-4.
.DANCE_MEDIUMS <- list(
  supplied = c("#00b0be", "#f45f74", "#98c127", "#ffb255"),
  cvd_safe = c("#00b0be", "#f45f74", "#9ec055", "#d38400")
)

# The same four hue families, light member -- slots 5-8. Only ever used
# alongside a dash pattern; see DANCE_GROUP_DASH.
.DANCE_LIGHTS <- c("#8fd7d7", "#ff8ca1", "#bdd373", "#ffcd8e")

DANCE_GROUP_COLORS <- .DANCE_MEDIUMS[[
  if (DANCE_PALETTE_VARIANT %in% names(.DANCE_MEDIUMS)) DANCE_PALETTE_VARIANT else "supplied"
]]

# Hues past the validated four. They are NOT all-pairs separable from the first
# four -- each is the light partner of one of them -- and are only ever used
# together with a dash pattern.
DANCE_GROUP_COLORS_EXTRA <- .DANCE_LIGHTS

# Beyond four slots hue alone is not enough; dash carries identity with it.
# Eight distinct patterns, so slot k and its light partner at slot k+4 never
# share one.
DANCE_GROUP_DASH <- c("solid", "dash", "dot", "dashdot",
                    "longdash", "longdashdot", "dash", "dot")

# The full ramp a caller may draw from, validated prefix first.
dance_group_ramp <- function(n) {
  full <- c(DANCE_GROUP_COLORS, DANCE_GROUP_COLORS_EXTRA)
  if (n <= length(full)) full[seq_len(n)] else rep_len(full, n)
}

# Colours for the harmonic COMPONENTS (H1, H2, ...) and for principal
# components -- a different entity class from groups, but drawn from the same
# palette so one screen never mixes two colour vocabularies. These replaced
# c("green","orange","purple","brown","pink","cyan","magenta","olive"), which
# were unvalidated CSS names.
dance_component_colors <- function(n) dance_group_ramp(n)

# ---- the one function every plot should call --------------------------------
#
# Give it the group levels (in any order, with or without NAs) and it returns a
# NAMED colour vector. Look up by name, never by position:
#
#     cols <- dance_group_colors(levels(g))
#     cols[[as.character(this_group)]]
#
# `all_levels` pins the assignment to the full level set even when the current
# figure shows a subset, so filtering one group out never repaints the others.
dance_group_colors <- function(levels, all_levels = NULL) {
  lv <- as.character(levels)
  lv <- lv[!is.na(lv) & nzchar(lv)]
  ref <- if (!is.null(all_levels)) {
    r <- as.character(all_levels); r[!is.na(r) & nzchar(r)]
  } else lv
  ref <- sort(unique(ref))   # the same order dance_group_reference() produces
  pal <- dance_group_ramp(length(ref))
  names(pal) <- ref
  out <- pal[unique(lv)]
  names(out) <- unique(lv)
  out[is.na(out)] <- "#6f6f6f"   # a level not in the reference set reads gray
  out
}

# The reference order both the colour and the dash lookups index into. Sorting
# is what makes two tabs that received the levels in different orders agree.
dance_group_reference <- function(levels, all_levels = NULL) {
  ref <- as.character(if (is.null(all_levels)) levels else all_levels)
  ref <- ref[!is.na(ref) & nzchar(ref)]
  sort(unique(ref))
}

# The matching dash pattern, keyed exactly as the colours are.
#
# This originally took its reference order from names(dance_group_colors(...)),
# which are in INPUT order rather than the sorted order the colours are assigned
# from -- so a group's dash changed when the levels arrived differently even
# though its colour did not. Both now index the same reference.
dance_group_dashes <- function(levels, all_levels = NULL) {
  ref <- dance_group_reference(levels, all_levels)
  lv <- unique(as.character(levels))
  lv <- lv[!is.na(lv) & nzchar(lv)]
  idx <- match(lv, ref)
  d <- DANCE_GROUP_DASH[((idx - 1) %% length(DANCE_GROUP_DASH)) + 1]
  d[is.na(idx)] <- "solid"
  names(d) <- lv
  d
}

# Same colour with an alpha suffix, for confidence bands and fills. plotly takes
# 8-digit hex, so a band and its line cannot drift apart.
dance_group_fill <- function(hex, alpha = 0.25) {
  a <- sprintf("%02X", as.integer(round(pmax(0, pmin(1, alpha)) * 255)))
  paste0(hex, a)
}

# rgba(), for the places that build a colour string by hand.
dance_group_rgba <- function(hex, alpha = 0.25) {
  m <- grDevices::col2rgb(hex)
  sprintf("rgba(%d,%d,%d,%.3f)", m[1, ], m[2, ], m[3, ], alpha)
}

# Does this figure need dash as well as hue to stay readable? True past the four
# hue families, where the fifth slot is the light partner of the first.
dance_needs_dash <- function(n) n > length(DANCE_GROUP_COLORS)

# ---- roles that are NOT groups ----------------------------------------------
#
# A figure that draws one summary line over one data series still needs colour,
# and the harmonic tab used 'red', 'firebrick' and 'steelblue' for it. Red in
# particular is a problem now: the palette's slot 2 is a pink (#f45f74), so a
# red population-mean line reads as a fifth group. These three roles are
# deliberately OUTSIDE the categorical palette.

# The summary line -- a population mean, a pooled fit. Dark neutral: it is the
# emphasis, not a category, and it must never be confused for one.
DANCE_EMPHASIS <- "#33322e"

# Reference geometry that carries no data: identity lines, y = 0, a confidence
# ellipse over the whole sample.
DANCE_NEUTRAL <- "#7a7873"

# The single data series in a figure that has no grouping. Slot 1, so a plot
# that later gains a grouping variable does not change colour vocabulary.
DANCE_SERIES1 <- unname(DANCE_GROUP_COLORS[1])
DANCE_SERIES2 <- unname(DANCE_GROUP_COLORS[2])

# Status TEXT on a figure ("the fit did not converge"), not a data series.
# Deliberately a dark red rather than plotly's 'red', which at the palette's
# pink is close enough to read as a category.
DANCE_ALERT <- "#a3261f"

# ==============================================================================
# PLOT STYLE: "legacy" (the default, the colours above as they are) or
# "restyled" (the same colours softened to the app's pastel look). DISPLAY ONLY:
# no value, order or group assignment changes, and the exported script and the
# report are not affected.
#
# The rule, applied to every colour a plot draws (www/dance-plot-style.js does
# the same for the interactive plots, in the browser):
#   * white and transparent stay as they are;
#   * near-greys (saturation < 0.12): dark ones become the app's ink
#     (hsl 232, 20%, 36%), lighter ones a lavender-grey of similar lightness;
#   * already-light colours (lightness > 0.82) keep their lightness, with the
#     saturation capped at 0.6;
#   * every other colour keeps its HUE, with saturation brought into
#     [0.42, 0.62] and lightness into [0.56, 0.68] -- softer, but each group
#     keeps its own hue, so groups stay told apart as before.
# Alpha is kept.
# ==============================================================================
dance_soften_color <- function(col) {
  if (!length(col)) return(col)
  out <- col
  ok <- !is.na(col) & nzchar(col) & !tolower(col) %in% c("transparent", "none")
  if (!any(ok)) return(out)
  m <- grDevices::col2rgb(col[ok], alpha = TRUE) / 255
  soft <- vapply(seq_len(ncol(m)), function(j) {
    r <- m[1, j]; g <- m[2, j]; b <- m[3, j]; a <- m[4, j]
    if (r >= 0.98 && g >= 0.98 && b >= 0.98) return(grDevices::rgb(r, g, b, a))
    mx <- max(r, g, b); mn <- min(r, g, b); l <- (mx + mn) / 2; d <- mx - mn
    s <- if (d == 0) 0 else d / (1 - abs(2 * l - 1))
    h <- if (d == 0) 0 else if (mx == r) 60 * (((g - b) / d) %% 6) else if (mx == g) 60 * ((b - r) / d + 2) else 60 * ((r - g) / d + 4)
    if (s < 0.12) {
      if (l < 0.35) { h <- 232; s <- 0.20; l <- 0.36 } else { h <- 245; s <- 0.14; l <- min(0.85, 0.35 + 0.6 * l) }
    } else if (l > 0.82) {
      s <- min(s, 0.6)
    } else {
      s <- min(0.62, max(0.42, 0.75 * s)); l <- min(0.68, max(0.56, l + 0.12))
    }
    cc <- (1 - abs(2 * l - 1)) * s; x <- cc * (1 - abs((h / 60) %% 2 - 1)); m0 <- l - cc / 2
    rgb3 <- switch(as.character(floor(h / 60) %% 6), "0" = c(cc, x, 0), "1" = c(x, cc, 0), "2" = c(0, cc, x),
                   "3" = c(0, x, cc), "4" = c(x, 0, cc), "5" = c(cc, 0, x))
    grDevices::rgb(rgb3[1] + m0, rgb3[2] + m0, rgb3[3] + m0, a)
  }, character(1))
  out[ok] <- soft
  out
}

# The colour function and the axes for a base-R plot in the chosen style: call
# it before plotting, and pass every colour through the function it returns.
dance_base_plot_style <- function(style = "legacy") {
  if (!identical(style, "restyled")) return(identity)
  graphics::par(fg = "#9a98b8", col.axis = "#6c7192", col.lab = "#363b57", col.main = "#363b57",
                bty = "l", family = "sans", las = 1)
  dance_soften_color
}
