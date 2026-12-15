# ==============================================================================
# server/08y_helpers_fmer_plots.R -- FMER figures
#
# Every figure is a ggplot built by one of a few generic builders, so each is
# available as a publication-ready static file (PNG, TIFF, SVG, PDF) and, in
# the app, interactively (plotly::ggplotly of the same object). Colours come
# from the app's palette (dance_group_colors); signed quantities (effects,
# correlations, differences) use a diverging scale centred at zero, nonnegative
# ones (variances, errors) a sequential scale. The "Plot style" choice
# (legacy / restyled) softens the colours exactly as on every other tab.
#
# `gs`: the figure settings (all optional) --
#   title, subtitle, xlab, ylab, xlim, ylim, x_step (index units between x
#   ticks), legend ("bottom", "right", "top", "none"), palette ("dance",
#   "viridis", "grey"), lwd, band ("simultaneous", "pointwise", "both", "none"),
#   alpha, ref (reference line), intervals (TRUE: shade supported regions),
#   facet_ncol, base_size, style ("legacy" / "restyled")
# ==============================================================================

dance_fmer_gs <- function(gs = list()) {
  d <- list(legend = "bottom", palette = "dance", lwd = 0.9, band = "simultaneous", alpha = 0.22,
            ref = 0, intervals = TRUE, facet_ncol = 3, base_size = 12, style = "legacy")
  for (nm in names(gs)) if (!is.null(gs[[nm]]) && !(length(gs[[nm]]) == 1 && is.na(gs[[nm]]))) d[[nm]] <- gs[[nm]]
  d
}

dance_fmer_theme <- function(gs) {
  ggplot2::theme_minimal(base_size = gs$base_size, base_family = "sans") +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#ececf3", linewidth = 0.4),
                   axis.line = ggplot2::element_line(colour = "#9a9aa8", linewidth = 0.4),
                   legend.position = gs$legend, plot.title = ggplot2::element_text(face = "bold", size = gs$base_size + 1),
                   plot.subtitle = ggplot2::element_text(colour = "#5a5a66"),
                   strip.text = ggplot2::element_text(face = "bold"))
}

dance_fmer_palette <- function(levels, gs) {
  lv <- unique(as.character(levels))
  cols <- switch(gs$palette,
    viridis = stats::setNames(grDevices::hcl.colors(max(2, length(lv)), "viridis")[seq_along(lv)], lv),
    grey = stats::setNames(grDevices::grey.colors(max(2, length(lv)), 0.15, 0.6)[seq_along(lv)], lv),
    dance_group_colors(lv))
  if (identical(gs$style, "restyled")) cols[] <- dance_soften_color(cols)
  cols
}

# The x axis of the functional index: clock labels where it is clock time.
# n: about how many labels (fewer in narrow facet panels).
dance_fmer_xscale <- function(info, range, gs, n = 5) {
  step <- gs$x_step
  # few labels: clock labels are long, and many panels are narrow
  br <- if (!is.null(step) && is.finite(step) && step > 0) seq(ceiling(range[1] / step) * step, range[2], by = step) else pretty(range, n)
  br <- br[br >= range[1] - 1e-9 & br <= range[2] + 1e-9]
  ggplot2::scale_x_continuous(breaks = br, labels = dance_fmer_time_label(br, info),
                              limits = gs$xlim, expand = ggplot2::expansion(mult = 0.01))
}

dance_fmer_labs <- function(p, gs, xlab, ylab, title = NULL, subtitle = NULL)
  p + ggplot2::labs(x = gs$xlab %||% xlab, y = gs$ylab %||% ylab, title = gs$title %||% title,
                    subtitle = gs$subtitle %||% subtitle, colour = NULL, fill = NULL, linetype = NULL)

# Lines with bands. df: t, est, group (optional), plo/phi (pointwise), slo/shi
# (simultaneous). intervals: data.frame(start, end) shaded behind.
dance_fmer_gg_lines <- function(df, info, gs = list(), xlab = "", ylab = "", title = NULL, subtitle = NULL,
                                intervals = NULL, ref = NULL, points = NULL, facet = NULL) {
  gs <- dance_fmer_gs(gs)
  if (is.null(df$group)) df$group <- "estimate"
  df$group <- factor(df$group, levels = unique(df$group))
  cols <- dance_fmer_palette(levels(df$group), gs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = t, y = est, colour = group, fill = group))
  if (isTRUE(gs$intervals) && !is.null(intervals) && nrow(intervals))
    p <- p + ggplot2::annotate("rect", xmin = intervals$start, xmax = intervals$end, ymin = -Inf, ymax = Inf,
                               fill = "#f3d27a", alpha = 0.25)
  if (!is.null(ref %||% gs$ref) && is.finite(ref %||% gs$ref))
    p <- p + ggplot2::geom_hline(yintercept = ref %||% gs$ref, colour = "#8a8a96", linewidth = 0.4, linetype = "dashed")
  if (gs$band %in% c("simultaneous", "both") && all(c("slo", "shi") %in% names(df)))
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = slo, ymax = shi), alpha = gs$alpha, colour = NA)
  if (gs$band %in% c("pointwise", "both") && all(c("plo", "phi") %in% names(df))) {
    if (gs$band == "pointwise") p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = plo, ymax = phi), alpha = gs$alpha, colour = NA)
    else p <- p + ggplot2::geom_line(ggplot2::aes(y = plo), linewidth = 0.3, linetype = "dotted") +
      ggplot2::geom_line(ggplot2::aes(y = phi), linewidth = 0.3, linetype = "dotted")
  }
  if (!is.null(points)) p <- p + ggplot2::geom_point(data = points, ggplot2::aes(x = t, y = y, colour = group),
                                                    inherit.aes = FALSE, size = 1.2, alpha = 0.7)
  p <- p + ggplot2::geom_line(linewidth = gs$lwd) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols, guide = "none") +
    dance_fmer_xscale(info, range(df$t), gs, n = if (is.null(facet)) 5 else 3) + dance_fmer_theme(gs)
  if (!is.null(gs$ylim)) p <- p + ggplot2::coord_cartesian(ylim = gs$ylim)
  if (length(levels(df$group)) == 1) p <- p + ggplot2::guides(colour = "none")
  if (!is.null(facet)) p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet)), ncol = gs$facet_ncol, scales = "free_y")
  dance_fmer_labs(p, gs, xlab, ylab, title, subtitle)
}

# A heatmap of a matrix over (x, y). diverging: centred at zero (limits
# symmetric about it), else sequential from zero. mask: cells to outline.
dance_fmer_gg_heat <- function(M, x, y, gs = list(), diverging = TRUE, xinfo = NULL, yinfo = NULL,
                               xlab = "", ylab = "", title = NULL, fill_lab = "", mask = NULL, discrete_y = FALSE) {
  gs <- dance_fmer_gs(gs)
  df <- expand.grid(i = seq_along(y), j = seq_along(x)); df$x <- x[df$j]; df$y <- if (discrete_y) factor(y[df$i], levels = rev(y)) else y[df$i]
  df$v <- as.vector(M)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = v)) + ggplot2::geom_raster()
  if (!is.null(mask)) {
    mk <- df[as.vector(mask) %in% TRUE, , drop = FALSE]
    if (nrow(mk)) p <- p + ggplot2::geom_point(data = mk, ggplot2::aes(x = x, y = y), inherit.aes = FALSE, size = 0.25, colour = "#1f1f29", alpha = 0.6)
  }
  lim <- max(abs(df$v), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  p <- p + if (diverging) ggplot2::scale_fill_gradient2(low = "#3b6fb6", mid = "#f7f7f7", high = "#c0392b", midpoint = 0,
                                                         limits = c(-lim, lim), na.value = "#e2e2e8", name = fill_lab)
           else ggplot2::scale_fill_gradient(low = "#f7f5fb", high = "#4b3f8f", limits = c(min(0, min(df$v, na.rm = TRUE)), NA),
                                             na.value = "#e2e2e8", name = fill_lab)
  if (!is.null(xinfo)) p <- p + dance_fmer_xscale(xinfo, range(x), gs)
  if (!is.null(yinfo) && !discrete_y) {
    br <- pretty(range(y), 5); br <- br[br >= min(y) & br <= max(y)]
    p <- p + ggplot2::scale_y_continuous(breaks = br, labels = dance_fmer_time_label(br, yinfo))
  }
  dance_fmer_labs(p + dance_fmer_theme(gs) + ggplot2::theme(legend.position = "right"), gs, xlab, ylab, title)
}

# Stacked areas (variance decomposition).
dance_fmer_gg_stack <- function(df, info, gs = list(), xlab = "", ylab = "", title = NULL, relative = FALSE) {
  gs <- dance_fmer_gs(gs)
  df$group <- factor(df$group, levels = unique(df$group))
  cols <- dance_fmer_palette(levels(df$group), gs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = t, y = v, fill = group)) +
    ggplot2::geom_area(position = if (relative) "fill" else "stack", alpha = 0.85, colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_manual(values = cols) + dance_fmer_xscale(info, range(df$t), gs) + dance_fmer_theme(gs)
  if (relative) p <- p + ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%"))
  dance_fmer_labs(p, gs, xlab, ylab, title)
}

# Bars (rankings, shares). df: label, value, group (optional), lo/hi (optional).
dance_fmer_gg_bar <- function(df, gs = list(), xlab = "", ylab = "", title = NULL, horizontal = TRUE, signed = FALSE) {
  gs <- dance_fmer_gs(gs)
  if (is.null(df$group)) df$group <- "value"
  df$label <- factor(df$label, levels = unique(df$label))
  cols <- dance_fmer_palette(unique(df$group), gs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = label, y = value, fill = group)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
    ggplot2::scale_fill_manual(values = cols) + dance_fmer_theme(gs)
  if (all(c("lo", "hi") %in% names(df))) p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.25,
                                                                            position = ggplot2::position_dodge(width = 0.8))
  if (signed) p <- p + ggplot2::geom_hline(yintercept = 0, colour = "#8a8a96")
  if (horizontal) p <- p + ggplot2::coord_flip()
  if (length(unique(df$group)) == 1) p <- p + ggplot2::guides(fill = "none")
  dance_fmer_labs(p, gs, xlab, ylab, title)
}

# Points (observed vs fitted, residual vs fitted, scores, calibration).
dance_fmer_gg_scatter <- function(df, gs = list(), xlab = "", ylab = "", title = NULL, identity = FALSE, smooth = FALSE, hline = NULL) {
  gs <- dance_fmer_gs(gs)
  if (is.null(df$group)) df$group <- "value"
  cols <- dance_fmer_palette(unique(df$group), gs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, colour = group)) +
    ggplot2::geom_point(alpha = if (nrow(df) > 3000) 0.25 else 0.6, size = if (nrow(df) > 3000) 0.6 else 1.2) +
    ggplot2::scale_colour_manual(values = cols) + dance_fmer_theme(gs)
  if (identity) p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#8a8a96", linetype = "dashed")
  if (!is.null(hline)) p <- p + ggplot2::geom_hline(yintercept = hline, colour = "#8a8a96", linetype = "dashed")
  if (smooth) p <- p + ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = DANCE_EMPHASIS, linewidth = 0.7)
  if (length(unique(df$group)) == 1) p <- p + ggplot2::guides(colour = "none")
  dance_fmer_labs(p, gs, xlab, ylab, title)
}

# Distributions: histogram, box plots by group, or a normal Q-Q plot.
dance_fmer_gg_dist <- function(v, gs = list(), kind = "hist", group = NULL, xlab = "", title = NULL) {
  gs <- dance_fmer_gs(gs)
  df <- data.frame(v = v, group = if (is.null(group)) "value" else as.character(group))
  cols <- dance_fmer_palette(unique(df$group), gs)
  p <- switch(kind,
    hist = ggplot2::ggplot(df, ggplot2::aes(x = v, fill = group)) + ggplot2::geom_histogram(bins = 40, alpha = 0.8, position = "identity") +
      ggplot2::scale_fill_manual(values = cols),
    box = ggplot2::ggplot(df, ggplot2::aes(x = group, y = v, fill = group)) + ggplot2::geom_boxplot(alpha = 0.7, outlier.size = 0.6) +
      ggplot2::scale_fill_manual(values = cols),
    qq = ggplot2::ggplot(df, ggplot2::aes(sample = v)) + ggplot2::stat_qq(size = 0.6, alpha = 0.5, colour = DANCE_SERIES1) +
      ggplot2::stat_qq_line(colour = DANCE_EMPHASIS))
  # box plots name their groups on the axis: no legend repeating them
  p <- p + dance_fmer_theme(gs) + ggplot2::guides(fill = if (is.null(group) || kind == "box") "none" else ggplot2::guide_legend())
  dance_fmer_labs(p, gs, if (kind == "qq") "Normal quantiles" else if (kind == "box") "" else xlab,
                  if (kind == "qq") "Sample quantiles" else if (kind == "box") xlab else "Count", title)
}

# A dendrogram from an hclust, drawn with segments (no extra package).
dance_fmer_gg_dendro <- function(hc, gs = list(), title = NULL, cluster = NULL) {
  gs <- dance_fmer_gs(gs)
  n <- length(hc$order); pos <- numeric(n); pos[hc$order] <- seq_len(n)
  xs <- numeric(nrow(hc$merge)); hs <- hc$height; seg <- list()
  getx <- function(k) if (k < 0) pos[-k] else xs[k]
  geth <- function(k) if (k < 0) 0 else hs[k]
  for (i in seq_len(nrow(hc$merge))) {
    a <- hc$merge[i, 1]; b <- hc$merge[i, 2]
    xa <- getx(a); xb <- getx(b); xs[i] <- (xa + xb) / 2
    seg[[i]] <- data.frame(x = c(xa, xb, xa), xend = c(xa, xb, xb), y = c(geth(a), geth(b), hs[i]), yend = c(hs[i], hs[i], hs[i]))
  }
  sg <- do.call(rbind, seg)
  lab <- data.frame(x = seq_len(n), label = hc$labels[hc$order],
                    group = if (is.null(cluster)) "item" else as.character(cluster[hc$labels[hc$order]]))
  cols <- dance_fmer_palette(unique(lab$group), gs)
  p <- ggplot2::ggplot() + ggplot2::geom_segment(data = sg, ggplot2::aes(x = x, xend = xend, y = y, yend = yend), colour = "#5a5a66") +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = x, y = 0, label = label, colour = group), angle = 90, hjust = 1.05, size = 3) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.35, 0.05))) +
    dance_fmer_theme(gs) + ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
  dance_fmer_labs(p, gs, "", "Distance", title)
}

# A band data frame (from dance_fmer_band) to plotting rows.
dance_fmer_band_df <- function(b, t, group = "estimate", scale = 1) {
  data.frame(t = t, est = b$est * scale, plo = b$plo * scale, phi = b$phi * scale,
             slo = (b$slo %||% b$plo) * scale, shi = (b$shi %||% b$phi) * scale, group = group, stringsAsFactors = FALSE)
}

# Save a ggplot in the chosen format.
dance_fmer_save <- function(p, file, format = "png", width = 7, height = 4.5, dpi = 300) {
  dev <- switch(format, png = "png", tiff = "tiff", pdf = grDevices::cairo_pdf, svg = "svg", "png")
  if (identical(format, "svg") && !requireNamespace("svglite", quietly = TRUE)) dev <- grDevices::svg
  args <- list(filename = file, plot = p, device = dev, width = width, height = height, dpi = dpi, units = "in",
               bg = "white", limitsize = FALSE)
  if (identical(format, "tiff")) args$compression <- "lzw"
  do.call(ggplot2::ggsave, args)
  invisible(file)
}


# ---- the interactive version (plotly) -------------------------------------------
# plotly::ggplotly of a figure above, made consistent with the app's other
# interactive plots. Display only: no number is changed.
#  - ggplot's font family "sans" is not a font a browser knows (it falls back
#    to serif): removed, so the app's plot font applies.
#  - A band and its line are one legend entry ("(group,1)" becomes "group"):
#    clicking it shows or hides both. One entry per group, on the line.
#  - The legend sits at the right, outside the axes (a horizontal legend under
#    the plot covers the axis title); a single entry is not shown.
#  - Hover labels: readable names and 4 significant digits (the app's script
#    turns x values on a clock axis into HH:MM).
#  - "<" and ">" in names and labels are shown as written, not read as tags.
dance_fmer_drop_family <- function(x) {
  if (is.list(x)) {
    if (!is.null(x$family) && identical(x$family, "sans")) x$family <- NULL
    x[] <- lapply(x, dance_fmer_drop_family)
  }
  x
}

dance_fmer_ly_key <- function(nm) sub("^\\((.*),[0-9]+\\)$", "\\1", nm)

# Plotly reads "<...>" in any text as a tag: "<20k/y vs >100k/y" would lose
# its middle. Every "<" and ">" is escaped except plotly's own tags (line
# breaks, bold, italics, super- and subscripts, spans, links).
DANCE_FMER_LY_TAGS <- "</?(br|b|i|em|sup|sub|span|a)(\\s[^<>]*)?\\s*/?>"
dance_fmer_ly_escape <- function(s) {
  if (!is.character(s) || !length(s)) return(s)
  vapply(s, function(one) {
    if (is.na(one) || !grepl("[<>]", one)) return(one)
    tags <- regmatches(one, gregexpr(DANCE_FMER_LY_TAGS, one, perl = TRUE))[[1]]
    parts <- strsplit(one, DANCE_FMER_LY_TAGS, perl = TRUE)[[1]]
    if (length(parts) < length(tags) + 1) parts <- c(parts, rep("", length(tags) + 1 - length(parts)))
    parts <- gsub(">", "&gt;", gsub("<", "&lt;", parts, fixed = TRUE), fixed = TRUE)
    paste0(parts, c(tags, ""), collapse = "")
  }, "", USE.NAMES = FALSE)
}
dance_fmer_ly_escape_layout <- function(L) {
  tx <- function(t) if (is.list(t)) { t$text <- dance_fmer_ly_escape(t$text); t } else dance_fmer_ly_escape(t)
  L$title <- tx(L$title)
  for (k in grep("^[xy]axis[0-9]*$", names(L), value = TRUE)) {
    L[[k]]$title <- tx(L[[k]]$title); L[[k]]$ticktext <- dance_fmer_ly_escape(unlist(L[[k]]$ticktext))
  }
  if (length(L$annotations)) L$annotations <- lapply(L$annotations, function(a) { a$text <- dance_fmer_ly_escape(a$text); a })
  L
}

DANCE_FMER_HOVER_NAMES <- c(est = "estimate", slo = "band lower", shi = "band upper", plo = "pointwise lower",
                            phi = "pointwise upper", v = "value", value = "value")

dance_fmer_ly_text <- function(s, xname = NULL) {
  if (!is.character(s) || !length(s)) return(s)
  vapply(s, function(one) {
    parts <- strsplit(one, "<br />", fixed = TRUE)[[1]]
    parts <- parts[!grepl("^(group|label|fill|colour): ", parts)]
    key <- sub(":.*$", "", parts)
    nm <- ifelse(key %in% names(DANCE_FMER_HOVER_NAMES), DANCE_FMER_HOVER_NAMES[key], key)
    if (!is.null(xname)) nm[key == "t"] <- xname
    val <- sub("^[^:]*:\\s*", "", parts)
    num <- suppressWarnings(as.numeric(val))
    val[is.finite(num)] <- format(signif(num[is.finite(num)], 4), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
    paste(dance_fmer_ly_escape(ifelse(grepl(":", parts), paste0(nm, ": ", val), parts)), collapse = "<br />")
  }, "", USE.NAMES = FALSE)
}

dance_fmer_ly_traces <- function(tr, xname = NULL) {
  keys <- vapply(tr, function(z) dance_fmer_ly_key(as.character(z$name %||% "")), "")
  band <- vapply(tr, function(z) !is.null(z$fill) && !identical(z$fill, "none"), logical(1))
  shown <- vapply(tr, function(z) !identical(z$showlegend, FALSE), logical(1))
  line <- vapply(tr, function(z) grepl("lines", z$mode %||% ""), logical(1))
  for (i in seq_along(tr)) {
    if (!is.null(tr[[i]]$text)) tr[[i]]$text <- dance_fmer_ly_text(tr[[i]]$text, xname)
    if (!nzchar(keys[i])) next
    tr[[i]]$name <- dance_fmer_ly_escape(keys[i]); tr[[i]]$legendgroup <- keys[i]
  }
  for (k in unique(keys[nzchar(keys)])) {
    idx <- which(keys == k)
    # the entry goes on the line where there is one, else a marker, else the band
    cand <- c(idx[shown[idx] & line[idx] & !band[idx]], idx[shown[idx] & !band[idx]], idx[shown[idx]])
    for (i in idx) tr[[i]]$showlegend <- length(cand) > 0 && i == cand[1]
  }
  tr
}

dance_fmer_plotly <- function(p, tooltip = "all") {
  b <- plotly::plotly_build(plotly::ggplotly(p, tooltip = tooltip))
  b$x$layout <- dance_fmer_drop_family(b$x$layout); b$x$data <- dance_fmer_drop_family(b$x$data)
  xt <- b$x$layout$xaxis$title; xt <- if (is.list(xt)) xt$text else xt
  xname <- if (length(xt) && nzchar(xt %||% "")) sub("\\s*\\(.*$", "", xt) else NULL
  b$x$data <- dance_fmer_ly_traces(b$x$data, xname)
  b$x$layout <- dance_fmer_ly_escape_layout(b$x$layout)
  n_leg <- sum(vapply(b$x$data, function(z) isTRUE(z$showlegend), logical(1)))
  if (n_leg <= 1) b$x$layout$showlegend <- FALSE
  else if (!identical(b$x$layout$showlegend, FALSE))
    b$x$layout$legend <- utils::modifyList(b$x$layout$legend %||% list(),
                                           list(orientation = "v", x = 1.02, xanchor = "left", y = 1, yanchor = "top"))
  plotly::config(b, displaylogo = FALSE)
}
