# theme.R: the visual grammar of the figures.
#
# One sans font family, a discrete size scale in points, a hard 5 pt floor, no grid, top and right spines off,
# text kept as text in vector output, 600 dpi raster. No subtitle; panel letters are set at composition.

CB <- list(
  font = "Arial",           # regular weight only
  min_pt = 5.0,            # smallest type
  max_pt = 32.0,           # largest type
  title_max_words = 5L,
  sizes = list(tick = 6.5, axis = 7.0, title = 7.5, legend = 6.5, tag = 9.0,
               annot = 6.0),
  line = list(axis = 0.3, data = 0.5, emph = 0.7, hair = 0.25),
  ink = "#111111", spine = "#333333", muted = "#666666",
  dpi = 600L,
  default_width_mm = 180
)

# A table of a bundle: UTF-8 in every locale, identifiers and names of groups as text even when they are numbers.
nav_table <- function(path, na.strings = c("", "NA", "NaN"), all_text = FALSE) {
  if (!file.exists(path) || file.size(path) < 3) return(data.frame())      # a table without rows
  rd <- function(...) utils::read.csv(path, stringsAsFactors = FALSE, na.strings = na.strings, encoding = "UTF-8", ...)
  if (all_text) return(rd(colClasses = "character"))
  h <- names(rd(nrows = 1)); k <- c("dataset", "dataset_id", "subject_id", "unit_id", "track_id", "group", "contrast", "epoch", "reference", "scope_id", "reference_track_id")
  k <- intersect(k, h); rd(colClasses = if (length(k)) stats::setNames(rep("character", length(k)), k) else NA)
}

theme_cb <- function(sizes = CB$sizes, family = CB$font) {
  ggplot2::theme_classic(base_size = sizes$axis, base_family = family) +
    ggplot2::theme(
      text = ggplot2::element_text(family = family, colour = CB$ink),
      axis.line = ggplot2::element_line(linewidth = CB$line$axis, colour = CB$spine),
      axis.ticks = ggplot2::element_line(linewidth = CB$line$axis, colour = CB$spine),
      axis.ticks.length = grid::unit(1.2, "mm"),
      axis.text = ggplot2::element_text(size = sizes$tick, colour = CB$ink),
      axis.title = ggplot2::element_text(size = sizes$axis),
      # left inset: the automatic panel letter sits in the cell corner, clear of the title
      plot.title = ggplot2::element_text(size = sizes$title, face = "plain", hjust = 0,
                                         margin = ggplot2::margin(b = 2, l = 14)),
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_text(size = sizes$annot, colour = CB$muted, hjust = 0),
      legend.text = ggplot2::element_text(size = sizes$legend),
      legend.title = ggplot2::element_text(size = sizes$legend),
      legend.key.size = grid::unit(3, "mm"),
      legend.background = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = sizes$axis, face = "plain"),
      plot.tag = ggplot2::element_text(size = sizes$tag, face = "plain", family = family),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(3, 4, 3, 3)
    )
}

# A spec may override sizes (that is how a planted tiny font reaches the linter).
cb_sizes <- function(spec) {
  s <- CB$sizes
  ov <- spec$sizes
  if (!is.null(ov)) for (k in names(ov)) s[[k]] <- as.numeric(ov[[k]])
  if (!is.null(spec$text_size)) for (k in names(s)) s[[k]] <- as.numeric(spec$text_size)
  s
}

cb_title_words <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(0L)
  length(strsplit(trimws(x), "\\s+")[[1]])
}

# ---- words on the panel -------------------------------------
# Every axis title comes from `axis_title` (+ `unit`); a raw column name is never printed.
cb_axis_title <- function(spec, ax, required = TRUE, width_mm = NULL) {
  t <- spec$axis_title[[ax]] %||% spec[[paste0(ax, "_label")]]
  if (is.null(t) || !nzchar(trimws(t))) {
    if (!required) return(NULL)
    stop(sprintf("panel '%s' has no axis_title.%s (raw column names are never printed)",
                 spec$title %||% "?", ax))
  }
  u <- if (is.list(spec$unit)) spec$unit[[ax]] else if (ax %in% c("y", "value")) spec$unit else NULL
  if (!is.null(u) && nzchar(u) && !tolower(u) %in% c("none", "dimensionless", "na") &&
      !grepl(paste0("(", u, ")"), t, fixed = TRUE))
    t <- sprintf("%s (%s)", t, u)
  if (!is.null(width_mm)) t <- cb_wrap(t, width_mm, CB$sizes$axis)
  t
}

# Display text of a level (`labels` map), never the raw code when a label exists.
cb_level_label <- function(spec, lv) {
  lab <- spec$labels
  vapply(as.character(lv), function(l) as.character(lab[[l]] %||% l), character(1), USE.NAMES = FALSE)
}

# Does a set of labels fit side by side in avail_mm at size pt?
cb_fits <- function(x, avail_mm, pt = CB$sizes$tick) {
  w <- vapply(strsplit(as.character(x), "\n"), function(l) max(nchar(l)), numeric(1))
  sum(w + 2) * 0.6 * pt * 0.3528 <= avail_mm
}

# Wrap labels so they fit the width available to each (mm) at the tick size.
cb_wrap <- function(x, avail_mm, pt = CB$sizes$tick) {
  char_mm <- 0.6 * pt * 0.3528
  w <- max(5L, floor(avail_mm / char_mm))
  vapply(x, function(s) paste(strwrap(s, width = w), collapse = "\n"), character(1), USE.NAMES = FALSE)
}

# Legend rule: never inside the data region; above the panel, left-aligned, horizontal.
cb_legend_top <- function(direction = "horizontal") {
  ggplot2::theme(legend.position = "top", legend.justification = c(0, 1),
                 legend.direction = direction, legend.box.margin = ggplot2::margin(0, 0, 0, 0),
                 legend.margin = ggplot2::margin(0, 0, 1, 0),
                 legend.key.width = grid::unit(3, "mm"))
}

# One base size per figure, from the venue width (narrow figures shrink a little, never
# below the floor): every panel then shares the same scale.
cb_sizes_for_width <- function(width_mm, min_pt = CB$min_pt) {
  f <- if (width_mm >= 150) 1 else if (width_mm >= 110) 0.95 else 0.9
  s <- lapply(CB$sizes, function(v) max(min_pt, round(v * f, 2)))
  s
}
