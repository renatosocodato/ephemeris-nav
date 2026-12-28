# palette.R: the locked semantic palette.
#
# A palette is a dictionary of groups -> {level: hex}, e.g.
#   sex: {F: "#C73E7F", M: "#2F6DB5"}; direction: {up: ..., down: ..., ns: "#BDBDBD"}
# Renderers only take colours from it. This file only resolves colours and the membership set the linter uses.

cb_hex <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(character())
  m <- grDevices::col2rgb(x, alpha = FALSE)
  toupper(grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255))
}

cb_is_neutral <- function(hex) {
  m <- grDevices::col2rgb(hex)
  apply(m, 2, function(v) max(v) - min(v) <= 3)       # black, white and greys
}

cb_palette_set <- function(pal) {
  vals <- unlist(lapply(pal, function(g) unlist(g)), use.names = FALSE)
  unique(cb_hex(vals))
}

# Colour vector for one group, optionally overridden by the spec (planted off-palette).
cb_group_cols <- function(pal, group, levels, spec = NULL) {
  g <- pal[[group]]
  if (is.null(g)) stop(sprintf("palette group '%s' is not in the locked dictionary", group))
  out <- vapply(levels, function(l) {
    v <- g[[as.character(l)]]
    if (is.null(v)) {          # one semantic level, one colour: "Female" == "female"
      ck <- function(z) gsub("[^a-z0-9]", "", tolower(z))
      hit <- which(ck(names(g)) == ck(l))
      if (length(hit)) v <- g[[hit[1]]]
    }
    if (is.null(v)) stop(sprintf("palette group '%s' has no colour for level '%s'", group, l))
    as.character(v)
  }, character(1))
  if (!is.null(spec$colors)) for (k in names(spec$colors)) if (k %in% levels) out[[k]] <- spec$colors[[k]]
  stats::setNames(out, levels)
}

# ---------------------------------------------------------------- continuous palettes
# Every continuous fill (heatmap, matrix, density) uses a ramp DERIVED from the locked palette:
#   sequential  near-white tint of the hue -> the full hue (one ramp per group level, e.g. per sex)
#   diverging   level-A hue -> neutral near-white -> level-B hue, centred on zero, symmetric limits
# built by linear interpolation in CIELAB (lightness is monotone by construction), never a neutral
# beige/grey ramp. Python (palette.py ramp_errors / G-FIG-PALETTE-CONTINUOUS) re-checks every ramp.
cb_lab <- function(hex) as.numeric(farver::convert_colour(t(grDevices::col2rgb(hex)), "rgb", "lab"))
cb_unlab <- function(lab) {
  m <- farver::convert_colour(if (is.matrix(lab)) lab else matrix(lab, ncol = 3, byrow = TRUE), "lab", "rgb")
  m <- pmin(pmax(round(m), 0), 255)
  toupper(grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255))
}
cb_lerp_lab <- function(a, b, n) {
  t <- seq(0, 1, length.out = n)
  cb_unlab(do.call(rbind, lapply(t, function(u) a + (b - a) * u)))
}
cb_seq_ramp <- function(hex, n = 9, light = 96) {
  e <- cb_lab(hex)
  cb_lerp_lab(c(light, e[2] * 0.05, e[3] * 0.05), e, n)
}
cb_div_ramp <- function(lo_hex, hi_hex, n = 11, light = 97) {
  h <- (n + 1) %/% 2
  mid <- c(light, 0, 0)
  c(cb_lerp_lab(cb_lab(lo_hex), mid, h), cb_lerp_lab(mid, cb_lab(hi_hex), h)[-1])
}
# value -> colour on a ramp over [lo, hi]
cb_ramp_at <- function(v, ramp, lo, hi) {
  f <- grDevices::colorRamp(ramp, space = "Lab")
  t <- if (hi > lo) pmin(pmax((v - lo) / (hi - lo), 0), 1) else rep(0.5, length(v))
  m <- f(t); toupper(grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255))
}
# automatic contrast-aware text colour (WCAG relative luminance), Arial regular
cb_text_on <- function(fill_hex, dark = "#1A1A1A", light = "#FFFFFF") {
  lum <- function(h) { m <- grDevices::col2rgb(h) / 255; m <- ifelse(m <= 0.03928, m / 12.92, ((m + 0.055) / 1.055)^2.4)
    0.2126 * m[1, ] + 0.7152 * m[2, ] + 0.0722 * m[3, ] }
  L <- lum(fill_hex); cd <- (L + 0.05) / (lum(dark) + 0.05); cl <- (lum(light) + 0.05) / (L + 0.05)
  ifelse(cd >= cl, dark, light)
}
