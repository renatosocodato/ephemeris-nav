# Shared by draw_bundle.R and draw_panels.R: the tables of the bundle, colours, theme, the writer of figures and their source tables, and the raincloud.
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R"))
source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(bundle)) stop("usage: Rscript <script> <bundle directory>")
`%||%` <- function(a, b) if (is.null(a)) b else a
rd <- function(...) nav_table(file.path(bundle, "tables", ...))

obs <- rd("ingest", "observations.csv"); tracks <- rd("ingest", "tracks.csv"); subj <- nav_table(file.path(bundle, "tables", "ingest", "subjects.csv"), all_text = TRUE)
ev <- tryCatch(rd("ingest", "events.csv"), error = function(e) data.frame())
acq <- jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json"))
sref <- rd("primitives", "steps_reference.csv")
if (!ncol(sref)) sref <- data.frame(track_id = "", epoch = "", reference = "", frame0 = 0L, range0 = 0, range1 = 0, range_rate = 0, tangential_rate = 0, directional_cosine = 0, bearing = 0,
  radial_class = "", relative_dx = 0, relative_dy = 0, radial_acceleration = 0, angular_velocity = 0, axis_side = 0, data_kind = "")[0, ]       # no reference point
M <- rd("metrics", "track_metrics_long.csv")
S <- rd("summaries", "summaries.csv")
C <- tryCatch(rd("summaries", "contrasts.csv"), error = function(e) data.frame())
M$reference[is.na(M$reference)] <- ""; S$reference[is.na(S$reference)] <- ""
gcol <- setdiff(names(subj), c("dataset_id", "subject_id"))[1]
subj$group <- subj[[gcol]]
groups <- unique(subj$group)   # the order of the subjects table, as in the contrasts
GC <- stats::setNames(unlist(TH$semantic$groups)[seq_along(groups)], groups)
if (!is.null(acq$group_colours)) for (g in intersect(names(acq$group_colours), groups)) GC[[g]] <- acq$group_colours[[g]]
LU <- acq$length_unit; TU <- acq$time_unit; if (LU == "um") LU <- "µm"
RATE <- paste0(LU, "/", TU)
event_frame <- if (nrow(ev)) min(ev$frame) else NA
ydown <- identical(acq$axis_orientation, "y_down")
D3 <- identical(as.integer(acq$n_dim), 3L)                                            # positions with z: lengths are those of space, maps are views along an axis
step_len <- function(s) sqrt(s$dx^2 + s$dy^2 + (if (D3) s$dz^2 else 0))
tint <- function(h, f) { m <- grDevices::col2rgb(h)[, 1] / 255; grDevices::rgb(m[1] + (1 - m[1]) * f, m[2] + (1 - m[2]) * f, m[3] + (1 - m[3]) * f) }
M <- merge(M, subj[, c("subject_id", "group")], by = "subject_id", all.x = TRUE)
U <- tryCatch(rd("metrics", "unit_metrics_long.csv"), error = function(e) data.frame())
if (nrow(U)) {                                                        # metrics of a unit are drawn by the same panels: the unit takes the place of the track
  U$reference[is.na(U$reference)] <- ""; U$track_id <- U$unit_id; U$n_steps <- U$n
  U <- merge(U, subj[, c("subject_id", "group")], by = "subject_id", all.x = TRUE)
  keep <- c("subject_id", "track_id", "epoch", "reference", "metric", "value", "unit", "group")
  M <- rbind(M[, keep], U[, keep])
}
CS <- tryCatch(rd("curves", "curve_summaries.csv"), error = function(e) data.frame())
DS <- tryCatch(rd("distributions", "distribution_summaries.csv"), error = function(e) data.frame())
if (nrow(DS)) DS$reference[is.na(DS$reference)] <- ""

SRC <- list(); FAILED <- character()
# One figure that cannot be drawn does not stop the others: it is named at the end, and the exit status is 1.
attempt <- function(level, name, expr) tryCatch(expr, error = function(e) {
  while (grDevices::dev.cur() > 1) grDevices::dev.off()
  unlink(file.path(bundle, "figures", level, paste0(name, c(".pdf", ".svg", ".png")))); FAILED <<- c(FAILED, sprintf("%s/%s: %s", level, name, conditionMessage(e))) })
finish <- function() { cat("done\n"); if (length(FAILED)) { message(paste(FAILED, collapse = "\n")); quit(status = 1) } }
panel_source <- function(level, fig, panel, df) SRC[[length(SRC) + 1L]] <<- list(level = level, fig = fig, panel = panel, df = df)
save_fig <- function(p, level, name, w_mm, h_mm) {
  d <- file.path(bundle, "figures", level); dir.create(file.path(d, "source"), recursive = TRUE, showWarnings = FALSE)
  f <- file.path(d, name)
  grDevices::cairo_pdf(paste0(f, ".pdf"), width = w_mm / 25.4, height = h_mm / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
  svglite::svglite(paste0(f, ".svg"), width = w_mm / 25.4, height = h_mm / 25.4); print(p); invisible(grDevices::dev.off())
  ragg::agg_png(paste0(f, ".png"), width = w_mm, height = h_mm, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
  for (s in SRC) if (identical(s$fig, name))
    utils::write.csv(s$df, file.path(d, "source", sprintf("%s_%s.csv", name, s$panel)), row.names = FALSE)
  cat(sprintf("  %s/%s (%d x %d mm)\n", level, name, w_mm, h_mm))
}
base <- theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 3, l = 11)),
                           legend.position = "top", legend.justification = c(0, 1), legend.margin = margin(0, 0, 0, 0),
                           legend.box.margin = margin(0, 0, -4, 0), legend.key.width = grid::unit(3.2, "mm"), legend.title = element_blank())
key_groups <- guides(colour = guide_legend(nrow = if (length(groups) > 3) 2 else 1, override.aes = list(size = 1.8, alpha = 1, linewidth = 0.6)), fill = "none")
glab_text <- function(g) if (length(groups) > 3) sub(" ", "\n", g) else g   # two lines when four groups or more share a panel

# ------------------------------------------------------------------ panel: raincloud of one metric by group and epoch
p_rain <- function(metric, reference = "", title, ylab, level, fig, panel, epochs = NULL) {
  d <- M[M$metric == metric & M$reference == reference & !is.na(M$value), ]
  if (!is.null(epochs)) d <- d[d$epoch %in% epochs, ]
  if (!nrow(d)) return(NULL)
  s <- S[S$metric == metric & S$reference == reference & S$epoch %in% unique(d$epoch), ]
  eps <- intersect(c("baseline", "post", "all"), unique(d$epoch))
  lv <- as.vector(t(outer(groups, eps, paste))); lv <- lv[lv %in% unique(paste(d$group, d$epoch))]   # only cells with data
  d$cell <- factor(paste(d$group, d$epoch), levels = lv)
  lv_ep <- vapply(lv, function(v) eps[vapply(eps, function(e) endsWith(v, paste0(" ", e)), TRUE)][1], "")
  s$cell <- factor(paste(s$group, s$epoch), levels = levels(d$cell))
  d$xx <- as.numeric(d$cell); s$xx <- as.numeric(s$cell)
  tone <- function(g, e) tint(GC[[g]], TH$semantic$epoch_tone[[e]] %||% 0)
  d$col <- mapply(tone, d$group, d$epoch); s$col <- mapply(tone, s$group, s$epoch)
  slab <- do.call(rbind, lapply(split(d, d$cell, drop = TRUE), function(z) { if (nrow(z) < 4) return(NULL)
    k <- stats::density(z$value, n = 200, adjust = 1); data.frame(xx = z$xx[1], y = k$x, w = 0.36 * k$y / max(k$y), col = z$col[1]) }))
  set.seed(7); d$jit <- d$xx - 0.14 - stats::runif(nrow(d), 0, 0.22)
  top <- max(c(d$value, slab$y))
  glab <- do.call(rbind, lapply(groups, function(g) { xs <- unique(d$xx[d$group == g]); if (!length(xs)) return(NULL)
    data.frame(group = glab_text(g), x = mean(xs) + 0.08, y = top, col = GC[[g]], stringsAsFactors = FALSE) }))
  panel_source(level, "atlas", panel, d[, c("track_id", "group", "epoch", "value")]); panel_source(level, fig, "A", d[, c("track_id", "group", "epoch", "value")])
  panel_source(level, fig, "A_intervals", s[, c("group", "epoch", "n_tracks", "mean", "ci90_low", "ci90_high")])
  ggplot() +
    { if (!is.null(slab)) geom_ribbon(data = slab, aes(y = y, xmin = xx + 0.06, xmax = xx + 0.06 + w, group = xx, fill = col), alpha = 0.85, colour = NA) } +
    geom_point(data = d, aes(jit, value, colour = col), size = 0.55, alpha = 0.75, shape = 16) +
    geom_segment(data = s, aes(x = xx, xend = xx, y = ci90_low, yend = ci90_high), linewidth = 0.75, colour = CB$ink, lineend = "round") +
    geom_point(data = s, aes(xx, mean), shape = 21, size = 1.7, stroke = 0.45, fill = "white", colour = CB$ink) +
    scale_fill_identity() + scale_colour_identity() +
    { if (length(eps) > 1) geom_text(data = glab, aes(x, y, label = group, colour = col), vjust = -0.25, lineheight = 0.85, size = CB$sizes$legend / .pt, family = CB$font) } +
    scale_x_continuous(breaks = seq_along(levels(d$cell)), labels = if (length(eps) > 1) unname(lv_ep) else glab_text(levels(d$cell) |> sub(pattern = paste0(" ", eps[1], "$"), replacement = "")),
                       guide = guide_axis(n.dodge = if (length(eps) > 1 && length(levels(d$cell)) > 6) 2 else 1),
                       expand = expansion(add = c(0.55, 0.6))) +
    scale_y_continuous(expand = expansion(mult = c(0.04, if (length(eps) > 1 && length(groups) > 3) 0.22 else 0.12))) +
    labs(title = title, x = NULL, y = ylab) + base + (if (length(eps) == 1) theme(axis.ticks.x = element_blank()) else theme()) +
    (if (length(eps) == 1) theme(axis.text.x = element_text(colour = unname(unlist(GC[groups[groups %in% d$group]])))) else theme())
}

