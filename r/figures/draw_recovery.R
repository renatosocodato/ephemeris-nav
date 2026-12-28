#!/usr/bin/env Rscript
# Recovery curves of rung-1 metrics through the instrument twin (level N14): relative bias and relative error against the
# marking error, one line per frame interval, at one track length. Visual grammar of the bundle figures.
# Usage: Rscript r/figures/draw_recovery.R <recovery_curves.csv> <output directory> [n_frames]
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
a <- commandArgs(trailingOnly = TRUE); out <- a[2]; nf <- if (length(a) >= 3) as.integer(a[3]) else 60L
R <- nav_table(a[1])
R$reference[is.na(R$reference)] <- ""
lab <- c("n5.msd.lag1" = "Mean squared displacement", "n5.anomalous_exponent" = "Anomalous exponent",
         "n5.velocity_autocorrelation.lag1" = "Velocity autocorrelation", "n3.mean_speed" = "Mean speed",
         "n3.pause_fraction" = "Pause fraction", "n15.increment_autocorrelation" = "Increment autocorrelation",
         "n2.radius_of_gyration" = "Radius of gyration", "n6.approach_rate" = "Approach rate")
mod <- c(persistent = "persistent walk", run_pause = "run and pause", tether = "tether", biased = "biased walk")
R$panel <- factor(sprintf("%s\n%s", lab[R$metric], mod[R$model]), levels = sprintf("%s\n%s", lab, mod[c("persistent", "persistent", "persistent", "persistent", "run_pause", "tether", "tether", "biased")]))
d <- R[R$n_frames == nf & !is.na(R$rel_bias), ]
d$dt <- factor(sprintf("%g min", d$frame_interval), levels = sprintf("%g min", sort(unique(d$frame_interval))))
ramp <- grDevices::colorRampPalette(c(TH$colours$gold, TH$colours$navy))(nlevels(d$dt)); names(ramp) <- levels(d$dt)
base <- theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)), plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)), legend.position = "top",
                           legend.justification = c(0, 1), legend.title = element_text(size = CB$sizes$legend), legend.key.width = grid::unit(4, "mm"),
                           strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0, lineheight = 0.95))
panel <- function(y, band, title, ylab) {
  ggplot(d, aes(sigma, .data[[y]], colour = dt)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -band, ymax = band, fill = TH$colours$wash, colour = NA) +
    geom_hline(yintercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
    geom_line(linewidth = 0.55, lineend = "round") + geom_point(size = 0.9) +
    scale_colour_manual(values = ramp, name = "Frame interval") + facet_wrap(~panel, nrow = 2, scales = "free_y") +
    scale_x_continuous(breaks = c(0, 0.1, 0.2, 0.4)) +
    labs(title = title, x = "Marking error, SD per axis (µm)", y = ylab) + base
}
p1 <- panel("rel_bias", 0.10, "Bias against the known truth", "Relative bias (shaded: within 10%)") + labs(subtitle = sprintf("%d frames per track", nf))
p2 <- panel("rel_rmse", 0.25, "Error of one track against the truth", "Relative RMSE (shaded: within 25%)") + labs(subtitle = sprintf("%d frames per track", nf))
dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE)
for (nm in c("N14_recovery_bias", "N14_recovery_error")) {
  p <- if (nm == "N14_recovery_bias") p1 else p2; f <- file.path(out, nm)
  grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 100 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
  svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 100 / 25.4); print(p); invisible(grDevices::dev.off())
  ragg::agg_png(paste0(f, ".png"), width = 180, height = 100, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
  utils::write.csv(d[, c("model", "metric", "reference", "frame_interval", "sigma", "n_frames", "truth", "mean", "bias", "rmse", "rel_bias", "rel_rmse", "n_tracks", "recovered")],
                   file.path(out, "source", paste0(nm, "_A.csv")), row.names = FALSE)
  cat(sprintf("  N14/%s (180 x 100 mm)\n", nm))
}
