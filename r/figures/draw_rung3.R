#!/usr/bin/env Rscript
# Resolution of the rung-3 variants (level N14, design_resolution_size): share of data sets of n protrusions in which the evidence
# names the true variant, against n, one line per marking error, one panel per true variant and frame interval.
# Usage: Rscript r/figures/draw_rung3.R <rung3_resolution.csv> <output directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
a <- commandArgs(trailingOnly = TRUE); out <- a[2]
d <- nav_table(a[1])
d$variant <- factor(paste(d$variant, "limited"), levels = paste(c("polymerisation", "supply", "load"), "limited"))
d$dt <- factor(sprintf("frame interval %g min", d$frame_interval)); d$sig <- factor(sprintf("%g µm", d$sigma), levels = sprintf("%g µm", sort(unique(d$sigma))))
ramp <- grDevices::colorRampPalette(c(TH$colours$gold, TH$colours$navy))(nlevels(d$sig)); names(ramp) <- levels(d$sig)
p <- ggplot(d, aes(n_tracks, correct, colour = sig)) + geom_hline(yintercept = 0.9, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
  geom_line(linewidth = 0.6) + geom_point(size = 1.1) + scale_colour_manual(values = ramp, name = "Marking error") +
  facet_grid(dt ~ variant) + scale_x_continuous(trans = "log2", breaks = sort(unique(d$n_tracks))) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 0.9, 1)) +
  labs(title = "How many protrusions name the variant", subtitle = "Share of data sets in which the evidence names the true variant (dashed: 0.9)",
       x = "Protrusions per data set (logarithmic scale)", y = "Share named correctly") +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     legend.position = "top", legend.justification = c(0, 1), legend.title = element_text(size = CB$sizes$legend), legend.key.width = grid::unit(4, "mm"),
                     strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0), panel.spacing = grid::unit(4, "mm"))
dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N14_rung3_resolution")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 95 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 95 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 180, height = 95, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(d[, c("variant", "frame_interval", "sigma", "n_tracks", "replicates", "correct", "called_polymerisation", "called_supply", "called_load", "called_none")],
                 file.path(out, "source", "N14_rung3_resolution_A.csv"), row.names = FALSE)
cat("  N14/N14_rung3_resolution (180 x 95 mm)\n")
