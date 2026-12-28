#!/usr/bin/env Rscript
# Contrasts at a zero difference (level N14): coverage of the 90% interval of the difference between two groups drawn from the
# same rung-1 model, against the number of tracks per group; one line per scenario (same marking error; doubled in one group).
# Usage: Rscript r/figures/draw_falsepos.R <false_positive_at_zero.csv> <output directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
a <- commandArgs(trailingOnly = TRUE); out <- a[2]
d <- nav_table(a[1])
lab <- c("n5.msd.lag1" = "Mean squared displacement", "n5.anomalous_exponent" = "Anomalous exponent",
         "n5.velocity_autocorrelation.lag1" = "Velocity autocorrelation", "n3.mean_speed" = "Mean speed",
         "n3.pause_fraction" = "Pause fraction", "n15.increment_autocorrelation" = "Increment autocorrelation",
         "n2.radius_of_gyration" = "Radius of gyration", "n6.approach_rate" = "Approach rate")
mod <- c(persistent = "persistent walk", run_pause = "run and pause", tether = "tether", biased = "biased walk")
d$panel <- factor(sprintf("%s\n%s", lab[d$metric], mod[d$model]), levels = sprintf("%s\n%s", lab, mod[c("persistent", "persistent", "persistent", "persistent", "run_pause", "tether", "tether", "biased")]))
d$scen <- factor(ifelse(d$scenario == "same_error", "same marking error", "marking error doubled in one group"), levels = c("same marking error", "marking error doubled in one group"))
cols <- c("same marking error" = TH$colours$gold, "marking error doubled in one group" = TH$colours$navy)
p <- ggplot(d, aes(n_per_group, coverage_ci90, colour = scen)) +
  geom_hline(yintercept = 0.9, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
  geom_line(linewidth = 0.6, lineend = "round") + geom_point(size = 1.1) +
  scale_colour_manual(values = cols, name = NULL) + facet_wrap(~panel, nrow = 2) +
  scale_x_continuous(breaks = sort(unique(d$n_per_group))) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 0.9)) +
  labs(title = "Intervals at a zero difference", subtitle = "Share of 90% intervals of the difference that contain zero",
       x = "Tracks per group", y = "Coverage of the 90% interval (dashed: 0.9)") +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     legend.position = "top", legend.justification = c(0, 1), legend.key.width = grid::unit(4, "mm"), panel.spacing.x = grid::unit(5, "mm"),
                     strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0, lineheight = 0.95))
dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N14_coverage_at_zero")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 100 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 100 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 180, height = 100, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(d[, c("model", "metric", "reference", "scenario", "n_per_group", "replicates", "coverage_ci90", "share_p_le_001", "share_p_le_005", "share_p_le_010", "median_abs_g")],
                 file.path(out, "source", "N14_coverage_at_zero_A.csv"), row.names = FALSE)
cat("  N14/N14_coverage_at_zero (180 x 100 mm)\n")
