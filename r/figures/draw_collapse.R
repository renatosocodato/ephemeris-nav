#!/usr/bin/env Rscript
# Displacement curves of the data sets of a warehouse, before and after rescaling by speed and persistence (n20.scaling_collapse).
# Usage: Rscript r/figures/draw_collapse.R <directory with collapse_curves.csv>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages(library(ggplot2))
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))); root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml")); out <- commandArgs(TRUE)[1]
d <- nav_table(file.path(out, "collapse_curves.csv")); st <- c("before rescaling", "after rescaling"); k <- c("dataset", "group", "epoch")
z <- rbind(cbind(d[, k], x = d$lag_time, y = d$msd, stage = st[1]), cbind(d[, k], x = d$lag_rescaled, y = d$msd_rescaled, stage = st[2])); z$stage <- factor(z$stage, levels = st); z$epoch <- factor(z$epoch, levels = intersect(c("baseline", "post", "all"), unique(z$epoch)))
s <- unique(z$dataset); cc <- stats::setNames(rep(unlist(TH$semantic$groups), length.out = length(s)), s); ne <- length(unique(z$epoch))
p <- ggplot(z, aes(x, y, colour = dataset, group = paste(dataset, group))) + geom_line(linewidth = 0.55) + facet_grid(epoch ~ stage, scales = "free") + scale_x_log10() + scale_y_log10() + scale_colour_manual(values = cc) +
  labs(title = "Displacement across data sets", x = "Lag (min; after rescaling, lag / persistence time), logarithmic scale", y = "Mean squared displacement (µm²; after rescaling, no unit)") + theme_cb() +
  theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 3, l = 11)), legend.position = "top", legend.justification = c(0, 1), legend.title = element_blank(), strip.background = element_blank())
f <- file.path(out, "collapse"); w <- 130 / 25.4; h <- (30 + 48 * ne) / 25.4
grDevices::cairo_pdf(paste0(f, ".pdf"), width = w, height = h, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = w, height = h); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = w * 25.4, height = h * 25.4, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
cat("  collapse (figure)\n")
