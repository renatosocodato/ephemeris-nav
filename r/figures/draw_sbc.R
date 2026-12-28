#!/usr/bin/env Rscript
# Simulation-based calibration (level N14): histograms of the probability integral transform of the truth in its posterior, one
# panel per scenario and parameter, against the uniform expectation with its 90% binomial band.
# Usage: Rscript r/figures/draw_sbc.R <sbc_replicates.csv> <output directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
a <- commandArgs(trailingOnly = TRUE); out <- a[2]
d <- nav_table(a[1])
sc <- unique(d$scenario)
long <- rbind(data.frame(scenario = d$scenario, parameter = "stiffness k", u = d$u_k), data.frame(scenario = d$scenario, parameter = "diffusion D", u = d$u_D))
long$scenario <- factor(long$scenario, levels = sc); long$parameter <- factor(long$parameter, levels = c("stiffness k", "diffusion D"))
long$bin <- pmin(9, floor(long$u * 10))
h <- stats::aggregate(u ~ scenario + parameter + bin, long, length); names(h)[4] <- "n"
full <- expand.grid(scenario = levels(long$scenario), parameter = levels(long$parameter), bin = 0:9); h <- merge(full, h, all.x = TRUE); h$n[is.na(h$n)] <- 0
N <- stats::aggregate(n ~ scenario + parameter, h, sum); names(N)[3] <- "N"; h <- merge(h, N)
h$share <- h$n / h$N; band <- function(N, q) stats::qbinom(q, N, 0.1) / N
h$lo <- band(h$N, 0.05); h$hi <- band(h$N, 0.95)
h$col <- ifelse(h$scenario == "marking error ignored", TH$colours$lesion, TH$colours$navy)
p <- ggplot(h, aes(bin / 10 + 0.05, share)) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = lo, ymax = hi), data = unique(h[, c("scenario", "parameter", "lo", "hi")]), inherit.aes = FALSE, fill = TH$colours$wash) +
  geom_hline(yintercept = 0.1, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
  geom_col(aes(fill = col), width = 0.09) + scale_fill_identity() + facet_grid(parameter ~ scenario) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(title = "Where the truth falls in its posterior", subtitle = "Share of replicates by tenth of the posterior; shaded: 90% band of a calibrated inference",
       x = "Probability integral transform of the truth", y = "Share of replicates") +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0), panel.spacing = grid::unit(4, "mm"))
dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N14_calibration")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 90 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 90 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 180, height = 90, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(h[, c("scenario", "parameter", "bin", "n", "N", "share", "lo", "hi")], file.path(out, "source", "N14_calibration_A.csv"), row.names = FALSE)
cat("  N14/N14_calibration (180 x 90 mm)\n")
