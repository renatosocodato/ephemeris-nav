#!/usr/bin/env Rscript
# Coarse-graining of rung 7: each rung-3 parameter as the filament model predicts it against the value the engine measures on the
# simulated tracks, at the frame interval and marking error nearest to the bundle's design; logarithmic axes, line of equality.
# Usage: Rscript r/figures/draw_filaments.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
d <- nav_table(file.path(bundle, "tables", "quality", "rung7_coarse_graining.csv"))
acq <- jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json"))
fi <- unique(d$frame_interval)[which.min(abs(unique(d$frame_interval) - acq$frame_interval))]; d <- d[d$frame_interval == fi & d$sigma == min(d$sigma), ]
lab <- c(growth_velocity = "Growth velocity\n(µm/min)", shrink_velocity = "Shrink velocity\n(µm/min)", catastrophe_frequency = "Catastrophe frequency\n(1/min)", rescue_frequency = "Rescue frequency\n(1/min)")
L <- do.call(rbind, lapply(names(lab), function(k) data.frame(quantity = lab[[k]], predicted = d[[paste0("predicted_", k)]], measured = d[[paste0("measured_", k)]], F = d$load_force)))
L <- L[which(L$predicted > 1e-9 & L$measured > 1e-9), ]      # no such phase or switch in the tracks: nothing to compare (a rounding residue is a zero)
L$quantity <- factor(L$quantity, levels = unname(lab))
p <- ggplot(L, aes(predicted, measured, colour = F)) + geom_abline(slope = 1, intercept = 0, colour = TH$colours$muted, linewidth = 0.3, linetype = "dashed") +
  geom_point(size = 1.1, alpha = 0.8) + scale_colour_gradient(low = "#9FC3D6", high = "#2E6B8A", name = "Load (pN)", trans = "log10") +
  scale_x_log10(breaks = scales::breaks_log(5), labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)) + scale_y_log10(labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)) + facet_wrap(~quantity, nrow = 1, scales = "free") +
  labs(title = "Filament model against measured tip parameters", subtitle = sprintf("Each point a filament parameter set, %g min frames; dashed line, equality. Sets in which the phase or switch was never seen are left out", fi),
       x = "Predicted by coarse-graining the filament model", y = "Measured on the simulated tracks") +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0), legend.position = "right")
out <- file.path(bundle, "figures", "N14"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N14_filament_coarse_graining")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 75 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 75 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 180, height = 75, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
L$quantity <- sub("\n", " ", L$quantity); utils::write.csv(L, file.path(out, "source", "N14_filament_coarse_graining_A.csv"), row.names = FALSE)
cat("  N14/N14_filament_coarse_graining (180 x 75 mm)\n")
