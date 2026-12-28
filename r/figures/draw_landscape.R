#!/usr/bin/env Rscript
# The landscape of the tips (level N7): drift of the range to the lesion after the event, drift of the range to the soma in each
# epoch, and the effective potential of the range to the soma, by group, with 90% intervals over tracks.
# Usage: Rscript r/figures/draw_landscape.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
F <- nav_table(file.path(bundle, "tables", "models", "landscape_fields.csv"))
P <- nav_table(file.path(bundle, "tables", "models", "landscape_potential.csv"))
acq <- jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json"))
LU <- if (acq$length_unit == "um") "µm" else acq$length_unit; TU <- acq$time_unit
groups <- sort(unique(F$group)); GC <- stats::setNames(unlist(TH$semantic$groups)[seq_along(groups)], groups)
base <- theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 3, l = 11)), legend.position = "top",
                           legend.justification = c(0, 1), legend.title = element_blank(), legend.key.width = grid::unit(3.2, "mm"),
                           strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0))
F$mid <- (F$range_low + F$range_high) / 2; P$mid <- (P$range_low + P$range_high) / 2
zero <- geom_hline(yintercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22")
a <- F[F$reference == "lesion" & F$epoch == "post", ]
pA <- ggplot(a, aes(mid, drift, colour = group, fill = group)) + zero + geom_ribbon(aes(ymin = drift_ci90_low, ymax = drift_ci90_high), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 0.9) + scale_colour_manual(values = GC) + scale_fill_manual(values = GC) +
  labs(title = "Drift of the range to the lesion", x = sprintf("Range to the lesion (%s)", LU), y = sprintf("Drift (%s/%s; below zero: approach)", LU, TU)) + base
b <- F[F$reference == "soma", ]; b$epoch <- factor(b$epoch, levels = intersect(c("baseline", "post", "all"), unique(b$epoch)))
pB <- ggplot(b, aes(mid, drift, colour = group, fill = group)) + zero + geom_ribbon(aes(ymin = drift_ci90_low, ymax = drift_ci90_high), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 0.9) + scale_colour_manual(values = GC, guide = "none") + scale_fill_manual(values = GC, guide = "none") +
  facet_wrap(~epoch, nrow = 1) + labs(title = "Drift of the range to the soma", x = sprintf("Range to the soma (%s)", LU), y = sprintf("Drift (%s/%s)", LU, TU)) + base
c_ <- P; c_$epoch <- factor(c_$epoch, levels = intersect(c("baseline", "post", "all"), unique(c_$epoch)))
pC <- ggplot(c_, aes(mid, potential, colour = group)) + geom_line(linewidth = 0.6) + scale_colour_manual(values = GC, guide = "none") + facet_wrap(~epoch, nrow = 1) +
  labs(title = "Effective potential of the range to the soma", x = sprintf("Range to the soma (%s)", LU), y = "-ln P, minimum at zero") + base
fig <- pA + pB + pC + plot_layout(design = "AB\nCC", widths = c(1, 1.4)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = CB$sizes$tag, family = CB$font))
out <- file.path(bundle, "figures", "N7"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N7_landscape")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 180 / 25.4, height = 120 / 25.4, family = CB$font); print(fig); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 180 / 25.4, height = 120 / 25.4); print(fig); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 180, height = 120, units = "mm", res = 300); print(fig); invisible(grDevices::dev.off())
utils::write.csv(a, file.path(out, "source", "N7_landscape_A.csv"), row.names = FALSE); utils::write.csv(b, file.path(out, "source", "N7_landscape_B.csv"), row.names = FALSE)
utils::write.csv(c_, file.path(out, "source", "N7_landscape_C.csv"), row.names = FALSE)
cat("  N7/N7_landscape (180 x 120 mm)\n")
