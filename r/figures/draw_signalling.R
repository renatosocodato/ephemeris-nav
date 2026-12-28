#!/usr/bin/env Rscript
# Onset of the approach against the starting range to the lesion (rung 4, levels N10 and N12): one point per responsive tip,
# logarithmic axes, with a dashed guide of slope 2 (onset following the arrival of the peak of a diffusing cue).
# Usage: Rscript r/figures/draw_signalling.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
d <- nav_table(file.path(bundle, "tables", "models", "signalling_tracks.csv"))
acq <- jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json")); LU <- if (acq$length_unit == "um") "µm" else acq$length_unit; TU <- acq$time_unit
d <- d[d$responsive %in% c(TRUE, "True") & is.finite(d$onset) & d$onset > 0, ]
groups <- sort(unique(d$group)); GC <- stats::setNames(unlist(TH$semantic$groups)[seq_along(groups)], groups)
x0 <- stats::median(d$r0); y0 <- stats::median(d$onset)
p <- ggplot(d, aes(r0, onset, colour = group)) +
  geom_abline(slope = 2, intercept = log10(y0) - 2 * log10(x0), linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
  geom_point(size = 0.9, alpha = 0.8) + scale_colour_manual(values = GC) + scale_x_log10() + scale_y_log10() +
  labs(title = "Onset of the approach against range", subtitle = "Each point a responsive tip; dashed: slope 2, the arrival of the peak of a diffusing cue",
       x = sprintf("Range to the lesion at the event (%s, logarithmic scale)", LU), y = sprintf("Onset of the approach (%s, logarithmic scale)", TU)) +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     legend.position = "top", legend.justification = c(0, 1), legend.title = element_blank())
out <- file.path(bundle, "figures", "N12"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N12_onset_distance")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 110 / 25.4, height = 85 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 110 / 25.4, height = 85 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 110, height = 85, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(d[, c("track_id", "group", "r0", "onset", "max_approach", "adaptation_index")], file.path(out, "source", "N12_onset_distance_A.csv"), row.names = FALSE)
cat("  N12/N12_onset_distance (110 x 85 mm)\n")
