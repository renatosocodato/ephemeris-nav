#!/usr/bin/env Rscript
# Sharing of the extension among the tips of a cell (rung 5, level N9): mean extension per tip against the number of tips of the cell,
# logarithmic axes, one point per cell and epoch, with the median of each number of tips.
# Usage: Rscript r/figures/draw_pool.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
d <- nav_table(file.path(bundle, "tables", "models", "pool_cells.csv"))
acq <- jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json")); LU <- if (acq$length_unit == "um") "µm" else acq$length_unit
d <- d[which(d$mean_extension > 0), ]; if (!nrow(d)) quit()                # no cell extends: nothing to draw
d$epoch <- factor(d$epoch, levels = intersect(c("baseline", "post", "all"), unique(d$epoch)))
groups <- sort(unique(d$group)); GC <- stats::setNames(unlist(TH$semantic$groups)[seq_along(groups)], groups)
m <- stats::aggregate(mean_extension ~ group + epoch + n_tips, d, stats::median)
p <- ggplot(d, aes(n_tips, mean_extension, colour = group)) + geom_point(position = position_jitter(width = 0.06, height = 0, seed = 1), size = 0.8, alpha = 0.55) +
  geom_line(data = m, linewidth = 0.6) + geom_point(data = m, size = 1.4) + scale_colour_manual(values = GC) + facet_wrap(~epoch, nrow = 1) +
  scale_x_log10(breaks = sort(unique(d$n_tips))) + scale_y_log10() +
  labs(title = "Extension per tip against tips per cell", subtitle = "Each point a cell; lines join the medians. Flat when tips are independent, falling when they share a pool",
       x = "Tips of the cell (logarithmic scale)", y = sprintf("Mean extension per tip (%s, logarithmic scale)", LU)) +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     legend.position = "top", legend.justification = c(0, 1), legend.title = element_blank(), strip.background = element_blank(),
                     strip.text = element_text(size = CB$sizes$legend, hjust = 0))
out <- file.path(bundle, "figures", "N9"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N9_pool_sharing")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 150 / 25.4, height = 80 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 150 / 25.4, height = 80 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 150, height = 80, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(d[, c("unit_id", "group", "epoch", "n_tips", "mean_extension", "pool_coupling")], file.path(out, "source", "N9_pool_sharing_A.csv"), row.names = FALSE)
cat("  N9/N9_pool_sharing (150 x 80 mm)\n")
