#!/usr/bin/env Rscript
# Overlap of territories between the cells of a subject (rung 6, level N18): neighbour redundancy of each cell by group and epoch,
# one point per cell, with the median of each group.
# Usage: Rscript r/figures/draw_tissue.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
d <- nav_table(file.path(bundle, "tables", "models", "tissue_cells.csv"))
d$epoch <- factor(d$epoch, levels = intersect(c("baseline", "post", "all"), unique(d$epoch)))
groups <- sort(unique(d$group)); GC <- stats::setNames(unlist(TH$semantic$groups)[seq_along(groups)], groups)
D3 <- identical(as.integer(jsonlite::fromJSON(file.path(bundle, "tables", "ingest", "acquisition.json"))$n_dim), 3L)      # in space few tips a cell share no cube
m <- stats::aggregate(neighbour_redundancy ~ group + epoch, d, stats::median)
p <- ggplot(d, aes(group, neighbour_redundancy, colour = group)) + geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.9, alpha = 0.6) +
  geom_crossbar(data = m, aes(ymin = neighbour_redundancy, ymax = neighbour_redundancy), width = 0.5, linewidth = 0.4) +
  scale_colour_manual(values = GC, guide = "none") + facet_wrap(~epoch, nrow = 1) + scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(title = "Territory shared with other cells", subtitle = if (D3) "Each point a cell; bars mark medians. With few tips a cell, 0% is expected with and without tiling" else "Each point a cell; bars mark medians. Low when territories tile, high when they overlap",
       x = NULL, y = sprintf("Visited %s also visited by another cell (%%)", if (D3) "volume" else "area")) +
  theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                     plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                     strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0))
out <- file.path(bundle, "figures", "N18"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE); f <- file.path(out, "N18_tissue_redundancy")
grDevices::cairo_pdf(paste0(f, ".pdf"), width = 150 / 25.4, height = 80 / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
svglite::svglite(paste0(f, ".svg"), width = 150 / 25.4, height = 80 / 25.4); print(p); invisible(grDevices::dev.off())
ragg::agg_png(paste0(f, ".png"), width = 150, height = 80, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
utils::write.csv(d[, c("subject_id", "unit_id", "group", "epoch", "visited_cells", "neighbour_redundancy")], file.path(out, "source", "N18_tissue_redundancy_A.csv"), row.names = FALSE)
cat("  N18/N18_tissue_redundancy (150 x 80 mm)\n")
