#!/usr/bin/env Rscript
# Simulation-based inference, rungs 2 to 7, two figures in N14:
#   N14_sbi_posteriors  each rung's parameters for every data set of the bundle, as a 90% posterior interval placed in the prior
#                       range (0 = lower bound, 1 = upper bound, on the prior's own scale); the grey band is the prior;
#                       an open point marks a median within 5% of a bound (the data sit at or past the edge of the model's prior).
#   N14_sbi_calibration share of held-out simulations whose 90% posterior interval holds the truth, against posterior contraction,
#                       at the frame interval and marking error nearest to the bundle's design.
#   N14_sbi_resolution  where each parameter is resolved: its mean posterior contraction in the low, middle and high tercile of
#                       every other parameter of the same rung (all pairs), for both marking-error designs.
# Usage: Rscript r/figures/draw_sbi.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "r", "theme", "theme.R")); source(file.path(root, "r", "theme", "palette.R"))
TH <- yaml::read_yaml(file.path(root, "spec", "theme.yaml"))
bundle <- commandArgs(trailingOnly = TRUE)[1]
out <- file.path(bundle, "figures", "N14"); dir.create(file.path(out, "source"), recursive = TRUE, showWarnings = FALSE)
tt <- theme_cb() + theme(plot.title = element_text(size = CB$sizes$title, hjust = 0, margin = margin(b = 1, l = 11)),
                         plot.subtitle = element_text(size = CB$sizes$legend, hjust = 0, colour = TH$colours$muted, margin = margin(b = 3, l = 11)),
                         strip.background = element_blank(), strip.text = element_text(size = CB$sizes$legend, hjust = 0), legend.position = "bottom")
save3 <- function(p, f, w, h) {
  grDevices::cairo_pdf(paste0(f, ".pdf"), width = w / 25.4, height = h / 25.4, family = CB$font); print(p); invisible(grDevices::dev.off())
  svglite::svglite(paste0(f, ".svg"), width = w / 25.4, height = h / 25.4); print(p); invisible(grDevices::dev.off())
  ragg::agg_png(paste0(f, ".png"), width = w, height = h, units = "mm", res = 300); print(p); invisible(grDevices::dev.off())
}
unitpos <- function(x, lo, hi, sc) ifelse(sc == "log", (log(x) - log(lo)) / (log(hi) - log(lo)), (x - lo) / (hi - lo))
rlab <- function(r, m) sprintf("Rung %d, %s", r, sub(" \\(.*\\)$", "", m))

pp <- file.path(bundle, "tables", "models", "sbi_posteriors.csv")
if (file.exists(pp)) {
  d <- nav_table(pp)
  d$lo <- unitpos(d$ci90_low, d$prior_low, d$prior_high, d$prior_scale); d$hi <- unitpos(d$ci90_high, d$prior_low, d$prior_high, d$prior_scale)
  d$mid <- unitpos(d$posterior_median, d$prior_low, d$prior_high, d$prior_scale)
  d$set <- ifelse(d$epoch == "baseline and post", d$group, paste(d$group, d$epoch, sep = ", ")); d$panel <- factor(rlab(d$rung, d$model), levels = unique(rlab(d$rung, d$model)[order(d$rung)]))
  d$edge <- factor(ifelse(pmin(d$mid, 1 - d$mid) < 0.05, "at a prior bound", "inside the prior"), levels = c("inside the prior", "at a prior bound"))
  sets <- sort(unique(d$set)); d$set <- factor(d$set, levels = sets)
  pal <- grDevices::colorRampPalette(c("#2E6B8A", "#9FC3D6", "#8B3A52", "#D9A5B3"))(length(sets))
  p <- ggplot(d, aes(y = parameter)) + annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf, fill = TH$colours$muted, alpha = 0.10) +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = set), position = position_dodge(width = 0.7), linewidth = 0.6) +
    geom_point(aes(x = mid, colour = set, shape = edge), position = position_dodge(width = 0.7), size = 1.1, fill = "white") +
    scale_colour_manual(values = pal, name = NULL) + scale_shape_manual(values = c("inside the prior" = 16, "at a prior bound" = 21), name = NULL, drop = FALSE) + scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("lower", "middle", "upper")) +
    facet_wrap(~panel, ncol = 3, scales = "free_y") + theme(panel.spacing.x = unit(5, "mm"), legend.box = "vertical") +
    labs(title = "Each model's parameters read from the data", subtitle = "90% posterior intervals placed in the prior range, on the prior's scale; grey band, the prior; open point, median at a bound",
         x = "Position in the prior range", y = NULL) + tt
  save3(p, file.path(out, "N14_sbi_posteriors"), 180, 110)
  utils::write.csv(d, file.path(out, "source", "N14_sbi_posteriors_A.csv"), row.names = FALSE)
  cat("  N14/N14_sbi_posteriors (180 x 110 mm)\n")
}

cp <- file.path(bundle, "tables", "quality", "sbi_calibration.csv")
c0 <- nav_table(cp)
c0$design <- factor(ifelse(c0$sigma == 0, "no marking error", sprintf("marking error %g µm", c0$sigma)))
c0$rungl <- factor(rlab(c0$rung, c0$model), levels = unique(rlab(c0$rung, c0$model)[order(c0$rung)]))
p2 <- ggplot(c0, aes(mean_contraction, coverage90, colour = rungl, shape = design)) +
  geom_hline(yintercept = 0.9, colour = TH$colours$muted, linewidth = 0.3, linetype = "dashed") +
  geom_point(size = 1.6, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = parameter), size = 2.0, show.legend = FALSE, min.segment.length = 0.3, segment.size = 0.2, box.padding = 0.15, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = c("#2E6B8A", "#8B3A52", "#D55E00", "#5B8C5A", "#7A6A9E", "#C9971C"), name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_x_continuous(limits = c(min(0, min(c0$mean_contraction)), 1)) + scale_y_continuous(limits = c(max(0, min(c0$coverage90) - 0.05), 1), labels = function(x) paste0(round(100 * x), "%")) +
  labs(title = "Are the posteriors calibrated, and how much do they learn?", subtitle = "Held-out simulations from the prior, 1 min frames; dashed line, the nominal 90%",
       x = "Posterior contraction (1 = the data pin the parameter, 0 = the prior is returned)", y = "90% interval holds the truth") +
  guides(colour = guide_legend(nrow = 2, order = 1), shape = guide_legend(order = 2)) + tt + theme(legend.box = "vertical")
save3(p2, file.path(out, "N14_sbi_calibration"), 180, 100)
utils::write.csv(c0, file.path(out, "source", "N14_sbi_calibration_A.csv"), row.names = FALSE)
cat("  N14/N14_sbi_calibration (180 x 100 mm)\n")

rp <- file.path(bundle, "tables", "quality", "sbi_resolution.csv")
if (file.exists(rp)) {
  r0 <- nav_table(rp)
  r0$design <- factor(ifelse(r0$sigma == 0, "no marking error", sprintf("marking error %g µm", r0$sigma)))
  r0$design <- factor(r0$design, levels = c("no marking error", setdiff(levels(r0$design), "no marking error")))
  r0$rungl <- factor(sprintf("Rung %d", r0$rung), levels = sprintf("Rung %d", sort(unique(r0$rung))))
  r0$row <- paste0(r0$rung, "|", r0$parameter, "  given  ", r0$conditioned_on)
  r0$row <- factor(r0$row, levels = rev(unique(r0$row[order(r0$rung, r0$parameter, r0$conditioned_on)])))
  r0$tercile <- factor(r0$tercile, levels = c("low", "middle", "high"))
  p3 <- ggplot(r0, aes(tercile, row, fill = mean_contraction)) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", mean_contraction), colour = mean_contraction > 0.6), size = 1.7, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
    scale_fill_gradient(low = "#F2EEE9", high = "#2E6B8A", limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Posterior contraction") +
    facet_grid(rungl ~ design, scales = "free_y", space = "free_y") + scale_y_discrete(labels = function(x) sub("^[0-9]+\\|", "", x)) +
    guides(fill = guide_colourbar(barwidth = unit(40, "mm"), barheight = unit(2.5, "mm"), title.vjust = 0.8)) +
    labs(title = "Where each parameter is read", subtitle = "Mean contraction of the parameter (row) in terciles of the true value of the conditioning parameter; held-out simulations, 1 min frames",
         x = "Tercile of the conditioning parameter", y = NULL) + tt + theme(strip.text.y = element_text(angle = 0), panel.grid = element_blank())
  save3(p3, file.path(out, "N14_sbi_resolution"), 180, 200)
  utils::write.csv(r0, file.path(out, "source", "N14_sbi_resolution_A.csv"), row.names = FALSE)
  cat("  N14/N14_sbi_resolution (180 x 200 mm)\n")
}
