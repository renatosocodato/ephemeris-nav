# The three figures of the evidence, from its tables. Rscript figures.R <directory of tables> <root of the software>
a <- commandArgs(TRUE); D <- a[1]; ROOT <- a[2]
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
TH <- yaml::read_yaml(file.path(ROOT, "spec", "theme.yaml")); K <- TH$colours; ty <- TH$typography
rd <- function(n) read.csv(file.path(D, n), stringsAsFactors = FALSE, check.names = FALSE)
th <- theme_classic(base_size = ty$axis_pt, base_family = ty$family) + theme(axis.text = element_text(size = ty$tick_pt, colour = K$ink), axis.title = element_text(size = ty$axis_pt), axis.line = element_line(linewidth = TH$lines$axis),
  axis.ticks = element_line(linewidth = TH$lines$axis), plot.title = element_text(size = ty$title_pt, face = "plain"), strip.background = element_blank(), strip.text = element_text(size = ty$title_pt, hjust = 0), legend.text = element_text(size = ty$legend_pt),
  legend.title = element_blank(), legend.key.size = unit(3, "mm"), legend.position = "bottom", plot.tag = element_text(size = ty$tag_pt, face = "bold"), panel.spacing = unit(4, "mm"))
put <- function(p, name, w, h) for (e in c("pdf", "png", "svg")) {
  f <- file.path(D, paste0(name, ".", e)); if (e == "pdf") ggsave(f, p, width = w, height = h, units = "mm", device = cairo_pdf) else if (e == "png") ggsave(f, p, width = w, height = h, units = "mm", dpi = 300) else ggsave(f, p, width = w, height = h, units = "mm", device = grDevices::svg) }

# 1. the same tracks in several programs: share of tracks with the same value, as each program defines it, and with one definition for both
A <- rd("agreement.csv"); A$where <- ifelse(A$data == "electric field", "Cells, no missing frame", ifelse(A$missing_frames == "none", "Filopodia, no missing frame", "Filopodia, frames missing"))
A$where <- factor(A$where, c("Cells, no missing frame", "Filopodia, no missing frame", "Filopodia, frames missing"))
A$who <- ifelse(grepl("^celltrackR", A$program), "celltrackR", "TrackMate, CellTracksColab"); A$lab <- gsub("squareDisplacement, one step", "squareDisplacement", A$their_name); A$lab <- gsub("Speed Standard Deviation / Mean Speed", "Speed SD / Mean Speed", A$lab, fixed = TRUE)
o <- unique(A[order(A$who, -(A$same / A$tracks)), c("lab")]); A$lab <- factor(A$lab, rev(o))
A$own <- 100 * A$same / A$tracks; A$one <- 100 * A$same_with_their_definition / A$tracks
p1 <- ggplot(A, aes(y = lab)) + geom_segment(aes(x = own, xend = one, yend = lab), colour = K$hair, linewidth = TH$lines$emphasis) + geom_point(aes(x = one, colour = "their definition, applied here"), size = 1.9) + geom_point(aes(x = own, colour = "each program's own definition"), size = 1.1) +
  facet_grid(who ~ where, scales = "free_y", space = "free_y") + scale_colour_manual(values = c("their definition, applied here" = K$gold, "each program's own definition" = K$navy)) + scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(x = "Tracks with the same value (%)", y = NULL) + th + theme(strip.text.y = element_text(angle = 270, hjust = 0.5))
put(p1, "Fig_agreement", 180, 105)

# 2. the published directedness, and what the field changes
P <- rd("published_directedness.csv"); P <- P[!is.na(P$recomputed), ]; P$what <- paste(ifelse(P$field == "field", "field", "no field"))
pa <- ggplot(P, aes(directedness, recomputed, colour = what)) + geom_abline(slope = 1, intercept = 0, colour = K$hair, linewidth = TH$lines$data) + geom_point(size = 1.6, show.legend = FALSE) + scale_colour_manual(values = c("field" = K$gold, "no field" = K$navy)) + coord_equal(xlim = c(-.1, .9), ylim = c(-.1, .9)) +
  labs(x = "Directedness, as published", y = "Directedness, from the tracks", title = "One point per experiment") + th
G <- rd("group_means.csv"); w <- c("wt, flat, no field", "wt, flat, field", "pax6, flat, no field", "pax6, flat, field"); G <- G[G$group %in% w, ]
G$gen <- factor(ifelse(grepl("^wt", G$group), "wild type", "Pax6 deficient"), c("wild type", "Pax6 deficient")); G$field <- factor(ifelse(grepl("no field", G$group), "no field", "field"), c("no field", "field"))
sel <- function(m, lab, title) { q <- G[G$metric %in% names(m), ]; q$m <- factor(unname(m[q$metric]), unname(m)); ggplot(q, aes(gen, mean, colour = field)) + geom_hline(yintercept = 0, colour = K$hair, linewidth = TH$lines$hair) + geom_pointrange(aes(ymin = ci90_low, ymax = ci90_high), position = position_dodge(.5), size = .25, linewidth = TH$lines$emphasis) +
  scale_colour_manual(values = c("field" = K$gold, "no field" = K$navy)) + labs(x = NULL, y = lab, title = title) + th + if (length(m) > 1) facet_wrap(~m) else NULL }
pb <- sel(c(directedness = "d"), "Directedness", "Direction") + scale_y_continuous(limits = c(0, NA)); pc <- sel(c(mean_speed = "s"), "Mean speed (\u00b5m/min)", "Speed") + scale_y_continuous(limits = c(0, NA))
pd <- sel(c(approach_speed = "toward the cathode", retreat_speed = "away from it"), "Mean speed of steps (\u00b5m/min)", NULL) + scale_y_continuous(limits = c(0, NA))
put((pa + pb + pc + pd + plot_layout(ncol = 2, guides = "collect") + plot_annotation(tag_levels = "A")) & theme(legend.position = "bottom"), "Fig_published", 180, 135)

# 3. a known truth, seen with more and more marking error
S <- rd("truth_speed.csv"); L <- rbind(data.frame(x = S$marking_error_um, y = S$median_speed_here, k = "this software"), data.frame(x = S$marking_error_um, y = S$median_noise_floor, k = "noise floor"), data.frame(x = S$marking_error_um, y = S$median_true_speed, k = "truth"))
cl <- c("this software" = K$navy, "noise floor" = K$muted, "truth" = K$gold, "celltrackR" = K$blue)
ta <- ggplot(L, aes(x, y, colour = k)) + geom_line(linewidth = TH$lines$emphasis) + geom_point(data = data.frame(x = S$marking_error_um, y = S$median_speed_celltrackr, k = "celltrackR"), size = 2, shape = 1) + scale_colour_manual(values = cl) + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Marking error (\u00b5m per axis)", y = "Median speed (\u00b5m/min)", title = "Speed of known tracks") + th
J <- rd("truth_summary.csv"); nm <- c("n2.net_displacement" = "net displacement", "n2.radius_of_gyration" = "radius of gyration", "n2.gyration_anisotropy" = "anisotropy", "n3.mean_speed" = "mean speed", "n2.straightness" = "straightness", "n5.persistence_time" = "persistence time"); J <- J[J$metric %in% names(nm) & J$marking_error_um > 0, ]
J$m <- factor(unname(nm[J$metric]), unname(nm)); Q <- rbind(data.frame(J[c("m", "marking_error_um")], e = J$median_error_yes, n = J$n_yes, k = "called recoverable"), data.frame(J[c("m", "marking_error_um")], e = J$median_error_no, n = J$n_no, k = "called not recoverable")); Q <- Q[!is.na(Q$e) & Q$n >= 10, ]
tb <- ggplot(Q, aes(marking_error_um, e, colour = k)) + geom_line(linewidth = TH$lines$data) + geom_point(size = 1.1) + facet_wrap(~m, ncol = 3) + scale_x_log10(breaks = c(.25, .5, 1, 2, 4)) + scale_y_continuous(limits = c(0, NA)) + scale_colour_manual(values = c("called recoverable" = K$gold, "called not recoverable" = K$navy)) +
  labs(x = "Marking error (\u00b5m per axis)", y = "Distance from the truth (SD between tracks)") + th
put(ta + tb + plot_layout(widths = c(1, 2.1)) + plot_annotation(tag_levels = "A"), "Fig_truth", 180, 80)
