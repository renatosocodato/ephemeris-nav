#!/usr/bin/env Rscript
# NAVIGATOR figure engine. Draws the figures of a bundle from its tables, one source table per panel.
# Visual grammar: theme_cb (r/theme: Arial, classic axes, no grid); colours from spec/theme.yaml.
# Usage: Rscript r/figures/draw_bundle.R <bundle directory>
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
here_ <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
source(file.path(here_, "common.R"))
write_fig <- save_fig; save_fig <- function(p, level, name, ...) attempt(level, name, write_fig(p, level, name, ...))

# ------------------------------------------------------------------ panel: trajectory map of one subject
pick_subject <- function() {
  a <- M[M$metric == "n6.approach_rate" & M$reference == "lesion" & !is.na(M$value), ]
  if (!nrow(a)) return(subj$subject_id[1])
  ag <- stats::aggregate(value ~ subject_id, a, function(v) mean(v) * sqrt(length(v)))
  ag$subject_id[which.max(ag$value)]
}
p_map <- function(sid, title = "Tip paths around one lesion") {
  o <- obs[obs$subject_id == sid, ]
  tips <- o[o$role == "tip", ]; tips <- tips[order(tips$track_id, tips$frame), ]
  soma <- o[o$role == "reference:soma", ]; soma <- if (nrow(soma)) stats::aggregate(cbind(x, y) ~ track_id, soma, mean) else data.frame(x = numeric(0), y = numeric(0))
  les <- o[o$role == "reference:lesion", ]; les <- if (nrow(les)) data.frame(x = mean(les$x), y = mean(les$y)) else NULL
  seg <- do.call(rbind, lapply(split(tips, tips$track_id), function(d) {
    k <- which(diff(d$frame) == 1L)
    if (!length(k)) return(NULL)
    data.frame(track_id = d$track_id[k], frame = d$frame[k], x = d$x[k], y = d$y[k], xend = d$x[k + 1L], yend = d$y[k + 1L])
  }))
  if (is.null(seg)) return(NULL); if (is.null(les)) title <- "Tip paths of one subject"; if (D3) title <- paste0(title, ", seen along z")
  ends <- do.call(rbind, lapply(split(tips, tips$track_id), function(d) d[nrow(d), c("track_id", "x", "y")]))
  panel_source("N2", "atlas", "A", seg); panel_source("N2", "N2_trajectory_map", "A", seg)
  ramp <- cb_lerp_lab(cb_lab(TH$colours$navy_tint), cb_lab(TH$colours$navy), 64)
  cen <- if (!is.null(les)) c(les$x, les$y) else c(mean(range(o$x)), mean(range(o$y)))
  R <- max(sqrt((o$x - cen[1])^2 + (o$y - cen[2])^2)) * 1.06
  rings <- if (!is.null(les)) { rr <- pretty(c(0, R), 4); rr <- rr[rr > 0 & rr < R]
    do.call(rbind, lapply(rr, function(r) { a <- seq(0, 2 * pi, length.out = 241); data.frame(r = r, x = cen[1] + r * cos(a), y = cen[2] + r * sin(a)) })) } else NULL
  ringlab <- if (!is.null(rings)) data.frame(r = unique(rings$r), x = cen[1] + unique(rings$r) * cos(pi / 4), y = cen[2] + (if (ydown) -1 else 1) * unique(rings$r) * sin(pi / 4)) else NULL
  p <- ggplot() +
    { if (!is.null(rings)) list(geom_path(data = rings, aes(x, y, group = r), linewidth = CB$line$hair, colour = TH$colours$hair),
      geom_label(data = ringlab, aes(x, y, label = sprintf("%g %s", r, LU)), size = CB$sizes$annot / .pt, colour = TH$colours$muted, family = CB$font,
                 fill = "white", linewidth = 0, label.padding = grid::unit(0.6, "mm"))) } +
    { if (!is.null(les)) list(
      annotate("point", x = les$x, y = les$y, shape = 21, size = 9, stroke = 0, fill = tint(TH$colours$lesion, 0.80)),
      annotate("point", x = les$x, y = les$y, shape = 21, size = 4.2, stroke = 0, fill = tint(TH$colours$lesion, 0.45)),
      annotate("point", x = les$x, y = les$y, shape = 8, size = 1.9, stroke = 0.5, colour = TH$colours$lesion)) } +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend, colour = frame), linewidth = 0.42, lineend = "round") +
    geom_point(data = soma, aes(x, y), shape = 21, size = 2.1, stroke = 0.35, fill = "white", colour = CB$ink) +
    geom_point(data = soma, aes(x, y), shape = 16, size = 0.55, colour = CB$ink) +
    geom_point(data = ends, aes(x, y), shape = 16, size = 0.75, colour = TH$colours$navy) +
    scale_colour_gradientn(colours = ramp, name = sprintf("Time (%s)", TU), breaks = pretty(range(seg$frame), 4),
                           guide = guide_colourbar(barwidth = grid::unit(22, "mm"), barheight = grid::unit(1.4, "mm"), title.position = "left", title.vjust = 1, ticks = FALSE)) +
    { if (ydown) scale_y_reverse() } +
    coord_equal(xlim = cen[1] + c(-R, R), ylim = cen[2] + c(-R, R), expand = FALSE) +
    labs(title = title, x = sprintf("x (%s)", LU), y = sprintf("y (%s)", LU)) + base +
    theme(legend.title = element_text(size = CB$sizes$legend), legend.justification = c(1, 1), legend.box.margin = margin(0, 0, -2, 0))
  p
}

# ------------------------------------------------------------------ panel: range to the event reference over time
p_range <- function(title = "Distance to lesion over time", bin = 5) {
  d <- sref[sref$reference == "lesion", ]
  if (!nrow(d)) return(NULL)
  d <- merge(d, unique(merge(tracks[, c("track_id", "subject_id")], subj[, c("subject_id", "group")])), by = "track_id")
  # tracks that span the epoch (completeness of at least 0.9); when fewer than five per group do, as with tips that are
  # born and retract within the epoch, every track with at least ten steps after the event, each from its own first mark
  full <- M$track_id[M$metric == "n0.track_completeness" & M$epoch == "post" & !is.na(M$value) & M$value >= 0.9]
  ng <- table(unique(d[d$track_id %in% full, c("track_id", "group")])$group)
  rule <- "completeness >= 0.9"
  if (!length(ng) || min(ng) < 5 || length(ng) < length(unique(d$group))) {
    ns <- table(d$track_id); full <- names(ns)[ns >= 10]; rule <- "at least 10 steps after the event"
  }
  d <- d[d$track_id %in% full, ]
  if (!nrow(d)) return(NULL)
  d0 <- stats::aggregate(range0 ~ track_id, d[order(d$frame0), ], function(v) v[1]); names(d0)[2] <- "start"
  d <- merge(d, d0, by = "track_id"); d$rel <- d$range0 - d$start
  d$t <- (floor((d$frame0 - event_frame) / bin) + 0.5) * bin                 # centre of a bin of `bin` frames
  d <- stats::aggregate(rel ~ track_id + group + t, d, mean)                  # one value per track per bin
  q <- do.call(rbind, lapply(split(d, list(d$group, d$t), drop = TRUE), function(z) if (nrow(z) >= 5)
    data.frame(group = z$group[1], t = z$t[1], n = nrow(z), median = stats::median(z$rel), q25 = stats::quantile(z$rel, .25, names = FALSE), q75 = stats::quantile(z$rel, .75, names = FALSE))))
  if (is.null(q) || !nrow(q)) return(NULL)
  q <- q[order(q$group, q$t), ]; q$track_rule <- rule
  panel_source("N6", "atlas", "B", q); panel_source("N6", "N6_range_over_time", "A", q)
  ggplot(q, aes(t, median, colour = group, fill = group)) +
    geom_hline(yintercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.65, lineend = "round", linejoin = "round") +
    scale_colour_manual(values = GC) + scale_fill_manual(values = GC) + key_groups +
    labs(title = title, x = sprintf("Time since the event (%s, %d-%s bins)", TU, bin, TU), y = sprintf("Change in distance to lesion (%s)", LU)) + base
}

# ------------------------------------------------------------------ panel: raster of radial classes
p_raster <- function(reference = "soma", title = "Radial state of every tip") {
  d <- sref[sref$reference == reference, ]
  if (!nrow(d)) return(NULL)
  tg <- unique(merge(tracks[, c("track_id", "subject_id")], subj[, c("subject_id", "group")]))
  d <- merge(d, tg, by = "track_id")
  late <- d$epoch %in% c("post", "all"); if (!any(late)) late <- TRUE; ord <- stats::aggregate(range_rate ~ track_id + group, d[late, ], mean)
  ord <- ord[order(match(ord$group, groups), ord$range_rate), ]; ord$row <- seq_len(nrow(ord))
  d <- merge(d, ord[, c("track_id", "row")], by = "track_id")
  d$radial_class <- factor(d$radial_class, levels = c("outward", "zero", "inward"))
  panel_source("N4", "atlas", "C", d[, c("track_id", "group", "row", "frame0", "radial_class")]); panel_source("N4", "N4_state_raster", "A", d[, c("track_id", "group", "row", "frame0", "radial_class")])
  cols <- unlist(TH$semantic$radial_class)
  br <- stats::aggregate(row ~ group, ord, function(v) c(min(v), max(v)))
  lab <- data.frame(group = br$group, y = rowMeans(br$row))
  ggplot(d, aes(frame0, row, fill = radial_class)) + geom_tile(width = 1, height = 1) +
    { if (!is.na(event_frame)) geom_vline(xintercept = event_frame - 0.5, linewidth = 0.45, colour = TH$colours$lesion) } +
    { if (nrow(br) > 1) geom_hline(yintercept = br$row[-1, 1] - 0.5, linewidth = 0.5, colour = "white") } +
    scale_fill_manual(values = cols, labels = c(outward = "away from soma", zero = "no change", inward = "toward soma"), drop = FALSE) +
    scale_y_continuous(breaks = lab$y, labels = lab$group, expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
    labs(title = title, x = sprintf("Time (%s)", TU), y = NULL) + base +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(angle = 0, hjust = 1, size = CB$sizes$axis),
          legend.key.size = grid::unit(2.6, "mm"))
}

# ------------------------------------------------------------------ panel: contrasts as standardised differences
p_forest <- function(title = "Standardised differences between groups") {
  if (!nrow(C)) return(NULL)
  C$reference[is.na(C$reference)] <- ""
  pick <- data.frame(metric = c("n3.mean_speed", "n3.pause_fraction", "n3.speed_cv", "n2.radius_of_gyration", "n4.radial_persistence", "n4.zero_rate_fraction", "n6.approach_rate", "n6.taxis_index"),
                     reference = c("", "", "", "", "soma", "soma", "lesion", "lesion"),
                     label = c("Mean speed", "Pause fraction", "CV of speed", "Radius of gyration", "Radial persistence", "Zero radial rate", "Approach to lesion", "Taxis index"), stringsAsFactors = FALSE)
  ep <- if ("post" %in% C$epoch) "post" else C$epoch[1]
  d <- merge(pick, C[C$epoch == ep, ], by = c("metric", "reference")); if (!nrow(d)) return(NULL)
  d$label <- factor(d$label, levels = rev(pick$label))
  d <- d[is.finite(d$hedges_g), ]; if (!nrow(d)) return(NULL)
  # each contrast reads "A minus B": positive g is higher in A, negative higher in B; one facet per contrast
  ab <- do.call(rbind, strsplit(as.character(d$contrast), " minus ", fixed = TRUE)); d$first <- ab[, 1]; d$second <- ab[, 2]
  d$dir <- ifelse(d$g_ci90_low > 0, "pos", ifelse(d$g_ci90_high < 0, "neg", "ns"))
  d$col <- ifelse(d$dir == "pos", unname(unlist(GC[d$first])), ifelse(d$dir == "neg", unname(unlist(GC[d$second])), TH$colours$muted))
  cons <- unique(d$contrast); d$contrast <- factor(d$contrast, levels = cons)
  lim <- max(abs(c(d$g_ci90_low, d$g_ci90_high)), na.rm = TRUE) * 1.12
  sh <- unique(d[, c("contrast", "first", "second")])
  sh$fa <- vapply(sh$first, function(g) tint(GC[[g]], 0.90), ""); sh$fb <- vapply(sh$second, function(g) tint(GC[[g]], 0.90), "")
  sh$ca <- unname(unlist(GC[sh$first])); sh$cb <- unname(unlist(GC[sh$second]))
  panel_source("N13", "atlas", "F", d[, c("label", "metric", "reference", "epoch", "contrast", "hedges_g", "g_ci90_low", "g_ci90_high", "n_first", "n_second")])
  panel_source("N13", "N13_contrasts", "A", d[, c("label", "metric", "reference", "epoch", "contrast", "hedges_g", "g_ci90_low", "g_ci90_high", "n_first", "n_second")])
  ggplot(d, aes(hedges_g, label)) +
    geom_rect(data = sh, aes(xmin = -lim, xmax = 0, ymin = -Inf, ymax = Inf, fill = fb), inherit.aes = FALSE) +
    geom_rect(data = sh, aes(xmin = 0, xmax = lim, ymin = -Inf, ymax = Inf, fill = fa), inherit.aes = FALSE) +
    geom_vline(xintercept = 0, linewidth = CB$line$axis, colour = CB$spine) +
    geom_segment(aes(x = g_ci90_low, xend = g_ci90_high, yend = label, colour = col), linewidth = 0.75, lineend = "round") + geom_point(aes(colour = col), size = 1.7) +
    geom_text(data = sh, aes(x = -lim, y = Inf, label = sprintf("higher in %s", second), colour = cb), inherit.aes = FALSE, hjust = -0.04, vjust = 1.5, size = CB$sizes$annot / .pt, family = CB$font) +
    geom_text(data = sh, aes(x = lim, y = Inf, label = sprintf("higher in %s", first), colour = ca), inherit.aes = FALSE, hjust = 1.04, vjust = 3.1, size = CB$sizes$annot / .pt, family = CB$font) +
    scale_fill_identity() + scale_colour_identity() + scale_x_continuous(limits = c(-lim, lim), expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = c(0.6, 2.2))) +
    { if (length(cons) > 1) facet_wrap(~contrast, nrow = 1, labeller = labeller(contrast = function(x) if (length(cons) > 2) sub(" minus ", " minus\n", x) else x)) } +
    labs(title = title, x = if (length(cons) > 1) sprintf("Hedges g, %s epoch (first group minus second)", ep) else sprintf("Hedges g, %s epoch (%s)", ep, cons[1]), y = NULL) +
    base + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
}

# ------------------------------------------------------------------ panel: step-length distribution and heading
p_steps <- function(title = "Step speed by radial state") {
  d <- sref[sref$reference == "soma", ]; if (!nrow(d)) return(NULL)
  d$speed <- abs(d$range_rate); d <- d[d$radial_class != "zero", ]; if (!nrow(d)) return(NULL)
  d$radial_class <- factor(d$radial_class, levels = c("outward", "inward"))
  panel_source("N1", "N1_step_primitives", "A", d[, c("track_id", "epoch", "frame0", "range_rate", "radial_class")])
  ggplot(d, aes(speed, colour = radial_class)) + stat_ecdf(linewidth = 0.6, pad = FALSE) +
    scale_colour_manual(values = unlist(TH$semantic$radial_class)[c("outward", "inward")], labels = c(outward = "away from soma", inward = "toward soma")) +
    scale_x_continuous(trans = "sqrt", breaks = c(0.1, 0.5, 1, 2, 4)) + facet_wrap(~epoch, nrow = 1) +
    labs(title = title, x = sprintf("Radial speed (%s, square-root scale)", RATE), y = "Cumulative share of steps") + base
}

# ------------------------------------------------------------------ panel: a curve against lag, mean over tracks with its interval
p_curve <- function(curve, title, ylab, level, fig, logxy = FALSE) {
  d <- CS[CS$curve == curve & CS$n_tracks >= 5, ]; if (!nrow(d)) return(NULL)
  if (logxy) d <- d[d$mean > 0 & !is.na(d$ci90_low) & d$ci90_low > 0, ]
  if (!nrow(d)) return(NULL)
  d$epoch <- factor(d$epoch, levels = intersect(c("baseline", "post", "all"), unique(d$epoch)))
  panel_source(level, fig, "A", d[, c("group", "epoch", "lag", "lag_time", "n_tracks", "mean", "ci90_low", "ci90_high", "unit")])
  p <- ggplot(d, aes(lag_time, mean, colour = group, fill = group)) +
    (if (!logxy) geom_hline(yintercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22")) +
    geom_ribbon(aes(ymin = ci90_low, ymax = ci90_high), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.65, lineend = "round", linejoin = "round") +
    scale_colour_manual(values = GC) + scale_fill_manual(values = GC) + key_groups + facet_wrap(~epoch, nrow = 1) +
    labs(title = title, x = sprintf("Lag (%s%s)", TU, if (logxy) ", logarithmic scale" else ""), y = ylab) + base
  if (logxy) p <- p + scale_x_log10() + scale_y_log10()
  p
}

# ------------------------------------------------------------------ panel: a distribution, share of counts per bin by group
p_dist <- function(distribution, reference = "", title, xlab, level, fig, epochs = NULL, angle = FALSE, xmax = NULL) {
  d <- DS[DS$distribution == distribution & DS$reference == reference, ]; if (!is.null(epochs)) d <- d[d$epoch %in% epochs, ]
  if (!nrow(d)) return(NULL)
  d$epoch <- factor(d$epoch, levels = intersect(c("baseline", "post", "all"), unique(d$epoch)))
  d$mid <- (d$lower + d$upper) / 2
  if (!is.null(xmax)) d <- d[d$upper <= xmax, ]
  panel_source(level, fig, "A", d[, c("group", "epoch", "reference", "bin", "lower", "upper", "unit", "count", "n_total", "share")])
  st <- do.call(rbind, lapply(split(d, list(d$group, d$epoch), drop = TRUE), function(z) { z <- z[order(z$lower), ]
    data.frame(group = z$group[1], epoch = z$epoch[1], x = c(rbind(z$lower, z$upper)), y = rep(z$share, each = 2)) }))
  chance <- if (angle && D3 && min(d$lower) >= -1e-9) do.call(rbind, lapply(levels(d$epoch), function(e) { z <- unique(d[d$epoch == e, c("lower", "upper")]); z <- z[order(z$lower), ]; data.frame(epoch = factor(e, levels = levels(d$epoch)), x = c(rbind(z$lower, z$upper)), y = rep((cos(z$lower) - cos(pmin(z$upper, pi))) / 2, each = 2)) }))    # in space angles near a right angle are the most common by chance
  p <- ggplot(st, aes(x, y, colour = group)) + (if (!is.null(chance)) geom_line(data = chance, aes(x, y), inherit.aes = FALSE, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22")) + geom_line(linewidth = 0.6, lineend = "round", linejoin = "round") +
    scale_colour_manual(values = GC) + key_groups + facet_wrap(~epoch, nrow = 1) + scale_y_continuous(expand = expansion(mult = c(0, 0.06)), limits = c(0, NA)) +
    labs(title = title, x = xlab, y = "Share of counts") + base
  if (angle) p <- p + scale_x_continuous(breaks = c(-pi, -pi / 2, 0, pi / 2, pi), labels = c("−π", "−π/2", "0", "π/2", "π"))
  p
}

# ------------------------------------------------------------------ panel: p-values of the tests of one track, against the uniform
p_pvals <- function(title = "p-values of the tests per track") {
  tests <- c("n15.sign_test_drift" = "sign test of drift", "n15.adjusted_drift_test.p" = "t test, effective n", "n15.record_count.p_signflip" = "record count, sign flips",
             "n15.sign_runs_test.p" = "runs test of signs")
  d <- M[M$metric %in% names(tests) & !is.na(M$value) & M$reference != "", ]; if (!nrow(d)) return(NULL)
  d$test <- factor(tests[d$metric], levels = unname(tests))
  d$cell <- paste0(d$epoch, ", ", d$reference); d$cell <- factor(d$cell, levels = intersect(c("baseline, soma", "post, soma", "post, lesion", "all, soma"), unique(d$cell)))
  d <- d[!is.na(d$cell), ]
  panel_source("N15", "N15_p_values", "A", d[, c("track_id", "group", "epoch", "reference", "metric", "value")])
  cols <- stats::setNames(c(TH$colours$navy, TH$colours$blue, TH$colours$gold, TH$colours$muted), unname(tests))
  ggplot(d, aes(value, colour = test)) + geom_abline(slope = 1, intercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
    stat_ecdf(linewidth = 0.55, pad = FALSE) + scale_colour_manual(values = cols) + facet_wrap(~cell, nrow = 1) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.7))) +
    labs(title = title, x = "p-value", y = "Cumulative share of tracks") + base
}

cat("figures:\n")
sid <- pick_subject()
pA <- p_map(sid); pB <- p_range(); pC <- p_raster()
pD <- p_rain("n3.mean_speed", "", "Mean tip speed per track", sprintf("Mean speed (%s)", RATE), "N3", "N3_mean_speed", "D")
pE <- p_rain("n6.approach_rate", "lesion", "Approach to lesion per track", sprintf("Approach rate (%s)", RATE), "N6", "N6_approach_rate", "E", epochs = "post")
pF <- p_forest()
pG <- p_rain("n3.pause_fraction", "", "Pause fraction per track", "Share of steps with zero speed", "N3", "N3_pause_fraction", "A")
pH <- p_rain("n4.radial_persistence", "soma", "Radial persistence per track", "Share of step pairs keeping their state", "N4", "N4_radial_persistence", "A")
pI <- p_rain("n2.radius_of_gyration", "", "Radius of gyration per track", sprintf("Radius of gyration (%s)", LU), "N2", "N2_radius_of_gyration", "A")
pJ <- p_steps()

pK <- p_curve("n5.msd", "Mean squared displacement", sprintf("Mean squared displacement (%s², logarithmic scale)", LU), "N5", "N5_msd", logxy = TRUE)
pL <- p_curve("n5.velocity_autocorrelation", "Velocity autocorrelation", sprintf("Velocity autocorrelation (%s²/%s²)", LU, TU), "N5", "N5_velocity_autocorrelation")
pM <- p_rain("n9.polarization_order", "soma", "Polarisation of a cell's tips", "Polarisation order (0 to 1)", "N9", "N9_polarization_order", "A")
pN <- p_rain("n9.tip_cross_correlation", "soma", "Correlation between tips of a cell", "Correlation of radial rates", "N9", "N9_tip_cross_correlation", "A")
pO <- p_rain("n10.territory_coverage", "", "Territory coverage per cell", "Visited area / territory area", "N10", "N10_territory_coverage", "A")
pP <- p_rain("n10.full_surveillance_time", "", "Time to half coverage per cell", sprintf("Time to half coverage (%s)", TU), "N10", "N10_surveillance_time", "A")
pQ <- p_rain("n18.search_efficiency", "", "Search efficiency per track", sprintf("Visited area per path length (%s)", LU), "N18", "N18_search_efficiency", "A")
pR <- p_rain("n12.response_gain", "", "Speed gain after the event", "Relative change in mean speed", "N12", "N12_response_gain", "A", epochs = "post")
pS <- p_rain("n6.commitment_time", "lesion", "Commitment time per track", sprintf("Commitment time (%s)", TU), "N6", "N6_commitment_time", "A", epochs = "post")
pT <- p_rain("n20.peclet_number", "lesion", "Péclet number per track", "Péclet number", "N20", "N20_peclet_number", "A", epochs = "post")
pU <- p_dist("n5.displacement_distribution.lag1", "", "Displacement in one frame", sprintf("Displacement at a lag of 1 frame (%s)", LU), "N5", "N5_displacement_lag1")
pV <- p_dist("n5.displacement_distribution.lag10", "", "Displacement in ten frames", sprintf("Displacement at a lag of 10 frames (%s)", LU), "N5", "N5_displacement_lag10")
pW <- p_dist("n5.turning_angle_distribution", "", "Turning angle between steps", "Turning angle (rad)", "N5", "N5_turning_angle", angle = TRUE)
pX <- p_dist("n1.bearing_to_reference", "lesion", "Bearing to the lesion", "Bearing to the lesion (rad; 0 is straight toward it)", "N6", "N6_bearing_to_lesion", epochs = "post", angle = TRUE)
pY <- p_dist("n1.range_rate", "soma", "Radial rate from the soma", sprintf("Range rate (%s)", RATE), "N1", "N1_range_rate")
pZ <- p_pvals()
if (!is.null(pU)) save_fig(pU, "N5", "N5_displacement_lag1", 120, 70)
if (!is.null(pV)) save_fig(pV, "N5", "N5_displacement_lag10", 120, 70)
if (!is.null(pW)) save_fig(pW, "N5", "N5_turning_angle", 120, 70)
if (!is.null(pX)) save_fig(pX, "N6", "N6_bearing_to_lesion", 80, 70)
if (!is.null(pY)) save_fig(pY, "N1", "N1_range_rate", 120, 70)
if (!is.null(pZ)) save_fig(pZ, "N15", "N15_p_values", 170, 72)
if (!is.null(pK)) save_fig(pK, "N5", "N5_msd", 120, 70)
if (!is.null(pL)) save_fig(pL, "N5", "N5_velocity_autocorrelation", 120, 70)
if (!is.null(pM)) save_fig(pM, "N9", "N9_polarization_order", 90, 70)
if (!is.null(pN)) save_fig(pN, "N9", "N9_tip_cross_correlation", 90, 70)
if (!is.null(pO)) save_fig(pO, "N10", "N10_territory_coverage", 90, 70)
if (!is.null(pP)) save_fig(pP, "N10", "N10_surveillance_time", 90, 70)
if (!is.null(pQ)) save_fig(pQ, "N18", "N18_search_efficiency", 90, 70)
if (!is.null(pR)) save_fig(pR, "N12", "N12_response_gain", 70, 70)
if (!is.null(pS)) save_fig(pS, "N6", "N6_commitment_time", 70, 70)
if (!is.null(pT)) save_fig(pT, "N20", "N20_peclet_number", 70, 70)
if (!is.null(pA)) save_fig(pA, "N2", "N2_trajectory_map", 120, 118)
if (!is.null(pI)) save_fig(pI, "N2", "N2_radius_of_gyration", 90, 70)
if (!is.null(pJ)) save_fig(pJ, "N1", "N1_step_primitives", 120, 66)
if (!is.null(pD)) save_fig(pD, "N3", "N3_mean_speed", 90, 70)
if (!is.null(pG)) save_fig(pG, "N3", "N3_pause_fraction", 90, 70)
if (!is.null(pC)) save_fig(pC, "N4", "N4_state_raster", 180, 80)
if (!is.null(pH)) save_fig(pH, "N4", "N4_radial_persistence", 90, 70)
if (!is.null(pB)) save_fig(pB, "N6", "N6_range_over_time", 90, 70)
if (!is.null(pE)) save_fig(pE, "N6", "N6_approach_rate", 70, 70)
ncon <- if (nrow(C)) length(unique(C$contrast)) else 1
if (!is.null(pF)) save_fig(pF, "N13", "N13_contrasts", if (ncon > 1) 180 else 110, 72)

ok <- !vapply(list(pA, pB, pC, pD, pE, pF), is.null, logical(1))
if (all(ok)) {
  design <- if (ncon > 1) "AAB\nAAD\nCCE\nFFF" else "AAB\nAAD\nCCC\nEFF"     # several contrasts: one facet each, full width
  atlas <- pA + pB + pC + pD + pE + pF + plot_layout(design = design, heights = c(1, 1, 0.9, 0.95)) +
    plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = CB$sizes$tag, family = CB$font, hjust = 0, vjust = 1), plot.tag.position = c(0, 1))
  SRC <- lapply(SRC, function(s) { if (identical(s$fig, "atlas")) s else s })
  save_fig(atlas, "atlas", "atlas", 180, 225)
}
finish()
