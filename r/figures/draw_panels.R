#!/usr/bin/env Rscript
# The panels of spec/outputs.yaml that draw_bundle.R and the draw_<module>.R scripts do not draw: one figure per panel, each with its source table.
# A panel whose tables are absent or empty is skipped, so that any data set that runs can be drawn.
# Usage: Rscript r/figures/draw_panels.R <bundle directory>      a second argument, a regular expression, draws some figures only
invisible(tryCatch(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), warning = function(w) NULL))
here_ <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
source(file.path(here_, "common.R"))
only <- commandArgs(trailingOnly = TRUE)[2]; if (is.na(only)) only <- ""; Z <- qnorm(0.95)
tb <- function(...) { f <- file.path(bundle, "tables", ...); if (!file.exists(f)) return(data.frame()); d <- rd(...); if ("reference" %in% names(d)) d$reference[is.na(d$reference)] <- ""; d }
EP <- function(e) factor(e, levels = intersect(c("baseline", "post", "all"), unique(e)))
who <- unique(merge(tracks[, c("track_id", "subject_id", "unit_id")], subj[, c("subject_id", "group")]))
steps <- tb("primitives", "steps.csv"); steps <- merge(steps, who, by = "track_id"); SR <- merge(sref, who, by = "track_id")
PH <- tb("models", "physical_tracks.csv"); PY <- yaml::read_yaml(file.path(root, "spec", "physics.yaml"))$constants
KC <- lapply(PY, function(z) z$value); for (k in intersect(names(acq$physics), names(KC))) KC[[k]] <- acq$physics[[k]]
dash <- function(...) geom_hline(..., linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22")
vdash <- function(...) geom_vline(..., linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22")
gcols <- function(fill = TRUE) c(list(scale_colour_manual(values = GC), key_groups), if (fill) list(scale_fill_manual(values = GC)))
note <- function(x, y, l, h = 0, v = -0.4) annotate("text", x = x, y = y, label = l, hjust = h, vjust = v, size = CB$sizes$annot / .pt, family = CB$font, colour = TH$colours$muted)
bar <- function(w = 18) guide_colourbar(barwidth = grid::unit(w, "mm"), barheight = grid::unit(1.4, "mm"), title.position = "left", title.vjust = 1, ticks = FALSE)
keytitle <- theme(legend.title = element_text(size = CB$sizes$legend))
even <- function(lim) { b <- signif(lim * 0.7, 1); c(-b, 0, b) }                      # three labels around zero
div <- function(name, lim, aes = "fill") (if (aes == "fill") scale_fill_gradient2 else scale_colour_gradient2)(low = TH$colours$gold, mid = "#F4F4F4", high = TH$colours$blue, limits = c(-lim, lim), oob = scales::squish, name = name, breaks = even(lim), guide = bar())
wide <- function(ms, ref = "", keep = c("track_id", "group", "epoch")) {              # one row per track and epoch, one column per metric
  d <- M[M$metric %in% ms & M$reference %in% ref & !is.na(M$value), c(keep, "metric", "value")]; if (!nrow(d)) return(d)
  o <- NULL; for (m in ms) { z <- d[d$metric == m, c(keep, "value")]; names(z)[4] <- sub("^n[0-9]+[.]", "", m); o <- if (is.null(o)) z else merge(o, z, by = keep) }
  o$epoch <- EP(o$epoch); o
}
km <- function(t, e) {                                                               # Kaplan-Meier survival
  u <- sort(unique(t[e])); s <- 1; o <- data.frame(t = 0, s = 1); for (x in u) { s <- s * (1 - sum(e & t == x) / sum(t >= x)); o <- rbind(o, data.frame(t = x, s = s)) }
  m <- max(t); if (m > max(o$t)) o <- rbind(o, data.frame(t = m, s = s)); o
}
by_time <- function(d, v, bin = 5, zero = event_frame, need = 5) {                   # median and quartiles over tracks in bins of time
  zero <- if (is.na(zero)) min(d$frame0) else zero
  d$t <- (floor((d$frame0 - zero) / bin) + 0.5) * bin * dt; d$v <- d[[v]]; d <- d[!is.na(d$v), ]; if (!nrow(d)) return(NULL)
  d <- stats::aggregate(v ~ track_id + group + epoch + t, d, mean)
  o <- do.call(rbind, lapply(split(d, list(d$group, d$epoch, d$t), drop = TRUE), function(z) if (nrow(z) >= need) data.frame(group = z$group[1], epoch = z$epoch[1], t = z$t[1], n_tracks = nrow(z),
    median = median(z$v), q25 = quantile(z$v, .25, names = FALSE), q75 = quantile(z$v, .75, names = FALSE)))); if (is.null(o)) return(NULL); o[order(o$group, o$t), ]
}
dt <- as.numeric(acq$frame_interval)
draw <- function(level, name, w, h, f) {                                             # f returns list(p = plot, d = source table)
  if (nzchar(only) && !grepl(only, name)) return(invisible())
  attempt(level, name, { r <- f(); if (is.null(r) || (is.data.frame(r$d) && !nrow(r$d))) cat(sprintf("  %s/%s skipped: nothing to draw\n", level, name)) else {
    if (!is.null(r$d)) panel_source(level, name, "A", r$d); save_fig(r$p, level, name, w, h) } })
}
rain <- function(level, name, metric, ref, title, ylab, epochs = NULL, w = 90) {
  if (nzchar(only) && !grepl(only, name)) return(invisible())
  attempt(level, name, { p <- p_rain(metric, ref, title, ylab, level, name, "A", epochs = epochs); if (is.null(p)) cat(sprintf("  %s/%s skipped: nothing to draw\n", level, name)) else save_fig(p, level, name, w, 70) })
}
scatter <- function(d, x, y, title, xl, yl, a = 0.7) ggplot(d, aes(.data[[x]], .data[[y]], colour = group)) + geom_point(size = 0.8, alpha = a, shape = 16) + gcols(FALSE) + labs(title = title, x = xl, y = yl) + base
TL <- if (is.na(event_frame)) sprintf("Time (%s)", TU) else sprintf("Time since the event (%s)", TU)
evline <- if (!is.na(event_frame)) geom_vline(xintercept = 0, linewidth = 0.45, colour = TH$colours$lesion)
RC <- unlist(TH$semantic$radial_class); RL <- c(outward = "away from soma", zero = "no change", inward = "toward soma"); refcol <- unlist(TH$semantic$reference)
cat("panels:\n")

# ================================================================== N0
draw("N0", "N0_marking_error", 100, 62, function() {
  m <- tb("ingest", "metrology.csv"); if (!nrow(m)) return(NULL); tw <- tb("quality", "twin_parameters.csv"); g <- function(q, r = "") { v <- m$value[m$quantity == q & m$reference == r]; if (length(v)) v else NA }
  d <- data.frame(what = c("Smallest coordinate increment", "Marking error per axis", "Step of the soma mark", "Step of the lesion mark", "Smallest displacement seen", "Median step of a tip"),
    value = c(g("n0.quantization_step"), if (nrow(tw)) as.numeric(tw$value[tw$parameter == "sigma"]) else NA, g("n0.reference_jitter.rms_step", "soma"), g("n0.reference_jitter.rms_step", "lesion"),
              if (nrow(tw)) as.numeric(tw$value[tw$parameter == "min_detectable_displacement"]) else NA, median(step_len(steps))), of = c("instrument", "instrument", "reference", "reference", "instrument", "tip"))
  if (D3) { d$what[1:2] <- c("Smallest increment in the plane", "Marking error in the plane"); d <- rbind(d, data.frame(what = c("Smallest increment along z", "Marking error along z"), value = c(g("n0.quantization_step.z"), if (nrow(tw)) as.numeric(tw$value[tw$parameter == "sigma_z"]) else NA), of = "instrument")) }
  d <- d[!is.na(d$value), ]; d$what <- factor(d$what, levels = d$what[order(d$value)])
  list(d = d, p = ggplot(d, aes(value, what, colour = of)) + geom_segment(aes(x = 0, xend = value, yend = what), linewidth = 0.5) + geom_point(size = 1.9) +
    scale_colour_manual(values = c(instrument = TH$colours$muted, reference = TH$colours$gold, tip = TH$colours$navy), labels = c(instrument = "instrument", reference = "reference marks", tip = "tips")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.06))) + labs(title = "Marking error and quantisation", x = sprintf("Length (%s)", LU), y = NULL) + base)
})
draw("N0", "N0_gap_spectrum", 120, 66, function() {
  d <- DS[DS$distribution == "n0.gap_length_spectrum", ]; if (!nrow(d)) return(NULL); d$epoch <- EP(d$epoch)
  list(d = d[, c("group", "epoch", "lower", "count", "n_total", "share")], p = ggplot(d, aes(lower, count, fill = group)) + geom_col(position = position_dodge2(preserve = "single", padding = 0.1), width = 0.8) +
    scale_fill_manual(values = GC) + facet_wrap(~epoch, nrow = 1) + scale_x_continuous(breaks = function(l) seq(max(1, ceiling(l[1])), floor(l[2]), by = max(1, ceiling(diff(l) / 6)))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) + labs(title = "Lengths of the gaps in tracks", x = "Successive frames without a mark", y = "Number of gaps") + base)
})
draw("N0", "N0_reference_jitter", 90, 66, function() {
  d <- obs[grepl("^reference:", obs$role), ]; if (!nrow(d)) return(NULL); d$reference <- sub("^reference:", "", d$role); ep <- if (is.na(event_frame)) 0 else as.integer(d$frame >= event_frame)
  k <- paste(d$track_id, ep); d$distance <- sqrt((d$x - ave(d$x, k))^2 + (d$y - ave(d$y, k))^2 + (if (D3) (d$z - ave(d$z, k))^2 else 0)); ref <- unique(d$reference); cc <- refcol[ref]; cc[is.na(cc)] <- TH$colours$muted; names(cc) <- ref
  list(d = d[, c("track_id", "frame", "reference", "distance")], p = ggplot(d, aes(distance, colour = reference)) + stat_ecdf(linewidth = 0.6, pad = FALSE) + scale_colour_manual(values = cc) +
    labs(title = "Wander of the reference marks", x = sprintf("Distance from the mean of its epoch (%s)", LU), y = "Cumulative share of marks") + base)
})
# ================================================================== N1
draw("N1", "N1_step_length", 120, 66, function() { if (!nrow(steps)) return(NULL)
  d <- steps[, c("track_id", "group", "epoch", "frame0")]; d$length <- step_len(steps); d$epoch <- EP(d$epoch)
  list(d = d, p = ggplot(d, aes(length, colour = group)) + stat_ecdf(linewidth = 0.6, pad = FALSE) + gcols(FALSE) + facet_wrap(~epoch, nrow = 1) +
    coord_cartesian(xlim = c(0, quantile(d$length, 0.995, names = FALSE))) + labs(title = "Length of one step", x = sprintf("Step length (%s)", LU), y = "Cumulative share of steps") + base) })
draw("N1", "N1_range_over_time", 140, 72, function() {
  d <- SR[SR$reference == "soma", ]; if (!nrow(d)) return(NULL); n <- table(d$unit_id); u <- names(n)[which.max(n)]; d <- d[d$unit_id == u, ]; d <- d[order(d$track_id, d$frame0), ]
  lim <- quantile(abs(d$range_rate), 0.95, names = FALSE); zero <- if (is.na(event_frame)) 0 else event_frame; d$t <- (d$frame0 - zero) * dt
  list(d = d[, c("unit_id", "track_id", "epoch", "t", "range0", "range1", "range_rate")], p = ggplot(d, aes(t, range0, xend = t + dt, yend = range1, colour = range_rate, group = track_id)) + evline +
    geom_segment(linewidth = 0.55, lineend = "round") + scale_colour_gradient2(low = TH$colours$gold, mid = "#BDBDBD", high = TH$colours$blue, limits = c(-lim, lim), breaks = even(lim), oob = scales::squish, name = sprintf("Range rate (%s)", RATE), guide = bar()) +
    labs(title = "Range of one cell's tips", x = TL, y = sprintf("Range to the soma (%s)", LU)) + base + keytitle)
})
draw("N1", "N1_roses", 150, 72, function() {
  if (D3) {                                                                        # in space: three coordinates that are uniform when no direction is preferred
    mt <- tb("ingest", "metrology.csv"); q3 <- function(n) { v <- mt$value[mt$quantity == n]; if (length(v) && is.finite(v[1])) v[1] else 0 }
    s <- steps[steps$planar_speed > 0 & !is.na(steps$heading) & step_len(steps) >= 4 * max(q3("n0.quantization_step"), q3("n0.quantization_step.z")) - 1e-9, ]; if (!nrow(s)) return(NULL)
    one <- function(z, v, what) data.frame(group = z$group, epoch = z$epoch, value = v, what = rep(what, nrow(z))); b <- SR[SR$reference == "lesion" & !is.na(SR$bearing), ]
    b <- merge(b[, c("track_id", "group", "epoch", "frame0", "bearing")], s[, c("track_id", "epoch", "frame0")])
    h <- rbind(one(s, s$heading / pi, "azimuth / π"), one(s, sin(s$elevation), "sine of the elevation"), if (nrow(b)) one(b, cos(b$bearing), "cosine of the bearing")); K <- 10
    h$bin <- pmin(floor((h$value + 1) / 2 * K + 1e-9), K - 1); h$panel <- factor(paste(h$what, h$epoch, sep = "\n"), levels = unique(paste(h$what, h$epoch, sep = "\n")))
    d <- do.call(rbind, lapply(split(h, list(h$panel, h$group), drop = TRUE), function(z) { n <- tabulate(z$bin + 1, K); data.frame(panel = z$panel[1], group = z$group[1], low = (0:(K - 1)) / K * 2 - 1, steps = n, relative = n / sum(n) * K) }))
    st <- do.call(rbind, lapply(split(d, list(d$panel, d$group), drop = TRUE), function(z) data.frame(panel = z$panel[1], group = z$group[1], x = c(rbind(z$low, z$low + 2 / K)), y = rep(z$relative, each = 2))))
    return(list(d = d, p = ggplot(st, aes(x, y, colour = group)) + dash(yintercept = 1) + geom_path(linewidth = 0.6) + gcols(FALSE) + facet_wrap(~panel, nrow = 1) + scale_x_continuous(breaks = c(-1, 0, 1), labels = c("−1", "0", "1")) + scale_y_continuous(limits = c(0, NA)) +
      labs(title = "Directions of the steps in space", x = "Each coordinate runs evenly from −1 to 1 when no direction is preferred (dashed)", y = "Steps relative to uniform") + base))
  }
  mt <- tb("ingest", "metrology.csv"); qz <- mt$value[mt$quantity == "n0.quantization_step"]; qz <- if (length(qz) && is.finite(qz[1])) qz[1] else 0      # a step of few increments has few possible directions
  keep <- steps$planar_speed > 0 & !is.na(steps$heading) & sqrt(steps$dx^2 + steps$dy^2) >= 4 * qz - 1e-9; long <- steps[keep, c("track_id", "epoch", "frame0")]; h <- steps[keep, c("group", "epoch", "heading")]; names(h)[3] <- "angle"; h$what <- rep("heading", nrow(h)); b <- merge(SR[SR$reference == "lesion" & !is.na(SR$bearing), c("track_id", "group", "epoch", "frame0", "bearing")], long)[, c("group", "epoch", "bearing")]; names(b)[3] <- "angle"
  if (nrow(b)) { b$what <- rep("bearing to lesion", nrow(b)); h <- rbind(h, b) }; if (!nrow(h)) return(NULL)
  K <- 16; h$bin <- floor((h$angle %% (2 * pi)) / (2 * pi / K) + 0.5) %% K; h$cell <- paste(h$what, h$epoch, sep = ", ")
  d <- do.call(rbind, lapply(split(h, list(h$cell, h$group), drop = TRUE), function(z) { n <- tabulate(z$bin + 1, K); data.frame(panel = z$cell[1], group = z$group[1], angle_deg = (0:(K - 1)) * 360 / K, steps = n, relative = n / sum(n) * K) }))
  lv <- unique(h$cell); d$panel <- factor(d$panel, levels = lv)
  cl <- do.call(rbind, lapply(split(d, list(d$panel, d$group), drop = TRUE), function(z) { z <- z[order(z$angle_deg), ]; w <- z[1, ]; w$angle_deg <- w$angle_deg + 360; rbind(z, w) }))
  xy <- function(a, r) data.frame(x = r * cos(a * pi / 180), y = r * sin(a * pi / 180)); cl <- cbind(cl, xy(cl$angle_deg, cl$relative)); R <- max(cl$relative) * 1.12
  ring <- do.call(rbind, lapply(pretty(c(0, R), 3), function(r) if (r > 0 && r < R) cbind(r = r, xy(seq(0, 360, 3), r))))
  list(d = d, p = ggplot() + geom_path(data = ring, aes(x, y, group = r), linewidth = CB$line$hair, colour = TH$colours$hair) + geom_path(data = xy(seq(0, 360, 3), 1), aes(x, y), linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") +
    geom_segment(data = data.frame(a = c(0, 90, 180, 270)), aes(x = 0, y = 0, xend = R * cos(a * pi / 180), yend = R * sin(a * pi / 180)), linewidth = CB$line$hair, colour = TH$colours$hair) +
    geom_path(data = cl, aes(x, y, colour = group), linewidth = 0.6, linejoin = "round") + gcols(FALSE) + facet_wrap(~panel, nrow = 1) + coord_equal(xlim = c(-R, R), ylim = c(-R, R)) +
    labs(title = "Headings and bearings", x = "Zero angle to the right; radius: steps of four increments or more, relative to uniform (dashed)", y = NULL) + base + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()))
})
# ================================================================== N2, N3
draw("N2", "N2_trajectory_depth", 110, 80, function() { if (!D3) return(NULL)      # the side view of the subject with most marks
  t <- obs[obs$role == "tip" & !is.na(obs$x), ]; if (!nrow(t)) return(NULL); s <- names(which.max(table(t$subject_id))); t <- t[t$subject_id == s, ]; t <- t[order(t$track_id, t$frame), ]; k <- which(diff(t$frame) == 1L & t$track_id[-1] == t$track_id[-nrow(t)]); if (!length(k)) return(NULL)
  d <- data.frame(track_id = t$track_id[k], frame = t$frame[k], x = t$x[k], z = t$z[k], xend = t$x[k + 1L], zend = t$z[k + 1L]); r <- obs[obs$subject_id == s & obs$role != "tip" & !is.na(obs$x), ]; into <- !identical(acq$z_orientation, "out_of_sample")
  p <- ggplot(d) + geom_segment(aes(x, z, xend = xend, yend = zend, colour = frame), linewidth = 0.42, lineend = "round") + scale_colour_gradient(low = TH$colours$navy_tint, high = TH$colours$navy, name = sprintf("Time (%s)", TU), breaks = pretty(range(d$frame), 4), guide = bar(22))
  if (nrow(r)) { r <- stats::aggregate(cbind(x, z) ~ track_id + role, r, mean); p <- p + geom_point(data = r, aes(x, z, shape = role == "reference:soma"), size = 1.9, stroke = 0.45, fill = "white", colour = ifelse(r$role == "reference:lesion", TH$colours$lesion, CB$ink)) + scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 8), guide = "none") }
  if (into) p <- p + scale_y_reverse(); list(d = d, p = p + coord_equal() + labs(title = "Tip paths of one subject, seen from the side", x = sprintf("x (%s)", LU), y = sprintf(if (is.null(acq$z_orientation)) "z (%s)" else "z (%s), deeper downwards", LU)) + base + keytitle) })
draw("N2", "N2_straightness_path", 120, 68, function() { d <- wide(c("n2.path_length", "n2.straightness")); if (!nrow(d)) return(NULL)
  list(d = d, p = scatter(d, "path_length", "straightness", "Straightness against path length", sprintf("Path length (%s)", LU), "Straightness (0 to 1)") + facet_wrap(~epoch, nrow = 1)) })
draw("N2", "N2_hull_gyration", 120, 68, function() { d <- wide(c("n2.radius_of_gyration", "n2.convex_hull_area")); if (!nrow(d)) return(NULL); d <- d[d$radius_of_gyration > 0 & d$convex_hull_area > 0, ]
  list(d = d, p = scatter(d, "radius_of_gyration", "convex_hull_area", if (D3) "Hull surface against gyration" else "Hull area against gyration", sprintf("Radius of gyration (%s, logarithmic scale)", LU), sprintf(if (D3) "Surface of the convex hull (%s², logarithmic scale)" else "Convex hull area (%s², logarithmic scale)", LU)) + scale_x_log10() + scale_y_log10() + facet_wrap(~epoch, nrow = 1)) })
draw("N3", "N3_speed_over_time", 110, 68, function() { q <- by_time(steps, "planar_speed"); if (is.null(q)) return(NULL)
  list(d = q, p = ggplot(q, aes(t, median, colour = group, fill = group, group = paste(group, epoch))) + evline + geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.65) + gcols() +
    labs(title = "Tip speed over time", x = TL, y = sprintf("Speed (%s), median and quartiles", RATE)) + base) })
draw("N3", "N3_pause_run", 120, 68, function() { d <- wide(c("n3.run_durations.mean", "n3.pause_durations.mean")); if (!nrow(d)) return(NULL)
  list(d = d, p = scatter(d, "run_durations.mean", "pause_durations.mean", "Pause duration against run duration", sprintf("Mean run (%s, logarithmic scale)", TU), sprintf("Mean pause (%s)", TU)) + scale_x_log10() + facet_wrap(~epoch, nrow = 1)) })
draw("N3", "N3_speed_variability", 120, 68, function() { d <- wide(c("n3.mean_speed", "n3.speed_cv")); if (!nrow(d)) return(NULL)
  list(d = d, p = scatter(d, "mean_speed", "speed_cv", "Speed variability against mean speed", sprintf("Mean speed (%s)", RATE), "Coefficient of variation of speed") + facet_wrap(~epoch, nrow = 1)) })
# ================================================================== N4
draw("N4", "N4_transition_matrix", if (length(groups) > 2) 170 else 130, if (length(groups) > 2) 90 else 104, function() {
  d <- S[grepl("^n4.transition_matrix[.]", S$metric) & S$reference == "soma" & !is.na(S$mean), ]; if (!nrow(d)) return(NULL); k <- do.call(rbind, strsplit(sub("^n4.transition_matrix[.]", "", d$metric), "_to_"))
  st <- c("outward", "zero", "inward"); lb <- c("away", "none", "toward"); d$from <- factor(k[, 1], levels = rev(st), labels = rev(lb)); d$to <- factor(k[, 2], levels = st, labels = lb); d$epoch <- EP(d$epoch); d$group <- factor(d$group, levels = groups)
  list(d = d[, c("group", "epoch", "from", "to", "n_tracks", "mean", "ci90_low", "ci90_high")], p = ggplot(d, aes(to, from, fill = mean)) + geom_tile(colour = "white", linewidth = 0.8) + facet_grid(epoch ~ group) +
    scale_fill_gradient(low = "#F4F4F4", high = TH$colours$navy, limits = c(0, NA), n.breaks = 4, name = "Probability", guide = bar()) + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(title = "Transitions between radial states", x = "Next step, relative to the soma", y = "This step") + base + keytitle + theme(axis.line = element_blank(), axis.ticks = element_blank())) })
draw("N4", "N4_dwell_survival", 150, 72, function() {
  d <- SR[SR$reference == "soma", ]; if (!nrow(d)) return(NULL); d <- d[order(d$track_id, d$epoch, d$frame0), ]; k <- paste(d$track_id, d$epoch); n <- nrow(d)
  brk <- c(TRUE, k[-1] != k[-n] | diff(d$frame0) != 1); new <- brk | c(TRUE, d$radial_class[-1] != d$radial_class[-n]); id <- cumsum(new); st <- which(new); en <- c(st[-1] - 1, n)
  r <- data.frame(group = d$group[st], epoch = d$epoch[st], state = d$radial_class[st], steps = en - st + 1, seen_start = !brk[st], seen_end = c(!brk[en[-length(en)] + 1], FALSE)); r <- r[r$seen_start, ]
  o <- do.call(rbind, lapply(split(r, list(r$group, r$epoch, r$state), drop = TRUE), function(z) if (sum(z$seen_end) >= 5) { s <- km(z$steps, z$seen_end); data.frame(group = z$group[1], epoch = z$epoch[1], state = z$state[1], dwell = s$t * dt, survival = s$s, runs = nrow(z)) })); if (is.null(o)) return(NULL)
  o <- o[o$survival > 0, ]; o$state <- factor(o$state, levels = names(RL)); o$cell <- factor(paste(o$group, o$epoch, sep = ", "), levels = as.vector(t(outer(groups, levels(EP(o$epoch)), paste, sep = ", "))))
  list(d = o, p = ggplot(o, aes(dwell, survival, colour = state)) + geom_step(linewidth = 0.6) + scale_colour_manual(values = replace(RC, "zero", TH$colours$muted), labels = RL) + facet_wrap(~cell, nrow = if (nlevels(droplevels(o$cell)) > 4) 2 else 1) + scale_y_log10() +
    labs(title = "Dwell time in each radial state", x = sprintf("Dwell time (%s)", TU), y = "Share still in the state (logarithmic scale)") + base) })
# ================================================================== N6, N7
draw("N6", "N6_directional_cosine", 80, 70, function() { d <- SR[SR$reference == "lesion" & !is.na(SR$directional_cosine), c("track_id", "group", "epoch", "frame0", "directional_cosine")]; if (!nrow(d)) return(NULL)
  list(d = d, p = ggplot(d, aes(directional_cosine, colour = group)) + stat_function(fun = function(x) 1 - acos(pmin(pmax(x, -1), 1)) / pi, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22", n = 401) + stat_ecdf(linewidth = 0.6, pad = FALSE) + gcols(FALSE) +
    labs(title = "Alignment of steps with the lesion", x = "Cosine between step and lesion direction", y = "Cumulative share of steps (dashed: any direction)") + base) })
draw("N6", "N6_first_passage", 90, 70, function() { d <- tb("models", "declared_tracks.csv"); if (!nrow(d) || !any(d$status == "reached" | !is.na(d$first_passage_time))) return(NULL)
  d$e <- !is.na(d$first_passage_time); d$t <- ifelse(d$e, d$first_passage_time, d$follow_up); o <- do.call(rbind, lapply(split(d, d$group), function(z) { s <- km(z$t, z$e); data.frame(group = z$group[1], time = s$t, share = 1 - s$s, tips = nrow(z)) }))
  list(d = o, p = ggplot(o, aes(time, share, colour = group)) + geom_step(linewidth = 0.65) + gcols(FALSE) + scale_y_continuous(limits = c(0, max(0.1, o$share) * 1.05)) +
    labs(title = "First passage to the target radius", x = sprintf("Time since the event (%s)", TU), y = sprintf("Share within %g %s of the lesion", d$target_radius[1], LU)) + base) })
draw("N7", "N7_diffusion", 150, 70, function() { d <- tb("models", "landscape_fields.csv"); d <- d[!is.na(d$diffusion), ]; if (!nrow(d)) return(NULL)
  d$mid <- (d$range_low + d$range_high) / 2; d$cell <- paste0("to the ", d$reference, ", ", d$epoch); d$cell <- factor(d$cell, levels = unique(d$cell[order(d$reference == "lesion", match(d$epoch, c("baseline", "post", "all")))]))
  list(d = d[, c("group", "epoch", "reference", "range_low", "range_high", "n_steps", "diffusion")], p = ggplot(d, aes(mid, diffusion, colour = group)) + geom_line(linewidth = 0.6) + geom_point(size = 0.9) + gcols(FALSE) + facet_wrap(~cell, nrow = 1, scales = "free_x") + scale_y_continuous(limits = c(0, NA)) +
    labs(title = "Diffusion of the range", x = sprintf("Range (%s)", LU), y = sprintf("Diffusion coefficient (%s²/%s)", LU, TU)) + base) })
EM <- tb("models", "ensemble_maps.csv")
draw("N7", "N7_probability_current", if (length(groups) > 2) 180 else 130, 74, function() {
  a <- EM[EM$metric == "n7.probability_current.lesion", ]; b <- EM[EM$metric == "n7.probability_current.soma", ]; if (!nrow(a)) return(NULL); k <- c("group", "epoch", "bin1", "bin2"); d <- merge(a[, c(k, "low1", "high1", "low2", "high2", "value", "n")], b[, c(k, "value")], by = k, suffixes = c("_lesion", "_soma"))
  d$x <- (d$low1 + d$high1) / 2; d$y <- (d$low2 + d$high2) / 2; w <- d$high1[1] - d$low1[1]; d$size <- sqrt(d$value_lesion^2 + d$value_soma^2); g <- max(d$size); L <- 0.9 * w * sqrt(d$size / g) / pmax(d$size, 1e-300); d$xe <- d$value_lesion * L; d$ye <- d$value_soma * L; d$group <- factor(d$group, levels = groups)
  list(d = d[, c(k, "x", "y", "value_lesion", "value_soma", "n")], p = ggplot(d, aes(x, y)) + geom_tile(aes(fill = n), width = w, height = w) + geom_segment(aes(x = x - xe / 2, y = y - ye / 2, xend = x + xe / 2, yend = y + ye / 2), linewidth = 0.4, colour = CB$ink, arrow = grid::arrow(length = grid::unit(1.1, "mm"), type = "closed")) +
    facet_wrap(~group, nrow = 1) + scale_fill_gradient(low = "#F4F4F4", high = TH$colours$gold, n.breaks = 3, name = "Steps in the cell", guide = bar()) + coord_equal() +
    labs(title = "Probability currents after the event", x = sprintf("Range to the lesion (%s)", LU), y = sprintf("Range to the soma (%s)", LU)) + base + keytitle) })
# ================================================================== N8
grid_dots <- function(d) { d$cell <- factor(paste(d$group, d$epoch, sep = ", "), levels = as.vector(t(outer(groups, levels(EP(d$epoch)), paste, sep = ", ")))); d$col <- mapply(function(g, e) tint(GC[[g]], TH$semantic$epoch_tone[[e]] %||% 0), d$group, as.character(d$epoch)); d }
PG <- tb("models", "physical_groups.csv"); pd <- position_dodge(width = 0.65)
key4 <- function(d) { u <- unique(d[order(d$cell), c("cell", "col")]); scale_colour_manual(values = stats::setNames(u$col, u$cell)) }
draw("N8", "N8_rates_against_bounds", 130, 72, function() { if (!nrow(PG)) return(NULL)
  pick <- c("n8.rate_limiting_polymer.microtubule" = "Growth / microtubule growth", "n8.rate_limiting_polymer.actin" = "Growth / free actin filament", "n8.implied_monomer_concentration" = "Implied actin / linear limit", "n8.catastrophe_capping_ratio" = "Reversal / capping", "n8.pause_gtpase_ratio" = "Pause / GTPase cycle")
  d <- PG[PG$metric %in% names(pick) & !is.na(PG$value) & PG$group %in% groups, ]; if (!nrow(d)) return(NULL); f <- ifelse(d$metric == "n8.implied_monomer_concentration", 1 / KC$linear_limit_uM, 1); for (v in c("value", "ci90_low", "ci90_high")) d[[v]] <- d[[v]] * f
  d$what <- factor(pick[d$metric], levels = rev(unname(pick))); d <- grid_dots(d)
  list(d = d[, c("what", "metric", "group", "epoch", "value", "ci90_low", "ci90_high", "n", "causal_use")], p = ggplot(d, aes(value, what, colour = cell, group = cell)) + annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = tint(TH$colours$lesion, 0.90)) + geom_vline(xintercept = 1, linewidth = 0.45, colour = TH$colours$lesion) +
    geom_linerange(aes(xmin = ci90_low, xmax = ci90_high), position = pd, linewidth = 0.6) + geom_point(position = pd, size = 1.3) + key4(d) + scale_x_log10(limits = c(NA, 3), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    labs(title = "Implied rates against their bounds", x = "Ratio to the bound (logarithmic scale; shaded: beyond it)", y = NULL) + base) })
draw("N8", "N8_energy_budget", 130, 68, function() { if (!nrow(PG)) return(NULL); kt <- KC$atp_free_energy_kT
  a <- PG[PG$metric == "n8.surveillance_energy_cost" & PG$group %in% groups & !is.na(PG$value), ]; a$what <- rep("ATP spent on growth", nrow(a)); for (v in c("value", "ci90_low", "ci90_high")) a[[v]] <- a[[v]] * kt
  b <- PG[PG$metric == "n7.power_toward_target" & PG$reference == "soma" & PG$group %in% groups & !is.na(PG$value), ]; b$what <- rep("Work against drag", nrow(b)); c0 <- c("what", "group", "epoch", "value", "ci90_low", "ci90_high"); d <- rbind(a[, c0], b[, c0])
  iv <- tb("models", "invariants.csv"); if (nrow(iv)) { i <- iv[iv$check == "tur_bound" & iv$reference == "soma" & is.finite(suppressWarnings(as.numeric(iv$rhs))) & iv$status != "outside_validity", ]; if (nrow(i)) d <- rbind(d, data.frame(what = "Least dissipation", group = i$group, epoch = i$epoch, value = as.numeric(i$rhs), ci90_low = NA, ci90_high = NA)) }
  if (!nrow(d)) return(NULL); d$what <- factor(d$what, levels = c("Least dissipation", "Work against drag", "ATP spent on growth")); d <- grid_dots(d)
  list(d = d[, c0], p = ggplot(d, aes(value, what, colour = cell, group = cell)) + geom_linerange(aes(xmin = ci90_low, xmax = ci90_high), position = pd, linewidth = 0.6, na.rm = TRUE) + geom_point(position = pd, size = 1.4) + key4(d) + scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE, big.mark = ",")) +
    labs(title = "Energy budget of a tip", x = expression(paste("Power (", k[B], "T/min, logarithmic scale)")), y = NULL) + base) })
draw("N8", "N8_load_stall", 100, 70, function() { d <- PH[PH$metric == "n8.ratchet_load" & !is.na(PH$value), ]; if (!nrow(d)) return(NULL); d$epoch <- EP(d$epoch); st <- KC$kT_pN_nm / (KC$delta_um * 1000) * log(KC$free_actin_uM / KC$critical_uM); d$stall <- st
  list(d = d[, c("track_id", "group", "epoch", "value", "stall")], p = ggplot(d, aes(value, colour = group)) + geom_vline(xintercept = st, linewidth = 0.45, colour = TH$colours$lesion) + stat_ecdf(linewidth = 0.6, pad = FALSE) + gcols(FALSE) + facet_wrap(~epoch, nrow = 1) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.06))) + labs(title = "Load per filament against stall", x = "Implied load per filament (pN; orange: stall)", y = "Cumulative share of tips") + base) })
# ================================================================== N9
draw("N9", "N9_tip_correlation_matrix", 96, 96, function() {
  d <- SR[SR$reference == "soma" & SR$epoch %in% c("post", "all"), ]; if (!nrow(d)) return(NULL); n <- tapply(d$track_id, d$unit_id, function(v) sum(table(v) >= 10)); u <- names(n)[which.max(n)]; if (n[[u]] < 3) return(NULL)
  d <- d[d$unit_id == u, ]; k <- table(d$track_id); d <- d[d$track_id %in% names(k)[k >= 10], ]; W <- tapply(d$range_rate, list(d$frame0, d$track_id), mean); R <- suppressWarnings(cor(W, use = "pairwise.complete.obs")); R[crossprod(!is.na(W)) < 10] <- NA; shown <- R; R[is.na(R)] <- 0; K <- ncol(R)
  h <- hclust(as.dist(1 - R), "average"); o <- h$order; pos <- numeric(K); pos[o] <- seq_len(K); X <- numeric(K - 1); sg <- NULL; nm <- sub(paste0("^", gsub("([|.])", "\\\\\\1", u), "[|_]?"), "", colnames(R))
  for (i in seq_len(K - 1)) { p <- lapply(h$merge[i, ], function(j) if (j < 0) c(pos[-j], 0) else c(X[j], h$height[j])); X[i] <- (p[[1]][1] + p[[2]][1]) / 2; H <- h$height[i]; sg <- rbind(sg, data.frame(x = c(p[[1]][1], p[[1]][1], p[[2]][1]), xend = c(p[[1]][1], p[[2]][1], p[[2]][1]), y = c(p[[1]][2], H, p[[2]][2]), yend = H)) }
  s <- 0.22 * K / max(h$height); sg$y <- K + 0.62 + sg$y * s; sg$yend <- K + 0.62 + sg$yend * s; q <- expand.grid(i = seq_len(K), j = seq_len(K)); q$r <- mapply(function(a, b) shown[o[a], o[b]], q$i, q$j); q$first <- nm[o[q$i]]; q$second <- nm[o[q$j]]; q$r[q$i == q$j] <- NA; lim <- max(0.3, max(abs(q$r), na.rm = TRUE))
  list(d = cbind(unit_id = u, q[, c("first", "second", "r")]), p = ggplot() + geom_tile(data = q, aes(i, j, fill = r), colour = "white", linewidth = 0.6) + geom_segment(data = sg, aes(x, y, xend = xend, yend = yend), linewidth = 0.35, colour = CB$ink, lineend = "square") +
    scale_fill_gradient2(low = TH$colours$gold, mid = "#F4F4F4", high = TH$colours$blue, limits = c(-lim, lim), na.value = "#DDDDDD", breaks = even(lim), name = "Correlation of radial rates", guide = bar()) + scale_x_continuous(breaks = seq_len(K), labels = nm[o], expand = c(0, 0)) + scale_y_continuous(breaks = seq_len(K), labels = nm[o], expand = c(0, 0)) + coord_equal() +
    labs(title = "Correlation between one cell's tips", x = "Tip", y = "Tip") + base + keytitle + theme(axis.line = element_blank(), axis.ticks = element_blank())) })
draw("N9", "N9_polarity_over_time", 110, 68, function() {
  AX <- c("x", "y", if (D3) "z"); so <- obs[obs$role == "reference:soma", c("unit_id", "frame", AX)]; if (!nrow(so)) return(NULL); names(so)[-(1:2)] <- paste0("s", AX); d <- merge(obs[obs$role == "tip", c("unit_id", "subject_id", "frame", AX)], so, by = c("unit_id", "frame")); d$dx <- d$x - d$sx; d$dy <- d$y - d$sy; d$dz <- if (D3) d$z - d$sz else 0; d$r <- sqrt(d$dx^2 + d$dy^2 + d$dz^2); d$k <- 1
  a <- stats::aggregate(cbind(dx, dy, dz, r, k) ~ unit_id + subject_id + frame, d, sum); a <- a[a$k >= 2, ]; if (!nrow(a)) return(NULL); a$polarity <- sqrt(a$dx^2 + a$dy^2 + a$dz^2) / a$r; a <- merge(a, subj[, c("subject_id", "group")]); a$track_id <- a$unit_id; a$frame0 <- a$frame; a$epoch <- if (is.na(event_frame)) "all" else ifelse(a$frame < event_frame, "baseline", "post")
  q <- by_time(a, "polarity", need = 3); if (is.null(q)) return(NULL); names(q)[4] <- "n_cells"
  list(d = q, p = ggplot(q, aes(t, median, colour = group, fill = group, group = paste(group, epoch))) + evline + geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.65) + gcols() + scale_y_continuous(limits = c(0, 1)) +
    labs(title = "Polarity of cells over time", x = TL, y = "Polarity vector length (0 to 1)") + base) })
draw("N9", "N9_protrusion_lifetime", 90, 70, function() {
  d <- obs[obs$role == "tip", ]; if (!nrow(d)) return(NULL); fs <- stats::aggregate(frame ~ subject_id, obs, range); a <- stats::aggregate(frame ~ track_id + subject_id, d, range); a <- merge(a, fs, by = "subject_id", suffixes = c("", "_s")); a$t <- (a$frame[, 2] - a$frame[, 1] + 1) * dt; a$whole <- a$frame[, 1] > a$frame_s[, 1] & a$frame[, 2] < a$frame_s[, 2]
  a <- merge(a, subj[, c("subject_id", "group")]); o <- do.call(rbind, lapply(split(a, a$group), function(z) { s <- km(z$t, z$whole); data.frame(group = z$group[1], time = s$t, survival = s$s, tracks = nrow(z), seen_whole = sum(z$whole)) }))
  list(d = o, p = ggplot(o, aes(time, survival, colour = group)) + geom_step(linewidth = 0.65) + gcols(FALSE) + scale_y_continuous(limits = c(0, 1)) + labs(title = "Lifetime of the protrusions", x = sprintf("Duration (%s)", TU), y = "Share still present") + base) })
# ================================================================== N10
draw("N10", "N10_response_surface", if (length(groups) > 2) 180 else 140, if (length(groups) > 3) 110 else 72, function() { d <- EM[EM$metric == "n10.response_surface" & !is.na(EM$value), ]; if (!nrow(d)) return(NULL); lim <- quantile(abs(d$value), 0.98, names = FALSE); d$group <- factor(d$group, levels = groups)
  list(d = d[, c("group", "epoch", "low1", "high1", "low2", "high2", "value", "n")], p = ggplot(d, aes((low2 + high2) / 2, (low1 + high1) / 2, fill = value)) + geom_tile(aes(width = high2 - low2, height = high1 - low1)) + facet_wrap(~group, nrow = if (length(groups) > 3) 2 else 1) + div(sprintf("Approach rate (%s)", RATE), lim) +
    scale_x_continuous(expand = c(0, 0), breaks = function(l) { b <- pretty(l, 4); b[b < l[2] * 0.97] }) + scale_y_continuous(expand = c(0, 0)) + labs(title = "Response by distance and time", x = sprintf("Time since the event (%s)", TU), y = sprintf("Distance to the lesion (%s)", LU)) + base + keytitle) })
draw("N10", "N10_coverage_map", 120, 84, function() { t <- obs[obs$role == "tip" & !is.na(obs$x), ]; if (!nrow(t)) return(NULL); n <- table(t$unit_id); u <- names(n)[which.max(n)]; t <- t[t$unit_id == u, ]; G <- 2; t$epoch <- EP(if (is.na(event_frame)) rep("all", nrow(t)) else ifelse(t$frame < event_frame, "baseline", "post"))
  t$gx <- (floor(t$x / G) + 0.5) * G; t$gy <- (floor(t$y / G) + 0.5) * G; d <- stats::aggregate(frame ~ gx + gy + epoch, t, length); names(d)[4] <- "visits"; h <- do.call(rbind, lapply(split(t, t$epoch, drop = TRUE), function(z) { k <- chull(z$x, z$y); z[c(k, k[1]), c("x", "y", "epoch")] })); s <- obs[obs$unit_id %in% u & obs$role == "reference:soma", ]
  p <- ggplot() + geom_path(data = h, aes(x, y), linewidth = 0.35, colour = TH$colours$muted) + geom_tile(data = d, aes(gx, gy, fill = visits), width = G, height = G) + facet_wrap(~epoch, nrow = 1) + scale_fill_gradient(low = TH$colours$navy_tint, high = TH$colours$navy, trans = "log10", name = "Marks in the cell", guide = bar()) + coord_equal() +
    labs(title = if (D3) "Ground covered by one cell, seen along z" else "Ground covered by one cell", x = sprintf("x (%s)", LU), y = sprintf("y (%s)", LU)) + base + keytitle; if (nrow(s)) p <- p + annotate("point", x = mean(s$x), y = mean(s$y), shape = 21, size = 2, fill = "white", colour = CB$ink, stroke = 0.4); if (ydown) p <- p + scale_y_reverse(); list(d = cbind(unit_id = u, d), p = p) })
r0 <- SR[SR$reference == "lesion" & SR$epoch %in% c("post", "all"), ]; r0 <- r0[order(r0$track_id, r0$frame0), ]; r1 <- r0[!duplicated(r0$track_id, fromLast = TRUE), c("track_id", "range1")]; r0 <- r0[!duplicated(r0$track_id), c("track_id", "group", "range0")]
draw("N10", "N10_front_position", 90, 70, function() { m <- wide("n6.commitment_time", "lesion"); if (!nrow(m) || !nrow(r0)) return(NULL); d <- merge(m, r0[, c("track_id", "range0")], by = "track_id"); d <- d[d$epoch %in% c("post", "all"), ]; if (nrow(d) < 5) return(NULL)
  list(d = d, p = scatter(d, "commitment_time", "range0", "Distance reached by the commitment front", sprintf("Commitment time (%s)", TU), sprintf("Range to the lesion at the event (%s)", LU)) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.55)) })
# ================================================================== N11
draw("N11", "N11_heading_target", if (length(groups) > 2) 180 else 140, if (length(groups) > 3) 110 else 78, function() { d <- merge(SR[SR$reference == "lesion" & !is.na(SR$bearing), c("track_id", "group", "epoch", "frame0", "bearing", if (D3) c("target_azimuth", "target_elevation"))], steps[steps$planar_speed > 0, c("track_id", "epoch", "frame0", "heading", if (D3) "elevation")]); if (nrow(d) < 100) return(NULL)
  if (D3) {                                                                        # the eight octants of space, named by the signs of x, y and z
    oc <- function(a, e) { s <- function(v) ifelse(v >= 0, "+", "−"); paste0(s(cos(a) * cos(e)), s(sin(a) * cos(e)), s(sin(e))) }; lv <- c("+++", "−++", "−−+", "+−+", "++−", "−+−", "−−−", "+−−"); d$h <- factor(oc(d$heading, d$elevation), levels = lv); d$t <- factor(oc(d$target_azimuth, d$target_elevation), levels = lv)
    o <- do.call(rbind, lapply(split(d, d$group), function(z) { n <- table(z$h, z$t); q <- as.data.frame(n / sum(n)); e <- as.vector(outer(rowSums(n), colSums(n)) / sum(n)^2); data.frame(group = z$group[1], heading = q$Var1, target = q$Var2, steps = as.vector(n), relative = ifelse(e * nrow(z) >= 5, q$Freq / e, NA)) })); o$excess <- log2(pmax(o$relative, 0.25)); o$group <- factor(o$group, levels = groups)
    return(list(d = o, p = ggplot(o, aes(target, heading, fill = excess)) + geom_tile() + facet_wrap(~group, nrow = if (length(groups) > 3) 2 else 1) + scale_fill_gradient2(low = TH$colours$gold, mid = "#F4F4F4", high = TH$colours$blue, limits = c(-1.5, 1.5), oob = scales::squish, na.value = "white", breaks = c(-1, 0, 1), labels = c("half", "equal", "double"), name = "Steps relative to chance", guide = bar(24)) + coord_equal() +
      labs(title = "Heading against the lesion's direction", x = "Octant of the lesion (signs of x, y, z)", y = "Octant of the step") + base + keytitle + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))))
  }
  K <- 12; b <- function(a) floor((a %% (2 * pi)) / (2 * pi / K) + 1e-9) %% K; d$h <- b(d$heading + pi); d$t <- b(d$heading + d$bearing + pi)
  o <- do.call(rbind, lapply(split(d, d$group), function(z) { n <- table(factor(z$h, 0:(K - 1)), factor(z$t, 0:(K - 1))); q <- as.data.frame(n / sum(n)); e <- outer(rowSums(n), colSums(n)) / sum(n)^2; data.frame(group = z$group[1], heading = (as.integer(as.character(q$Var1)) + 0.5) * 2 * pi / K - pi, target = (as.integer(as.character(q$Var2)) + 0.5) * 2 * pi / K - pi, steps = as.vector(n), relative = ifelse(as.vector(e) * nrow(z) >= 5, q$Freq / as.vector(e), NA)) }))
  o$excess <- log2(pmax(o$relative, 0.25)); o$group <- factor(o$group, levels = groups); an <- function(f) f(breaks = c(-pi / 2, 0, pi / 2), labels = c("−π/2", "0", "π/2"), expand = c(0, 0))
  list(d = o, p = ggplot(o, aes(target, heading, fill = excess)) + geom_tile(width = 2 * pi / K, height = 2 * pi / K) + geom_abline(slope = 1, intercept = 0, linewidth = CB$line$hair, colour = CB$ink, linetype = "22") + facet_wrap(~group, nrow = if (length(groups) > 3) 2 else 1) + scale_fill_gradient2(low = TH$colours$gold, mid = "#F4F4F4", high = TH$colours$blue, limits = c(-1.5, 1.5), oob = scales::squish, na.value = "white", breaks = c(-1, 0, 1), labels = c("half", "equal", "double"), name = "Steps relative to chance", guide = bar(24)) + an(scale_x_continuous) + an(scale_y_continuous) + coord_equal() + labs(title = "Heading against the lesion's direction", x = "Direction of the lesion (rad)", y = "Heading of the step (rad)") + base + keytitle) })
rain("N11", "N11_information_per_step", "n11.predictive_information", "soma", "Information of one step on the next", "Predictive information (bits)")
draw("N11", "N11_commitment_fit", 100, 70, function() { m <- wide("n6.commitment_time", "lesion"); F <- tb("models", "fit_groups.csv"); if (!nrow(m) || !nrow(F)) return(NULL); m <- m[m$epoch == "post" & m$commitment_time > 0, ]; f <- F[grepl("^n11[.](decision|non)", F$metric) & !is.na(F$value), ]; if (!nrow(f)) return(NULL)
  o <- do.call(rbind, lapply(split(f, f$group), function(z) { v <- function(k) z$value[z$metric == paste0("n11.", k)]; mu <- v("decision_bound") / v("decision_drift_rate"); la <- v("decision_bound")^2; x <- seq(0.05, max(m$commitment_time), length.out = 240) - v("non_decision_time"); x <- pmax(x, 1e-6)
    data.frame(group = z$group[1], time = x + v("non_decision_time"), share = pnorm(sqrt(la / x) * (x / mu - 1)) + exp(2 * la / mu + pnorm(-sqrt(la / x) * (x / mu + 1), log.p = TRUE))) }))
  e <- do.call(rbind, lapply(split(m, m$group), function(z) { x <- sort(z$commitment_time); data.frame(group = z$group[1], time = x, share = seq_along(x) / length(x)) })); s <- rbind(cbind(e, what = "observed"), cbind(o, what = "fitted"))
  list(d = s, p = ggplot() + geom_step(data = e, aes(time, share, colour = group), linewidth = 0.4) + geom_line(data = o, aes(time, share, colour = group), linewidth = 0.7, linetype = "42") + gcols(FALSE) + labs(title = "Commitment times and drift-diffusion fit", x = sprintf("Commitment time (%s)", TU), y = "Cumulative share (dashed: fit)") + base) })
# ================================================================== N12, N13
draw("N12", "N12_event_response", 110, 68, function() { if (is.na(event_frame)) return(NULL); b <- stats::aggregate(planar_speed ~ track_id, steps[steps$epoch == "baseline", ], mean); if (!nrow(b)) return(NULL); names(b)[2] <- "before"; d <- merge(steps, b); d$rel <- d$planar_speed - d$before; q <- by_time(d, "rel"); if (is.null(q)) return(NULL)
  list(d = q, p = ggplot(q, aes(t, median, colour = group, fill = group, group = paste(group, epoch))) + dash(yintercept = 0) + evline + geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.65) + gcols() + labs(title = "Speed change around the event", x = TL, y = sprintf("Speed minus own pre-event mean (%s)", RATE)) + base) })
draw("N12", "N12_latency_gain_distance", 140, 70, function() { m <- M[M$metric %in% c("n12.response_latency", "n12.response_gain") & !is.na(M$value), ]; if (!nrow(m) || !nrow(r0)) return(NULL); d <- merge(m[, c("track_id", "group", "metric", "value")], r0[, c("track_id", "range0")]); d$what <- factor(ifelse(d$metric == "n12.response_gain", "Speed gain", sprintf("Latency (%s)", TU)), levels = c(sprintf("Latency (%s)", TU), "Speed gain"))
  list(d = d, p = scatter(d, "range0", "value", "Latency and gain against distance", sprintf("Range to the lesion at the event (%s)", LU), NULL) + facet_wrap(~what, nrow = 1, scales = "free_y")) })
draw("N12", "N12_counterfactual", 84, 78, function() { F <- tb("models", "fit_tracks.csv"); f <- F[F$metric == "n12.counterfactual_effect.final_approach" & !is.na(F$value), ]; if (!nrow(f) || !nrow(r1)) return(NULL); d <- merge(f[, c("track_id", "group", "value")], r1); d$forecast <- d$range1 + d$value; R <- range(c(d$forecast, d$range1))
  list(d = d, p = scatter(d, "forecast", "range1", "Observed against counterfactual distance", sprintf("Final range if nothing had happened (%s)", LU), sprintf("Final range observed (%s)", LU)) + geom_abline(slope = 1, intercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") + coord_equal(xlim = R, ylim = R) + note(R[2], R[1], "closer than forecast", 1)) })
draw("N13", "N13_variance_partition", 110, 66, function() { d <- tb("models", "ensemble_metrics.csv"); d <- d[grepl("^n13.variance_partition", d$metric) & !is.na(d$value), ]; if (!nrow(d)) return(NULL); lv <- c("subject", "unit", "track", "step"); d$scale <- factor(sub(".*[.]", "", d$metric), levels = rev(lv)); d$epoch <- EP(d$epoch); d$group <- factor(d$group, levels = rev(groups))
  list(d = d[, c("group", "epoch", "scale", "value", "n")], p = ggplot(d, aes(value, group, fill = scale)) + geom_col(width = 0.68, colour = "white", linewidth = 0.3) + facet_wrap(~epoch, ncol = 1) + scale_fill_manual(values = c(subject = TH$colours$navy, unit = TH$colours$blue, track = TH$colours$gold, step = "#D9D9D9"), breaks = lv, labels = c("animals", "cells", "tracks", "steps")) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + labs(title = "Where the variance of speed sits", x = "Share of the variance of speed between", y = NULL) + base + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 8, 4, 4))) })
draw("N13", "N13_fingerprint_embedding", 130, 72, function() { d <- tb("models", "fingerprints.csv"); d <- d[!is.na(d$pc1), ]; if (!nrow(d)) return(NULL); d$epoch <- EP(d$epoch)
  list(d = d, p = scatter(d, "pc1", "pc2", "Kinematic fingerprints of the tracks", "First principal component", "Second principal component") + dash(yintercept = 0) + vdash(xintercept = 0) + facet_wrap(~epoch, nrow = 1)) })
# ================================================================== N14, N15, N16
draw("N14", "N14_design_map", 170, 66, function() { d <- tb("quality", "recovery_curves.csv"); if (!nrow(d)) return(NULL); d$recovered <- as.logical(d$recovered); o <- stats::aggregate(recovered ~ frame_interval + n_frames + sigma, d, mean); o$metrics <- length(unique(paste(d$model, d$metric))); o$panel <- factor(sprintf("error %g %s", o$sigma, LU), levels = sprintf("error %g %s", sort(unique(o$sigma)), LU))
  list(d = o, p = ggplot(o, aes(factor(frame_interval), factor(n_frames), fill = recovered)) + geom_tile(colour = "white", linewidth = 0.8) + facet_wrap(~panel, nrow = 1) + scale_fill_gradient(low = "#F4F4F4", high = TH$colours$navy, limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Share of metrics recovered", guide = bar()) + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(title = "Designs that recover the metrics", x = sprintf("Frame interval (%s)", TU), y = "Frames per track") + base + keytitle + theme(axis.line = element_blank(), axis.ticks = element_blank())) })
cells <- function(d) { d$cell <- factor(paste(d$epoch, d$reference, sep = ", "), levels = c("baseline, soma", "post, soma", "post, lesion", "all, soma", "all, lesion")); droplevels(d[!is.na(d$cell), ]) }
draw("N15", "N15_records", 160, 74, function() { a <- M[M$metric == "n15.record_count" & !is.na(M$value), ]; b <- M[M$metric == "n15.record_count.expected_continuous" & !is.na(M$value), ]; if (!nrow(a) || !nrow(b)) return(NULL)
  k <- c("track_id", "group", "epoch", "reference"); d <- cells(merge(a[, c(k, "value")], b[, c(k, "value")], by = k, suffixes = c("", "_expected"))); list(d = d, p = scatter(d, "value_expected", "value", "Records of the range against chance", "Records expected of a symmetric walk", "Records observed") + geom_abline(slope = 1, intercept = 0, linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22") + facet_wrap(~cell, nrow = 1)) })
draw("N15", "N15_occupation", 160, 72, function() { d <- M[M$metric == "n15.arcsine_occupation" & !is.na(M$value), ]; if (!nrow(d)) return(NULL); d <- cells(d)
  list(d = d[, c("track_id", "group", "epoch", "reference", "value")], p = ggplot(d, aes(value, colour = group)) + stat_function(fun = function(x) 2 / pi * asin(sqrt(pmin(pmax(x, 0), 1))), linewidth = CB$line$hair, colour = TH$colours$muted, linetype = "22", n = 401) + stat_ecdf(linewidth = 0.6, pad = FALSE) + gcols(FALSE) + facet_wrap(~cell, nrow = 1) + scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(title = "Time spent beyond the starting range", x = "Share of time beyond the start", y = "Cumulative share of tracks (dashed: arcsine law)") + base) })
draw("N16", "N16_momentum_winding", 130, 72, function() { d <- wide(c("n16.winding_number", "n16.angular_momentum"), "soma"); if (!nrow(d)) return(NULL)
  list(d = d, p = scatter(d, "winding_number", "angular_momentum", "Angular momentum against winding", "Winding around the soma (turns)", sprintf("Mean angular momentum (%s²/%s)", LU, TU)) + dash(yintercept = 0) + vdash(xintercept = 0) + facet_wrap(~epoch, nrow = 1)) })
rain("N16", "N16_handedness", "n16.handedness_index", "soma", "Handedness around the soma", "Handedness index (−1 to 1)")
# ================================================================== N17, N18
draw("N17", "N17_speed_length", 130, 74, function() { d <- SR[SR$reference == "soma" & SR$radial_class != "zero" & SR$range0 > 0, ]; E <- tb("models", "speed_length_tracks.csv"); if (nrow(d) < 100 || !nrow(E)) return(NULL); q <- unique(quantile(d$range0, seq(0, 1, 0.1), names = FALSE)); d$b <- cut(d$range0, q, include.lowest = TRUE, labels = FALSE); d$speed <- abs(d$range_rate)
  o <- do.call(rbind, lapply(split(d, list(d$epoch, d$radial_class, d$b), drop = TRUE), function(z) if (nrow(z) >= 20) data.frame(epoch = z$epoch[1], direction = z$radial_class[1], range = exp(mean(log(z$range0))), speed = mean(z$speed), n_steps = nrow(z))))
  if (is.null(o)) return(NULL)
  l <- do.call(rbind, lapply(split(o, list(o$epoch, o$direction), drop = TRUE), function(z) { e <- E$value[E$epoch == z$epoch[1] & E$metric == paste0("n17.speed_length_law.b_", if (z$direction[1] == "outward") "out" else "in")]; b <- median(e, na.rm = TRUE); x <- range(z$range); c0 <- mean(log(z$speed)) - b * mean(log(z$range)); data.frame(epoch = z$epoch[1], direction = z$direction[1], range = seq(x[1], x[2], length.out = 60), exponent = b, c0 = c0) })); l$speed <- exp(l$c0 + l$exponent * log(l$range))
  o$epoch <- EP(o$epoch); l$epoch <- factor(l$epoch, levels = levels(o$epoch)); y <- range(o$speed) * c(0.7, 1.4); panel_source("N17", "N17_speed_length", "A_exponents", unique(l[, c("epoch", "direction", "exponent")]))
  list(d = o, p = ggplot(o, aes(range, speed, colour = direction)) + geom_line(data = l, linewidth = 0.5, linetype = "42") + geom_point(size = 1.3) + scale_colour_manual(values = RC[c("outward", "inward")], labels = RL[c("outward", "inward")], breaks = c("outward", "inward")) + facet_wrap(~epoch, nrow = 1) + scale_x_log10() + scale_y_log10() + coord_cartesian(ylim = y) +
    labs(title = "Speed against length", x = sprintf("Range to the soma (%s, logarithmic scale)", LU), y = sprintf("Radial speed (%s; dashed: within a track)", RATE)) + base) })
draw("N17", "N17_length_limits", 110, 72, function() { r <- SR$range0[SR$reference == "soma"]; if (!length(r)) return(NULL); q <- quantile(r, c(0.05, 0.5, 0.95), names = FALSE); N <- 1:60; Lp <- KC$persistence_length_um; kt <- KC$kT_pN_nm * 1e-3
  o <- do.call(rbind, lapply(c(8, KC$tube_force_pN), function(F) do.call(rbind, lapply(c("loosely linked", "tightly linked"), function(b) data.frame(filaments = N, force_pN = F, bundle = b, length = pi / 2 * sqrt(kt * Lp * (if (b == "loosely linked") N else 0.5 * N^2) / F))))))
  o$force <- factor(sprintf("%g pN", o$force_pN), levels = unique(sprintf("%g pN", o$force_pN))); panel_source("N17", "N17_length_limits", "A_observed", data.frame(quantile = c(0.05, 0.5, 0.95), range = q)); f <- if (LU == "µm") 1 else NA; if (is.na(f)) return(NULL)
  list(d = o, p = ggplot(o, aes(filaments, length, colour = bundle, linetype = force)) + annotate("rect", xmin = 1, xmax = 60, ymin = q[1], ymax = q[3], fill = TH$colours$navy_tint, alpha = 0.7) + annotate("segment", x = 1, xend = 60, y = q[2], yend = q[2], colour = TH$colours$navy, linewidth = 0.4) + geom_line(linewidth = 0.65) +
    scale_colour_manual(values = c("loosely linked" = TH$colours$gold, "tightly linked" = CB$ink)) + scale_x_log10(expand = c(0, 0)) + scale_y_log10() + note(1.15, q[2], "ranges observed") + labs(title = "Buckling limit against observed lengths", x = "Filaments in the bundle (logarithmic scale)", y = sprintf("Length (%s, logarithmic scale)", LU)) + base + theme(plot.margin = margin(4, 8, 4, 4))) })
draw("N18", "N18_coverage_path", 120, 68, function() { d <- wide(c("n2.path_length", "n18.search_efficiency")); if (!nrow(d)) return(NULL); d$visited <- d$search_efficiency * d$path_length
  list(d = d, p = scatter(d, "path_length", "visited", "Area visited against path length", sprintf("Path length (%s)", LU), sprintf("Area visited (%s²)", LU)) + facet_wrap(~epoch, nrow = 1)) })
rain("N18", "N18_revisit_rate", "n18.revisit_rate", "", "Revisit rate per track", "Share of steps on visited ground")
# ================================================================== N19, N20
SC <- tb("models", "system_curves.csv"); SG <- tb("models", "system_groups.csv")
draw("N19", "N19_transfer_function", 100, 70, function() { d <- SC[SC$metric == "n19.transfer_function.magnitude" & !is.na(SC$value), ]; if (!nrow(d)) return(NULL); d$ci90_low <- pmax(d$ci90_low, min(d$value[d$value > 0]) / 10)
  list(d = d[, c("group", "x", "value", "ci90_low", "ci90_high", "n")], p = ggplot(d, aes(x, value, colour = group, fill = group)) + geom_ribbon(aes(ymin = ci90_low, ymax = ci90_high), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.6) + gcols() + scale_x_log10() + scale_y_log10() +
    labs(title = "Transfer function of the approach", x = sprintf("Frequency (1/%s, logarithmic scale)", TU), y = sprintf("Magnitude (%s, logarithmic scale)", RATE)) + base) })
draw("N19", "N19_step_response", 110, 70, function() { d <- SR[SR$reference == "lesion" & SR$epoch == "post", ]; if (!nrow(d) || is.na(event_frame)) return(NULL); d$approach <- -d$range_rate; d$t <- (floor((d$frame0 - event_frame) / 5) + 0.5) * 5 * dt; a <- stats::aggregate(approach ~ track_id + group + t, d, mean)
  o <- do.call(rbind, lapply(split(a, list(a$group, a$t), drop = TRUE), function(z) if (nrow(z) >= 5) { s <- sd(z$approach) / sqrt(nrow(z)); data.frame(group = z$group[1], t = z$t[1], n_tracks = nrow(z), mean = mean(z$approach), ci90_low = mean(z$approach) - Z * s, ci90_high = mean(z$approach) + Z * s) })); if (is.null(o)) return(NULL)
  g <- if (nrow(SG)) SG[SG$metric == "n19.control_gain.signed" & !is.na(SG$value), c("group", "value")] else data.frame(); if (nrow(g)) panel_source("N19", "N19_step_response", "A_gain", g)
  list(d = o, p = ggplot(o, aes(t, mean, colour = group, fill = group)) + dash(yintercept = 0) + geom_ribbon(aes(ymin = ci90_low, ymax = ci90_high), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.65) + (if (nrow(g)) geom_hline(data = g, aes(yintercept = value, colour = group), linewidth = 0.4, linetype = "42")) + gcols() +
    labs(title = "Approach after the step at the event", x = TL, y = sprintf(if (nrow(g)) "Approach speed (%s; dashed: fitted steady gain)" else "Approach speed (%s)", RATE)) + base) })
draw("N19", "N19_state_estimate", 120, 70, function() { F <- tb("models", "fit_steps.csv"); if (!nrow(F)) return(NULL); F <- F[F$quantity == "smoothed_state" & !is.na(F$x), ]; if (!nrow(F)) return(NULL); n <- table(paste(F$track_id, F$epoch, sep = "\r")); k <- strsplit(names(n)[which.max(n)], "\r")[[1]]; d <- F[F$track_id == k[1] & F$epoch == k[2], ]; d <- merge(d, obs[, c("track_id", "frame", "x")], by = c("track_id", "frame"), suffixes = c("", "_mark")); d <- d[order(d$frame), ]; d <- d[seq_len(min(60, nrow(d))), ]; d$t <- d$frame * dt
  list(d = d[, c("track_id", "epoch", "frame", "x_mark", "x", "sd")], p = ggplot(d, aes(t)) + geom_ribbon(aes(ymin = x - Z * sd, ymax = x + Z * sd), fill = TH$colours$blue_tint, alpha = 0.8) + geom_line(aes(y = x, colour = "smoothed state"), linewidth = 0.55) + geom_point(aes(y = x_mark, colour = "marks"), size = 0.9, shape = 16) +
    scale_colour_manual(values = c(marks = CB$ink, "smoothed state" = TH$colours$blue)) + labs(title = "State estimate against the marks", x = sprintf("Time (%s)", TU), y = sprintf("x of one tip (%s)", LU)) + base) })
draw("N20", "N20_phase_position", 130, 74, function() { a <- wide("n20.persistence_number"); b <- M[M$metric == "n20.peclet_number" & M$reference == "soma" & !is.na(M$value), c("track_id", "epoch", "value")]; if (!nrow(a) || !nrow(b)) return(NULL); names(b)[3] <- "peclet"; d <- merge(a, b); d <- d[d$persistence_number > 0 & d$peclet > 0, ]; if (!nrow(d)) return(NULL); d$epoch <- EP(as.character(d$epoch)); lo <- 1e-2
  d$drawn_persistence <- pmax(d$persistence_number, lo); f <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  list(d = d, p = scatter(d, "peclet", "drawn_persistence", "Position in the phase diagram", "Péclet number (logarithmic scale; right of one: directed)", "Persistence number (logarithmic scale)") + vdash(xintercept = 1) + dash(yintercept = 1) + scale_x_log10(labels = f) + scale_y_log10(labels = f) + facet_wrap(~epoch, nrow = 1)) })
draw("N20", "N20_scaling_collapse", 100, 74, function() { d <- CS[CS$curve == "n5.msd" & CS$n_tracks >= 5 & CS$mean > 0, ]; if (!nrow(d)) return(NULL); s <- function(m) { z <- S[S$metric == m & S$reference == "", c("group", "epoch", "mean")]; names(z)[3] <- m; z }; k <- merge(s("n3.mean_speed"), s("n5.persistence_time")); d <- merge(d, k); d <- d[which(d$n5.persistence_time > 0 & d$n3.mean_speed > 0), ]; if (!nrow(d)) return(NULL)
  d$x <- d$lag_time / d$n5.persistence_time; d$y <- d$mean / (d$n3.mean_speed * d$n5.persistence_time)^2; d <- grid_dots(d)
  list(d = d[, c("group", "epoch", "lag_time", "mean", "x", "y")], p = ggplot(d, aes(x, y, colour = cell)) + geom_line(linewidth = 0.65) + geom_point(size = 0.7) + key4(d) + scale_x_log10() + scale_y_log10() + labs(title = "Displacement rescaled by speed and persistence", x = "Lag / persistence time (logarithmic scale)", y = "Rescaled squared displacement") + base) })
finish()
