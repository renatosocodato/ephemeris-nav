# Rung 4, the response to the event: port of python/ephemeris_nav/signalling.py (same tables in, same rows out; conformance).
NAV_SIG_HALF <- 0.5; NAV_SIG_A_MIN <- 5; NAV_SIG_WINDOW <- 10; NAV_SIG_D_NEAR <- 15
nav_sig_per_track <- function(SR, dt, d_near = NAV_SIG_D_NEAR) {
  z <- SR[SR$reference == "lesion" & SR$epoch == "post", ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]
  rows <- list()
  for (tid in unique(z$track_id)) {
    g <- z[z$track_id == tid, ]
    f <- c(g$frame0, g$frame0[nrow(g)] + 1); d <- c(g$range0, g$range1[nrow(g)])
    if (length(d) < 5) next
    t <- (f - f[1]) * dt; A <- d[1] - d; amax <- max(A)
    onset <- if (amax >= NAV_SIG_A_MIN) t[which(A >= NAV_SIG_HALF * amax)[1]] else NaN
    rise <- if (amax >= NAV_SIG_A_MIN) t[which(A >= 0.9 * amax)[1]] - t[which(A >= 0.1 * amax)[1]] else NaN
    near <- which(d <= d_near); cut <- if (length(near)) near[1] else length(d)
    Af <- A[1:cut]; tf <- t[1:cut]; w <- as.integer(round(NAV_SIG_WINDOW / dt))
    rate <- if (length(Af) > w) vapply(seq_len(length(Af) - w), function(i) (Af[i + w] - Af[i]) / (tf[i + w] - tf[i]), 0) else numeric(0)
    ai <- if (length(rate) >= 2 && max(rate) > 0) 1 - rate[length(rate)] / max(rate) else NaN
    rows[[length(rows) + 1L]] <- data.frame(track_id = tid, r0 = d[1], max_approach = amax, onset = onset, rise_time = rise, adaptation_index = ai, responsive = amax >= NAV_SIG_A_MIN,
                                            reached_near_field = length(near) > 0, stringsAsFactors = FALSE)
  }
  if (length(rows)) do.call(rbind, rows) else data.frame()
}
nav_sig_fit <- function(xx, yy) {
  xc <- xx - mean(xx); s <- sum(xc * xc); b <- if (s > 0) sum(xc * (yy - mean(yy))) / s else NaN
  c(b, mean(yy) - b * mean(xx))
}
nav_sig_diffusivity <- function(T_, stream = 3L) {
  z <- T_[T_$responsive & !is.na(T_$onset), ]
  if (nrow(z) < 5) return(list(n = nrow(z), D_cue = NaN, ci90 = c(NaN, NaN), delay = NaN, gamma = NaN))
  x <- z$r0^2; y <- z$onset; ba <- nav_sig_fit(x, y)
  gm <- nav_sig_fit(log(z$r0), log(pmax(y, 1e-9)))[1]
  B <- nav_boot_indices(nrow(z), stream)
  Db <- apply(B, 1, function(ix) { bb <- nav_sig_fit(x[ix], y[ix])[1]; if (!is.na(bb) && bb > 0) 1 / (6 * bb) else NaN })
  Db <- sort(Db[is.finite(Db)])
  list(n = nrow(z), D_cue = if (!is.na(ba[1]) && ba[1] > 0) 1 / (6 * ba[1]) else NaN,
       ci90 = if (length(Db)) c(nav_qtl(Db, 0.05), nav_qtl(Db, 0.95)) else c(NaN, NaN), delay = ba[2], gamma = gm)
}
nav_signalling <- function(ds, res) {
  SR <- res$steps_reference; empty <- data.frame()
  out0 <- list(signalling_tracks = empty, signalling_groups = empty, signalling_long = empty)
  if (!nrow(SR) || !any(SR$reference == "lesion" & SR$epoch == "post")) return(out0)
  dt <- as.numeric(ds$acq$frame_interval); kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  dn <- if (!is.null(ds$acq$response_near_radius)) as.numeric(ds$acq$response_near_radius) else NAV_SIG_D_NEAR
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  tips <- ds$tracks[ds$tracks$role == "tip", c("track_id", "subject_id", "unit_id")]
  tips$group <- as.character(ds$subjects[[gcol]][match(tips$subject_id, ds$subjects$subject_id)])
  T_ <- nav_sig_per_track(SR, dt, dn)
  if (!nrow(T_)) return(out0)
  T_ <- T_[T_$track_id %in% tips$track_id, ]; m <- match(T_$track_id, tips$track_id)   # keep the order of the tracks (as Python's merge does)
  T_$subject_id <- tips$subject_id[m]; T_$unit_id <- tips$unit_id[m]; T_$group <- tips$group[m]; T_$data_kind <- kind
  G <- list()
  for (g in sort(unique(T_$group), method = "radix")) {
    z <- T_[T_$group == g, ]; r <- nav_sig_diffusivity(z)
    G[[length(G) + 1L]] <- data.frame(group = g, epoch = "post", reference = "lesion", n_responsive = r$n, n_tips = nrow(z), D_cue = r$D_cue,
      D_cue_ci90_low = r$ci90[1], D_cue_ci90_high = r$ci90[2], delay = r$delay, onset_distance_exponent = r$gamma,
      median_adaptation_index = if (all(is.na(z$adaptation_index))) NaN else stats::median(z$adaptation_index, na.rm = TRUE), data_kind = kind,
      causal_use = "effective cue diffusivity, conditional on onset tracking the arrival of a cue from a point source", stringsAsFactors = FALSE)
  }
  did <- if (is.null(ds$acq$dataset_id)) "" else ds$acq$dataset_id
  L <- do.call(rbind, lapply(seq_len(nrow(T_)), function(i) data.frame(dataset_id = did, subject_id = T_$subject_id[i], unit_id = T_$unit_id[i], track_id = T_$track_id[i],
    epoch = "post", reference = "lesion", metric = c("n12.onset_half_approach", "n12.rise_time", "n12.adaptation_index", "n12.max_approach"),
    value = c(T_$onset[i], T_$rise_time[i], T_$adaptation_index[i], T_$max_approach[i]), unit = c(ds$acq$time_unit, ds$acq$time_unit, "1", ds$acq$length_unit), n_steps = 0L, data_kind = kind, stringsAsFactors = FALSE)))
  list(signalling_tracks = T_, signalling_groups = do.call(rbind, G), signalling_long = L)
}
