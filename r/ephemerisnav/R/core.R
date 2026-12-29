# NAVIGATOR-Ephemeris, R implementation. Written from spec/metrics.yaml; standard mode.
# Canonical tables in; step tables and track metrics out. Base R only (jsonlite for the sidecar).

# A CSV file in UTF-8, with or without a byte-order mark, whatever the locale; the names of the columns as they are written.
nav_csv <- function(p, ...) {
  d <- utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8", ...)
  names(d) <- sub("^(\ufeff|\u00ef\u00bb\u00bf|\"+)+", "", names(d)); names(d) <- sub("\"$", "", names(d)); d
}
# The same bytes in every locale: text quoted, in UTF-8, lines ended by a line feed; numbers as they are, missing ones empty.
nav_csv_write <- function(d, path) {
  q <- function(v) paste0("\"", gsub("\"", "\"\"", enc2utf8(as.character(v)), fixed = TRUE), "\"")
  cols <- lapply(d, function(v) { z <- if (is.character(v) || is.factor(v)) q(v) else if (is.double(v)) trimws(formatC(v, digits = 17, format = "g")) else as.character(v); z[is.na(v)] <- ""; z })
  con <- file(path, "wb"); on.exit(close(con)); writeLines(c(paste(q(names(d)), collapse = ","), if (nrow(d)) do.call(paste, c(unname(cols), sep = ","))), con, sep = "\n", useBytes = TRUE)
}

# The order of text is that of its bytes, whatever the language of the machine: the same rows in the same order everywhere.
nav_collate <- function() { old <- Sys.getlocale("LC_COLLATE"); suppressWarnings(Sys.setlocale("LC_COLLATE", "C")); old }

nav_order <- function(...) if (is.null(..1)) integer(0) else order(..., method = "radix")      # by the bytes of the text, in every locale
nav_sort <- function(x) if (is.null(x)) character(0) else sort(x, method = "radix")
NAV_NEEDED <- list(observations = c("subject_id", "unit_id", "track_id", "role", "frame", "x", "y"), tracks = c("track_id", "unit_id", "subject_id", "role", "scope"), subjects = "subject_id",
                   events = c("scope", "scope_id", "frame", "reference_track_id", "boundary_policy"))
# What would give a wrong number without a word stops here, with the same message in Python, R and Julia. `ephemeris-nav validate` says much more.
nav_stop <- function(tb, acq) {
  no <- function(cond, ...) if (isTRUE(cond)) stop(sprintf(...), call. = FALSE)
  for (k in c("frame_interval", "time_unit", "length_unit", "n_dim", "axis_orientation")) no(is.null(acq[[k]]), "acquisition.json lacks %s: nothing is guessed", k)
  dt <- acq$frame_interval; no(!is.numeric(dt) || length(dt) != 1 || !is.finite(dt) || dt <= 0, "acquisition.json: frame_interval must be a positive number")
  no(!identical(acq$time_unit, "min"), "acquisition.json: time_unit must be min")
  no(!identical(acq$length_unit, "um"), "acquisition.json: length_unit must be um")
  for (t in names(NAV_NEEDED)) for (k in NAV_NEEDED[[t]]) no(!is.null(tb[[t]]) && ncol(tb[[t]]) > 0 && !k %in% names(tb[[t]]), "%s.csv lacks the column %s", t, k)
  o <- tb$observations; tr <- tb$tracks; s <- tb$subjects$subject_id
  no(!nrow(o), "observations.csv has no rows")
  for (t in c("observations", "events")) no(!is.null(tb[[t]]) && nrow(tb[[t]]) > 0 && !all(grepl("^-?[0-9]+$", tb[[t]]$frame)), "%s.csv: a frame is not an integer", t)
  nd <- acq$n_dim; no(!is.numeric(nd) || length(nd) != 1 || !nd %in% c(2, 3), "acquisition.json: n_dim must be 2 or 3")
  no(nd == 3 && !"z" %in% names(o), "observations.csv lacks the column z, and n_dim is 3")
  no(nd == 2 && "z" %in% names(o) && any(!is.na(o$z) & o$z != ""), "observations.csv holds z and n_dim is 2: declare n_dim 3, or leave z out")
  for (k in c("x", "y", "z")[seq_len(nd)]) no(!all(is.finite(suppressWarnings(as.numeric(o[[k]])))), "observations.csv: a value of %s is not a finite number", k)
  no(any(duplicated(o[, c("track_id", "frame")])), "duplicate key (track_id, frame) in observations")
  no(any(duplicated(tr$track_id)), "duplicate track_id in tracks")
  no(any(duplicated(s)), "duplicate subject_id in subjects")
  no(!all(o$track_id %in% tr$track_id), "a track_id of observations is absent from tracks")
  no(!all(o$subject_id %in% s) || !all(tr$subject_id %in% s), "a subject_id is absent from subjects")
}

nav_read <- function(path) {
  if (!dir.exists(path)) stop("no such directory: ", path)
  rd <- function(f) nav_csv(file.path(path, f), na.strings = character(0), colClasses = "character")
  obs <- rd("observations.csv")
  tracks <- rd("tracks.csv"); subjects <- rd("subjects.csv")
  ev <- if (file.exists(file.path(path, "events.csv"))) rd("events.csv") else data.frame()
  acq <- jsonlite::fromJSON(file.path(path, "acquisition.json"))
  nav_stop(list(observations = obs, tracks = tracks, subjects = subjects, events = ev), acq)
  obs$x <- as.numeric(obs$x); obs$y <- as.numeric(obs$y); obs$frame <- as.integer(obs$frame); if (acq$n_dim == 3) obs$z <- as.numeric(obs$z)
  if (nrow(ev)) ev$frame <- as.integer(ev$frame)
  list(obs = obs, tracks = tracks, subjects = subjects, events = ev, acq = acq)
}

NAV_HELD_MARGIN <- 0.1   # a reference whose steps are zero this much more often than chance explains was not marked anew in every frame
nav_chance_unmoved <- function(rms, q) {   # share of zero steps expected of a point marked anew in every frame and rounded to a lattice q
  if (!isTRUE(rms > 0) || !isTRUE(q > 0)) return(NaN)
  v <- 0.5 * (rms / q)^2
  p <- if (v < 0.28) 1 - v else { s <- sqrt(v - 1 / 6); 2 * stats::pnorm(1 / s) - 1 - s * sqrt(2 / pi) * (1 - exp(-0.5 / (s * s))) }
  p * p
}

nav_on_lattice <- function(v, q) if (!isTRUE(is.finite(q) && q > 0) || !length(v)) FALSE else { w <- v / q; mean(abs(w - round(w)) < 1e-6) >= 0.99 }
# The lattice of one recording: its own smallest increment when its coordinates sit on it, else that of the data set on the same condition, else 0.
nav_recording_lattice <- function(v, own, whole) {
  if (nav_on_lattice(v, own)) return(if (abs(own - whole) <= 1e-6 * whole) whole else own)
  if (nav_on_lattice(v, whole)) whole else 0
}
nav_recording_lattices <- function(Q) { m <- Q[Q$quantity == "n0.recording_lattice", ]; stats::setNames(m$value, m$reference) }

nav_wrap <- function(a) { w <- atan2(sin(a), cos(a)); if (isTRUE(abs(abs(w) - pi) < 1e-9)) pi else w }   # a reversal has no sign: report +pi

nav_sign_p <- function(k, n) {
  if (n == 0) return(NaN)
  pmf <- choose(n, 0:n) * 0.5^n
  min(1, sum(pmf[pmf <= pmf[k + 1] * (1 + 1e-7)]))
}

nav_epochs <- function(ds, subject_id) {
  lo <- min(ds$obs$frame); hi <- max(ds$obs$frame); ev <- ds$events
  if (nrow(ev)) {
    hit <- ev[(ev$scope == "subject" & ev$scope_id == subject_id) | ev$scope == "dataset", , drop = FALSE]
    if (nrow(hit)) { e <- hit$frame[1]; return(list(list("baseline", lo, e - 1L), list("post", e, hi))) }
  }
  list(list("all", lo, hi))
}

NAV_EPS_ZERO <- 1e-9   # numerical zero of a range rate, in data units: exact floating equality is not portable

nav_compute <- function(ds, eps = NAV_EPS_ZERO, summaries = TRUE) {
  obs <- ds$obs; tracks <- ds$tracks; dt <- as.numeric(ds$acq$frame_interval)
  L <- ds$acq$length_unit; Tm <- ds$acq$time_unit; LT <- paste0(L, "/", Tm)
  nd <- nav_ndim(ds$acq); d3 <- nd == 3L; AX <- nav_axes(ds$acq); IS <- "not_defined_in_space"; hand <- if (d3) nav_handedness(ds$acq) else 1; into <- if (identical(ds$acq$z_orientation, "out_of_sample")) -1 else 1      # in the plane z is 0 throughout
  dsid <- if (is.null(ds$acq$dataset_id)) "" else ds$acq$dataset_id
  pos <- split(obs, obs$track_id); pos <- lapply(pos, function(g) g[order(g$frame), , drop = FALSE])
  refs <- tracks[startsWith(tracks$role, "reference:"), , drop = FALSE]
  steps <- list(); sref <- list(); met <- list(); store <- list(); curves <- list(); dl <- list(); nshare <- list()
  dadd <- function(subject, epoch, ref, name, bins, kind) if (length(bins))
    dl[[length(dl) + 1L]] <<- data.frame(subject_id = subject, epoch = epoch, reference = ref, distribution = name, bin = as.integer(bins), data_kind = kind, stringsAsFactors = FALSE)
  abin <- function(a) pmin(23, floor((a + pi + 1e-9) / NAV_BIN_A))
  add <- function(tid, row, epoch, ref, metric, value, unit, n, reason = "") {
    v <- if (is.null(value) || length(value) == 0) NaN else as.numeric(value)
    if (is.nan(v) && !nzchar(reason)) reason <- "too_few_steps"
    met[[length(met) + 1L]] <<- data.frame(dataset_id = dsid, subject_id = row$subject_id, unit_id = row$unit_id, track_id = tid, epoch = epoch,
      reference = ref, metric = metric, value = v, unit = unit, n_steps = as.integer(n), noise_floor = NaN, recoverable = "unknown",
      na_reason = if (is.nan(v)) reason else "", mode = "standard", data_kind = row$data_kind, stringsAsFactors = FALSE)
  }
  add2 <- function(tid, row, epoch, ref, metric, value, unit, n, need = 1) {
    if (d3 && metric %in% NAV_PLANE_ONLY) return(add(tid, row, epoch, ref, metric, NaN, unit, n, IS))
    v <- if (is.null(value) || length(value) == 0 || is.na(value)) NaN else as.numeric(value)
    add(tid, row, epoch, ref, metric, v, unit, n, if (!is.nan(v)) "" else if (n < need) "too_few_steps" else "not_defined_for_epoch")
  }
  tips <- tracks[tracks$role == "tip", , drop = FALSE]; tips <- tips[nav_order(tips$track_id), , drop = FALSE]
  for (ti in seq_len(nrow(tips))) {
    tr <- tips[ti, ]; tid <- tr$track_id
    g <- pos[[tid]]; if (is.null(g)) next
    row <- list(subject_id = tr$subject_id, unit_id = tr$unit_id, data_kind = g$data_kind[1])
    mine <- refs[(refs$scope == "unit" & refs$unit_id == tr$unit_id) | (refs$scope == "subject" & refs$subject_id == tr$subject_id) | refs$scope == "dataset", , drop = FALSE]
    mine <- mine[nav_order(mine$track_id), , drop = FALSE]
    for (ep in nav_epochs(ds, tr$subject_id)) {
      epoch <- ep[[1]]; f_lo <- ep[[2]]; f_hi <- ep[[3]]
      e <- g[g$frame >= f_lo & g$frame <= f_hi, , drop = FALSE]
      n_obs <- nrow(e); if (n_obs == 0) next
      fr <- e$frame; x <- e$x; y <- e$y; zc <- if (d3) e$z else numeric(n_obs)
      consec <- if (n_obs > 1) which(diff(fr) == 1L) else integer(0)
      ns <- length(consec)
      dx <- x[consec + 1L] - x[consec]; dy <- y[consec + 1L] - y[consec]; dz <- zc[consec + 1L] - zc[consec]; U <- cbind(dx, dy, dz, deparse.level = 0)
      ln <- sqrt(dx^2 + dy^2 + dz^2); sp <- ln / dt
      hd <- ifelse(ln > 0, atan2(dy, dx), NaN)
      turn <- rep(NaN, ns)
      if (d3 && ns > 1) { j <- which(diff(consec) == 1L & ln[-ns] > 0 & ln[-1] > 0); turn[j] <- nav_angle(U[j, , drop = FALSE], U[j + 1L, , drop = FALSE]) }
      else if (ns > 1) for (j in seq_len(ns - 1L))
        if (consec[j + 1L] == consec[j] + 1L && ln[j] > 0 && ln[j + 1L] > 0) turn[j] <- nav_wrap(hd[j + 1L] - hd[j])
      if (ns) steps[[length(steps) + 1L]] <- data.frame(track_id = tid, epoch = epoch, frame0 = fr[consec], dx = dx, dy = dy, planar_speed = sp,
                                                       heading = hd, turning_angle = turn, nav_card_steps(dx, dy, consec, turn, ln, dt), data_kind = row$data_kind, stringsAsFactors = FALSE)
      if (d3 && ns) { z_ <- nav_card_steps(dz, dz, consec, turn, ln, dt); steps[[length(steps)]] <- cbind(steps[[length(steps)]], data.frame(dz = dz, elevation = ifelse(ln > 0, atan2(dz, sqrt(dx^2 + dy^2)), NaN), acceleration_z = z_$acceleration_x, jerk_z = z_$jerk_x)) }
      span <- fr[n_obs] - fr[1] + 1L
      has_gap <- n_obs >= 2 && span != n_obs
      add(tid, row, epoch, "", "n0.gap_fraction", (span - n_obs) / span, "1", ns)
      add(tid, row, epoch, "", "n0.track_completeness", n_obs / (f_hi - f_lo + 1L), "1", ns)
      path <- if (ns) sum(ln) else NaN
      net <- if (n_obs >= 2) sqrt((x[n_obs] - x[1])^2 + (y[n_obs] - y[1])^2 + (zc[n_obs] - zc[1])^2) else NaN
      add(tid, row, epoch, "", "n2.path_length", path, L, ns)
      add(tid, row, epoch, "", "n2.net_displacement", net, L, ns)
      add(tid, row, epoch, "", "n2.global_velocity", if (n_obs >= 2) net / ((fr[n_obs] - fr[1]) * dt) else NaN, LT, ns)
      if (has_gap) add(tid, row, epoch, "", "n2.straightness", NaN, "1", ns, "gap_policy")
      else add(tid, row, epoch, "", "n2.straightness", if (ns && path > 0) net / path else NaN, "1", ns)
      if (n_obs >= 2) {
        dmax <- max(stats::dist(cbind(x, y, if (d3) zc)))
        rg <- sqrt(mean((x - mean(x))^2 + (y - mean(y))^2 + (zc - mean(zc))^2)); if (rg <= NAV_EPS_ZERO) rg <- 0      # a point that never moves has none
      } else { dmax <- NaN; rg <- NaN }
      add(tid, row, epoch, "", "n2.amplitude", dmax, L, ns)
      add(tid, row, epoch, "", "n2.radius_of_gyration", rg, L, ns)
      add(tid, row, epoch, "", "n3.mean_speed", if (ns) mean(sp) else NaN, LT, ns)
      add(tid, row, epoch, "", "n3.median_speed", if (ns) stats::median(sp) else NaN, LT, ns)
      add(tid, row, epoch, "", "n3.speed_cv", if (ns >= 2 && mean(sp) > 0) stats::sd(sp) / mean(sp) else NaN, "1", ns)
      add(tid, row, epoch, "", "n3.pause_fraction", if (ns) mean(sp == 0) else NaN, "1", ns)
      chain0 <- if (ns) c(TRUE, consec[-1] != consec[-ns] + 1L) else logical(0)
      pj <- if (ns > 1) which(consec[-1] == consec[-ns] + 1L) else integer(0)
      if (has_gap) add(tid, row, epoch, "", "n2.tortuosity", NaN, "1", ns, "gap_policy")
      else add2(tid, row, epoch, "", "n2.tortuosity", if (ns && !is.nan(net) && net > 0) path / net else NaN, "1", ns)
      H3 <- if (d3 && n_obs >= 2) nav_hull3(cbind(x, y, zc, deparse.level = 0)); hl <- if (!is.null(H3)) c(H3$area, NaN) else if (n_obs >= 2) nav_hull(x, y) else c(NaN, NaN)
      add(tid, row, epoch, "", "n2.convex_hull_area", hl[1], paste0(L, "^2"), ns)
      add(tid, row, epoch, "", "n2.convex_hull_perimeter", hl[2], L, ns, if (d3) IS else "")
      if (d3) {
        dur_ <- (fr[n_obs] - fr[1]) * dt
        add(tid, row, epoch, "", "n2.convex_hull_volume", if (is.null(H3)) NaN else H3$volume, paste0(L, "^3"), ns)
        add2(tid, row, epoch, "", "n2.explored_volume_rate", if (dur_ > 0) nav_explored_volume(cbind(x, y, zc, deparse.level = 0)) / dur_ else NaN, paste0(L, "^3/", Tm), ns)
        add(tid, row, epoch, "", "n21.tip_depth.mean", into * mean(zc), L, ns)
        add2(tid, row, epoch, "", "n21.tip_depth.rate", if (ns) into * mean(dz) / dt else NaN, LT, ns)
      }
      add2(tid, row, epoch, "", "n3.fano_factor", if (ns >= 2 && mean(ln) > 0) stats::var(ln) / mean(ln) else NaN, L, ns, 2)
      add2(tid, row, epoch, "", "n3.duty_cycle", if (ns) mean(sp > 0) else NaN, "1", ns)
      rl <- if (ns) nav_runs(sp > 0, chain0) else list()
      add2(tid, row, epoch, "", "n3.run_durations.mean", if (!is.null(rl[["TRUE"]])) mean(rl[["TRUE"]]) * dt else NaN, Tm, ns)
      add2(tid, row, epoch, "", "n3.pause_durations.mean", if (!is.null(rl[["FALSE"]])) mean(rl[["FALSE"]]) * dt else NaN, Tm, ns)
      tirr <- NaN
      if (length(pj)) { dsp <- sp[pj + 1L] - sp[pj]; m2 <- mean(dsp^2); if (m2 > NAV_EPS2) tirr <- mean(dsp^3) / m2^1.5 }
      add2(tid, row, epoch, "", "n3.time_irreversibility", tirr, "1", ns, 2)
      add2(tid, row, epoch, "", "n5.drift_velocity", if (ns) sqrt(mean(dx)^2 + mean(dy)^2 + mean(dz)^2) / dt else NaN, LT, ns)
      msd <- vapply(1:4, function(k) { j <- match(fr + k, fr); ok2 <- !is.na(j)
        if (any(ok2)) mean((x[j[ok2]] - x[ok2])^2 + (y[j[ok2]] - y[ok2])^2 + (zc[j[ok2]] - zc[ok2])^2) else NaN }, numeric(1))
      add2(tid, row, epoch, "", "n5.msd.lag1", msd[1], paste0(L, "^2"), ns)
      alpha <- NaN
      if (all(!is.nan(msd)) && all(msd > 0)) { lx <- log(c(1, 2, 3, 4)); ly <- log(msd)
        alpha <- sum((lx - mean(lx)) * (ly - mean(ly))) / sum((lx - mean(lx))^2) }
      add2(tid, row, epoch, "", "n5.anomalous_exponent", alpha, "1", ns)
      for (r_ in c(nav_card_kinematic(x, y, fr, consec, sp, dt, L, Tm, if (d3) zc), nav_card_kinematic2(x, y, fr, consec, ln, turn, dt, L, Tm, if (d3) zc))) add2(tid, row, epoch, "", r_$metric, r_$value, r_$unit, r_$n, r_$need)
      den <- if (ns) mean(ln^2) else 0
      add2(tid, row, epoch, "", "n5.velocity_autocorrelation.lag1", if (length(pj) && den > 0) mean(dx[pj] * dx[pj + 1L] + dy[pj] * dy[pj + 1L] + dz[pj] * dz[pj + 1L]) / den else NaN, "1", ns, 2)
      tn <- turn[!is.nan(turn)]
      add2(tid, row, epoch, "", "n5.turning_angle_distribution.mean_cosine", if (length(tn)) mean(cos(tn)) else NaN, "1", ns, 2)
      ngp <- NaN
      if (ns >= 2) { r2 <- (dx - mean(dx))^2 + (dy - mean(dy))^2 + (dz - mean(dz))^2; if (mean(r2) > NAV_EPS2) ngp <- mean(r2^2) / ((if (d3) 5 / 3 else 2) * mean(r2)^2) - 1 }
      add2(tid, row, epoch, "", "n5.non_gaussian_parameter", ngp, "1", ns, 2)
      hh <- hd[!is.nan(hd)]
      add2(tid, row, epoch, "", "n16.rotational_isotropy.resultant_length", if (length(hh) && d3) nav_norm3(colMeans(U[ln > 0, , drop = FALSE] / ln[ln > 0])) else if (length(hh)) sqrt(mean(cos(hh))^2 + mean(sin(hh))^2) else NaN, "1", ns)
      skew <- NaN; tm <- tn
      if (d3) {                                     # the signed angle of a path in space is its torsion
        j <- if (ns > 2) which(consec[-(1:2)] == consec[seq_len(ns - 2L)] + 2L) else integer(0); tm <- if (length(j)) nav_torsion(U[j, , drop = FALSE], U[j + 1L, , drop = FALSE], U[j + 2L, , drop = FALSE]) else numeric(0)
        tm <- hand * tm[!is.nan(tm)]; if (length(tm) >= 3) tm <- c(tm, ifelse(abs(tm) >= pi, -tm, tm)) }      # half a turn has no sign: it counts half on each side
      if (length(tm) >= 3) { c0 <- tm - mean(tm); v2 <- mean(c0^2); if (v2 > NAV_EPS2) skew <- mean(c0^3) / v2^1.5 }
      add2(tid, row, epoch, "", "n16.mirror_asymmetry", skew, "1", ns, 3)
      mv <- ln[ln > 0]; sinu <- NaN
      if (length(mv) >= 2 && length(tn) >= 1) { pbar <- mean(mv); bcv <- stats::sd(mv) / pbar; cbar <- mean(cos(tn))
        if (1 - cbar > 1e-9) { den_s <- pbar * ((1 + cbar) / (1 - cbar) + bcv^2); if (den_s > NAV_EPS2) sinu <- 2 / sqrt(den_s) } }
      add2(tid, row, epoch, "", "n2.sinuosity", sinu, paste0(L, "^-0.5"), ns, 2)
      chain_id <- cumsum(chain0); evs <- which(sp > 0); iv <- numeric(0); ia <- numeric(0); ib <- numeric(0); prevc <- NA
      if (length(evs) > 1) for (e2 in 2:length(evs)) { a <- evs[e2 - 1L]; b <- evs[e2]
        if (chain_id[a] == chain_id[b]) {
          iv <- c(iv, fr[consec[b]] - fr[consec[a]])
          if (length(iv) >= 2 && !is.na(prevc) && prevc == chain_id[a]) { ia <- c(ia, iv[length(iv) - 1L]); ib <- c(ib, iv[length(iv)]) }
          prevc <- chain_id[a]
        } else prevc <- NA }
      pv <- function(v) mean((v - mean(v))^2)
      burst <- NaN
      if (length(iv) >= 2) { nn <- length(iv); rr <- sqrt(pv(iv)) / mean(iv); den_b <- (sqrt(nn + 1) - 2) * rr + sqrt(nn - 1)
        if (den_b > 1e-12) burst <- (sqrt(nn + 1) * rr - sqrt(nn - 1)) / den_b }
      add2(tid, row, epoch, "", "n3.burstiness", burst, "1", ns, 3)
      memc <- NaN
      if (length(ia) >= 2 && pv(ia) > NAV_EPS2 && pv(ib) > NAV_EPS2) memc <- mean((ia - mean(ia)) * (ib - mean(ib))) / sqrt(pv(ia) * pv(ib))
      add2(tid, row, epoch, "", "n3.memory_coefficient", memc, "1", ns, 4)
      act <- NaN
      if (ns >= 3 && pv(sp) > NAV_EPS2) { f0 <- fr[consec]; m_s <- mean(sp); v_s <- pv(sp); act <- 0
        if (min(ns, 31) > 1) for (k in 1:(min(ns, 31) - 1L)) { j2 <- match(f0 + k, f0); okk <- !is.na(j2)
          if (!any(okk)) break
          ac <- mean((sp[okk] - m_s) * (sp[j2[okk]] - m_s)) / v_s
          if (ac <= 0) break
          act <- act + ac * dt } }
      add2(tid, row, epoch, "", "n3.autocorrelation_time", act, Tm, ns, 3)
      pat <- character(0)
      if (ns >= 3) for (j in 1:(ns - 2L)) if (consec[j + 1L] == consec[j] + 1L && consec[j + 2L] == consec[j] + 2L) {
        v3 <- sp[j:(j + 2L)]
        code <- vapply(1:3, function(a) sum(v3 < v3[a] - eps) + sum(abs(v3[seq_len(a - 1L)] - v3[a]) <= eps), numeric(1))
        pat <- c(pat, paste(code, collapse = "")) }
      pent <- NaN
      if (length(pat)) { pp <- as.numeric(table(pat)) / length(pat); pent <- -sum(pp * log(pp)) / log(6) }
      add2(tid, row, epoch, "", "n3.permutation_entropy", pent, "1", ns, 3)
      if (has_gap) { add(tid, row, epoch, "", "n15.hull_perimeter_ratio", NaN, "1", ns, if (d3) IS else "gap_policy"); add(tid, row, epoch, "", "n15.hull_area_ratio", NaN, "1", ns, "gap_policy"); if (d3) add(tid, row, epoch, "", "n15.hull_volume_ratio", NaN, "1", ns, "gap_policy") }
      else { hpr <- NaN; har <- NaN; hvr <- NaN
        if (ns >= 2) { s2v <- mean(ln^2) / nd
          if (d3 && s2v > NAV_EPS2) { q_ <- nav_hull_ratios(H3, s2v, ns); har <- q_[1]; hvr <- q_[2] }
          else if (s2v > NAV_EPS2) { hpr <- hl[2] / (sqrt(2 * pi) * sqrt(s2v) * sum((1:ns)^-0.5))
            dsum <- 0; for (i in 1:ns) if (ns - i >= 1) dsum <- dsum + sum(1 / sqrt(i * (1:(ns - i))))
            har <- hl[1] / (s2v / 2 * dsum) } }
        add2(tid, row, epoch, "", "n15.hull_perimeter_ratio", hpr, "1", ns, 2); add2(tid, row, epoch, "", "n15.hull_area_ratio", har, "1", ns, 2); if (d3) add2(tid, row, epoch, "", "n15.hull_volume_ratio", hvr, "1", ns, 3) }
      cellk <- paste(as.integer(floor(x / NAV_GRID)), as.integer(floor(y / NAV_GRID))); if (d3) cellk <- paste(cellk, as.integer(floor(zc / NAV_GRID)))
      if (has_gap) add(tid, row, epoch, "", "n18.search_efficiency", NaN, if (d3) paste0(L, "^2") else L, ns, "gap_policy")
      else add2(tid, row, epoch, "", "n18.search_efficiency", if (ns && path > 0) length(unique(cellk)) * NAV_GRID^nd / path else NaN, if (d3) paste0(L, "^2") else L, ns)
      rev <- 0L
      if (n_obs > 1) for (i in 2:n_obs) if (fr[i] - fr[i - 1L] == 1L && cellk[i] %in% cellk[seq_len(i - 1L)]) rev <- rev + 1L
      add2(tid, row, epoch, "", "n18.revisit_rate", if (ns) rev / ns else NaN, "1", ns)
      cl <- integer(0); cv <- numeric(0); cn <- integer(0)
      for (k in 1:NAV_MAX_LAG) { j2 <- match(fr + k, fr); okk <- !is.na(j2)
        if (any(okk)) { cl <- c(cl, k); cv <- c(cv, mean((x[j2[okk]] - x[okk])^2 + (y[j2[okk]] - y[okk])^2 + (zc[j2[okk]] - zc[okk])^2)); cn <- c(cn, sum(okk)) } }
      if (length(cl)) curves[[length(curves) + 1L]] <- data.frame(track_id = tid, epoch = epoch, curve = "n5.msd", lag = cl, value = cv, n_pairs = cn, unit = paste0(L, "^2"), data_kind = row$data_kind, stringsAsFactors = FALSE)
      cl <- integer(0); cv <- numeric(0); cn <- integer(0); sf0 <- fr[consec]
      if (ns) for (k in 0:NAV_MAX_LAG) { j2 <- match(sf0 + k, sf0); okk <- !is.na(j2)
        if (any(okk)) { cl <- c(cl, k); cv <- c(cv, mean(dx[okk] * dx[j2[okk]] + dy[okk] * dy[j2[okk]] + dz[okk] * dz[j2[okk]]) / dt^2); cn <- c(cn, sum(okk)) } }
      if (length(cl)) curves[[length(curves) + 1L]] <- data.frame(track_id = tid, epoch = epoch, curve = "n5.velocity_autocorrelation", lag = cl, value = cv, n_pairs = cn, unit = paste0(L, "^2/", Tm, "^2"), data_kind = row$data_kind, stringsAsFactors = FALSE)
      # ---- distributions of a track, counted per subject and epoch
      for (k in NAV_DIST_LAGS) { j2 <- match(fr + k, fr); okk <- !is.na(j2)
        if (any(okk)) dadd(row$subject_id, epoch, "", sprintf("n5.displacement_distribution.lag%d", k), floor((sqrt((x[j2[okk]] - x[okk])^2 + (y[j2[okk]] - y[okk])^2 + (zc[j2[okk]] - zc[okk])^2) + eps) / NAV_BIN_L), row$data_kind) }
      dadd(row$subject_id, epoch, "", "n5.turning_angle_distribution", abin(tn), row$data_kind)
      if (n_obs > 1) { gl <- diff(fr); dadd(row$subject_id, epoch, "", "n0.gap_length_spectrum", gl[gl > 1L] - 1L, row$data_kind) }
      commit <- list()
      rser <- list()

      for (ri in seq_len(nrow(mine))) {
        rf <- mine[ri, ]; q <- pos[[rf$track_id]]; if (is.null(q)) next
        name <- sub("^reference:", "", rf$role)
        m <- match(fr, q$frame); have <- !is.na(m)
        if (!any(have)) next
        qx <- q$x[m]; qy <- q$y[m]; qz <- if (d3) q$z[m] else numeric(n_obs); rv <- cbind(x - qx, y - qy, zc - qz, deparse.level = 0)
        d <- sqrt((x - qx)^2 + (y - qy)^2 + (zc - qz)^2)
        ok <- if (ns) have[consec] & have[consec + 1L] else logical(0)
        idx <- consec[ok]; nr <- length(idx)
        rho <- (d[idx + 1L] - d[idx]) / dt
        ux <- dx[ok]; uy <- dy[ok]; uz <- dz[ok]; ll <- ln[ok]
        tang <- rep(NaN, nr); cosv <- rep(NaN, nr); bear <- rep(NaN, nr); hdk <- hd[ok]
        if (d3 && nr) { uv_ <- U[ok, , drop = FALSE]; j <- which(d[idx] > 0); i <- idx[j]; tang[j] <- nav_norm3(nav_cross(rv[i, , drop = FALSE] / d[i], uv_[j, , drop = FALSE])) / dt
          j <- j[ll[j] > 0]; i <- idx[j]; w_ <- 0 - rv[i, , drop = FALSE]; cosv[j] <- nav_dot3(uv_[j, , drop = FALSE], w_) / (ll[j] * d[i]); bear[j] <- nav_angle(uv_[j, , drop = FALSE], w_) }
        else for (j in seq_len(nr)) {
          i <- idx[j]
          if (d[i] > 0) {
            erx <- (x[i] - qx[i]) / d[i]; ery <- (y[i] - qy[i]) / d[i]
            tang[j] <- (erx * uy[j] - ery * ux[j]) / dt
            if (ll[j] > 0) { cosv[j] <- (ux[j] * (qx[i] - x[i]) + uy[j] * (qy[i] - y[i])) / (ll[j] * d[i])
              bear[j] <- nav_wrap(atan2(qy[i] - y[i], qx[i] - x[i]) - hdk[j]) }
          }
        }
        cls <- ifelse(rho > eps, 1L, ifelse(rho < -eps, -1L, 0L))
        beta <- ifelse(d > 0, atan2(y - qy, x - qx), NaN); side <- rep(NaN, n_obs)
        if (nrow(mine) == 2 && !d3) {                      # side of the axis from the first reference (alphabetical) to the second
          a_ <- lapply(mine$track_id[nav_order(mine$role)], function(t) { p_ <- obs[obs$track_id == t, ]; p_[match(fr, p_$frame), c("x", "y")] })
          cr_ <- (a_[[2]]$x - a_[[1]]$x) * (y - a_[[1]]$y) - (a_[[2]]$y - a_[[1]]$y) * (x - a_[[1]]$x); side <- ifelse(is.na(cr_), NaN, (cr_ > eps) - (cr_ < -eps)) }
        if (nr) { held <- sqrt((x[idx + 1L] - qx[idx])^2 + (y[idx + 1L] - qy[idx])^2 + (zc[idx + 1L] - qz[idx])^2); nshare[[name]] <- rbind(nshare[[name]], cbind(rho, (d[idx + 1L] - held) / dt)) } else nshare[[name]] <- rbind(nshare[[name]], matrix(numeric(0), 0, 2))
        follow <- if (nr) c(diff(idx) == 1L, FALSE) else logical(0); racc <- ifelse(follow, (c(rho[-1], NA) - rho) / dt, NaN)
        omg <- if (d3) { w_ <- nav_angle(rv[idx, , drop = FALSE], rv[idx + 1L, , drop = FALSE]) / dt; w_[!(d[idx] > 0 & d[idx + 1L] > 0)] <- NaN; w_ } else vapply(idx, function(i) if (d[i] > 0 && d[i + 1L] > 0) nav_wrap(beta[i + 1L] - beta[i]) / dt else NaN, 0)
        if (nr) sref[[length(sref) + 1L]] <- data.frame(track_id = tid, epoch = epoch, reference = name, frame0 = fr[idx], range0 = d[idx], range1 = d[idx + 1L],
          range_rate = rho, tangential_rate = tang, directional_cosine = cosv, bearing = bear, radial_class = c("inward", "zero", "outward")[cls + 2L],
          relative_dx = ux - (qx[idx + 1L] - qx[idx]), relative_dy = uy - (qy[idx + 1L] - qy[idx]), radial_acceleration = racc, angular_velocity = omg, axis_side = side[idx],
          data_kind = row$data_kind, stringsAsFactors = FALSE)
        if (d3 && nr) { w_ <- 0 - rv[idx, , drop = FALSE]; far <- d[idx] > 0; sref[[length(sref)]] <- cbind(sref[[length(sref)]], data.frame(relative_dz = uz - (qz[idx + 1L] - qz[idx]),
          target_azimuth = ifelse(far, atan2(w_[, 2], w_[, 1]), NaN), target_elevation = ifelse(far, atan2(w_[, 3], sqrt(w_[, 1]^2 + w_[, 2]^2)), NaN))) }
        pa <- if (nr > 1) which(idx[-1] == idx[-nr] + 1L) else integer(0)       # pair (pa, pa + 1)
        add(tid, row, epoch, name, "n4.zero_rate_fraction", if (nr) mean(cls == 0L) else NaN, "1", nr)
        add(tid, row, epoch, name, "n4.radial_persistence", if (length(pa)) 1 - mean(cls[pa] != cls[pa + 1L]) else NaN, "1", nr)
        add(tid, row, epoch, name, "n4.growth_velocity", if (any(cls == 1L)) mean(rho[cls == 1L]) else NaN, LT, nr, if (any(cls == 1L)) "" else "not_defined_for_epoch")
        add(tid, row, epoch, name, "n4.shrink_velocity", if (any(cls == -1L)) -mean(rho[cls == -1L]) else NaN, LT, nr, if (any(cls == -1L)) "" else "not_defined_for_epoch")
        add(tid, row, epoch, name, "n6.approach_rate", if (nr) -mean(rho) else NaN, LT, nr)
        wd <- which(have)
        if (has_gap) add(tid, row, epoch, name, "n6.chemotactic_index", NaN, "1", nr, "gap_policy")
        else add(tid, row, epoch, name, "n6.chemotactic_index", if (ns && path > 0 && length(wd) >= 2) (d[wd[1]] - d[wd[length(wd)]]) / path else NaN, "1", nr)
        cv <- cosv[!is.nan(cosv)]
        add(tid, row, epoch, name, "n6.taxis_index", if (length(cv)) mean(cv) else NaN, "1", nr)
        nz <- rho[abs(rho) > eps]
        add(tid, row, epoch, name, "n15.sign_test_drift", nav_sign_p(sum(nz > 0), length(nz)), "1", nr)
        r1 <- NaN
        if (nr >= 3 && length(pa)) {
          mu <- mean(rho); den <- sum((rho - mu)^2)
          if (den > 0) r1 <- sum((rho[pa] - mu) * (rho[pa + 1L] - mu)) / den
        }
        add(tid, row, epoch, name, "n15.increment_autocorrelation", r1, "1", nr, if (!is.nan(r1)) "" else if (nr >= 3) "not_defined_for_epoch" else "too_few_steps")
        dd <- d[have]; m <- length(dd)
        add2(tid, row, epoch, name, "n2.outreach_ratio", if (mean(dd) > 0) max(dd) / mean(dd) else NaN, "1", nr, 0)
        add2(tid, row, epoch, name, "n4.state_occupancy.outward", if (nr) mean(cls == 1L) else NaN, "1", nr)
        add2(tid, row, epoch, name, "n4.state_occupancy.inward", if (nr) mean(cls == -1L) else NaN, "1", nr)
        rchain <- if (nr) c(TRUE, idx[-1] != idx[-nr] + 1L) else logical(0)
        cat_n <- 0L; res_n <- 0L; last <- 0L
        for (j in seq_len(nr)) {
          if (rchain[j]) last <- 0L
          if (cls[j] == -1L && last == 1L) cat_n <- cat_n + 1L
          if (cls[j] == 1L && last == -1L) res_n <- res_n + 1L
          if (cls[j] != 0L) last <- cls[j]
        }
        n_out <- sum(cls == 1L); n_in <- sum(cls == -1L)
        add2(tid, row, epoch, name, "n4.catastrophe_frequency", if (n_out) cat_n / (n_out * dt) else NaN, paste0("1/", Tm), nr)
        add2(tid, row, epoch, name, "n4.rescue_frequency", if (n_in) res_n / (n_in * dt) else NaN, paste0("1/", Tm), nr)
        dw <- if (nr) nav_runs(cls, rchain) else list()
        for (cd in list(c("1", "outward"), c("0", "zero"), c("-1", "inward")))
          add2(tid, row, epoch, name, paste0("n4.dwell_time_distribution.mean_", cd[2]), if (!is.null(dw[[cd[1]]])) mean(dw[[cd[1]]]) * dt else NaN, Tm, nr)
        npair <- length(pa); hrate <- NaN; flux <- NaN
        cnt <- table(factor(cls[pa], levels = c(1, 0, -1)), factor(cls[pa + 1L], levels = c(1, 0, -1)))
        if (npair) {
          hrate <- 0
          for (a in 1:3) { na <- sum(cnt[a, ]); for (b in 1:3) if (cnt[a, b] > 0) hrate <- hrate - (na / npair) * (cnt[a, b] / na) * log2(cnt[a, b] / na) }
          flux <- (cnt[1, 2] - cnt[2, 1] + cnt[2, 3] - cnt[3, 2] + cnt[3, 1] - cnt[1, 3]) / (3 * npair)
        }
        add2(tid, row, epoch, name, "n4.entropy_rate", hrate, "bits/step", nr, 2)
        add2(tid, row, epoch, name, "n4.cycle_flux", flux, "1/step", nr, 2)
        if (has_gap) add(tid, row, epoch, name, "n6.forward_migration_index", NaN, "1", nr, "gap_policy")
        else {
          fmi <- NaN
          if (have[1] && ns && path > 0 && d[1] > 0) { ex <- (qx[1] - x[1]) / d[1]; ey <- (qy[1] - y[1]) / d[1]; ez <- (qz[1] - zc[1]) / d[1]; fmi <- sum(dx * ex + dy * ey + dz * ez) / path }
          add2(tid, row, epoch, name, "n6.forward_migration_index", fmi, "1", nr)
        }
        ortho <- NaN
        if (nr >= 3) { xs <- d[idx]; ys <- sp[ok]; vx <- sum((xs - mean(xs))^2); if (vx > NAV_EPS2) ortho <- sum((xs - mean(xs)) * (ys - mean(ys))) / vx }
        add2(tid, row, epoch, name, "n6.orthokinesis_index", ortho, paste0("1/", Tm), nr, 3)
        rmax <- NaN; rmin <- NaN; exp_rec <- NaN; occ <- NaN; tmax <- NaN; mexc <- NaN
        if (m >= 2) {
          rmax <- 1 + sum(dd[-1] > cummax(dd)[-m] + eps); rmin <- 1 + sum(dd[-1] < cummin(dd)[-m] - eps)
          uu <- 1; for (j in seq_len(m - 1L)) uu <- uu * (2 * j - 1) / (2 * j)
          exp_rec <- 2 * (2 * (m - 1) + 1) * uu
          occ <- mean(dd[-1] > dd[1] + eps); tmax <- (which(dd >= max(dd) - eps)[1] - 1) / (m - 1)
          inc <- diff(dd); sg <- sqrt(mean(inc^2)); if (sg > NAV_EPS_ZERO) mexc <- max(dd - dd[1]) / sg
        }
        add2(tid, row, epoch, name, "n15.record_count", rmax + rmin, "count", nr, 0)
        add2(tid, row, epoch, name, "n15.record_asymmetry", rmin - rmax, "count", nr, 0)
        add2(tid, row, epoch, name, "n15.record_count.expected_continuous", exp_rec, "count", nr, 0)
        add2(tid, row, epoch, name, "n15.arcsine_occupation", occ, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.time_of_maximum", tmax, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.maximum_excursion", mexc, "1", nr)
        sgn <- sign(nz); n1 <- sum(sgn > 0); n2 <- sum(sgn < 0); zr <- NaN
        if (n1 > 0 && n2 > 0) {
          rr <- 1 + sum(sgn[-1] != sgn[-length(sgn)]); mu_r <- 2 * n1 * n2 / (n1 + n2) + 1
          var_r <- 2 * n1 * n2 * (2 * n1 * n2 - n1 - n2) / ((n1 + n2)^2 * (n1 + n2 - 1))
          if (var_r > 0) zr <- (rr - mu_r) / sqrt(var_r)
        }
        add2(tid, row, epoch, name, "n15.sign_runs_test.z", zr, "1", nr, 2)
        # ---- tests with a p-value, bearing, distributions by reference
        add2(tid, row, epoch, name, "n15.sign_runs_test.p", if (!is.nan(zr)) 2 * stats::pnorm(-abs(zr)) else NaN, "1", nr, 2)
        tt <- NaN; neff <- NaN; ptt <- NaN
        if (nr >= 3 && !is.nan(r1) && abs(r1) < 1 - 1e-9) { sd_ <- stats::sd(rho)
          if (sd_ > NAV_EPS_ZERO) { neff <- min(nr, max(2, nr * (1 - r1) / (1 + r1))); tt <- mean(rho) / (sd_ / sqrt(neff)); ptt <- 2 * stats::pt(-abs(tt), neff - 1) } }
        add2(tid, row, epoch, name, "n15.adjusted_drift_test.t", tt, "1", nr, 3)
        add2(tid, row, epoch, name, "n15.adjusted_drift_test.n_eff", neff, "count", nr, 3)
        add2(tid, row, epoch, name, "n15.adjusted_drift_test.p", ptt, "1", nr, 3)
        nsv <- NaN; psv <- NaN; prec <- NaN; pasy <- NaN; pmx <- NaN; pfl <- NaN
        if (m >= 2) {
          ex_ <- dd - dd[1]; side <- 0; nsv <- m - 1
          for (j in 2:m) {
            if (side == 0) side <- if (ex_[j] > eps) 1 else if (ex_[j] < -eps) -1 else 0
            else if (ex_[j] * side < -eps) { nsv <- j - 2; break }
          }
          q_ <- 1; for (j in seq_len(nsv)) q_ <- q_ * (2 * j - 1) / (2 * j)
          psv <- min(1, 2 * q_)
          nl <- nav_signflip_null(diff(dd), eps); Bn <- length(nl$rec); exact <- (m - 1) <= NAV_EXACT_MAX
          pv_ <- function(cn) if (exact) cn / Bn else (1 + cn) / (Bn + 1)
          prec <- pv_(sum(nl$rec >= rmax + rmin)); pasy <- pv_(sum(abs(nl$asym) >= abs(rmin - rmax)))
          if (!is.nan(mexc)) { mo <- max(ex_); pmx <- min(1, 2 * min(pv_(sum(nl$mx >= mo - eps)), pv_(sum(nl$mx <= mo + eps)))) }
          pfl <- if (exact) 1 / Bn else 1 / (Bn + 1)
        }
        add2(tid, row, epoch, name, "n15.survival_no_return.steps", nsv, "count", nr, 0)
        add2(tid, row, epoch, name, "n15.survival_no_return", psv, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.record_count.p_signflip", prec, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.record_asymmetry.p_signflip", pasy, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.maximum_excursion.p_signflip", pmx, "1", nr, 0)
        add2(tid, row, epoch, name, "n15.record_count.p_floor", pfl, "1", nr, 0)
        bb <- bear[!is.nan(bear)]; kap <- NaN; rl <- NaN; pvt <- NaN
        if (length(bb) >= 3) { cb <- mean(cos(bb)); rl <- sqrt(cb^2 + mean(sin(bb))^2)
          if (rl < 0.53) kap <- 2 * rl + rl^3 + 5 * rl^5 / 6
          else if (rl < 0.85) kap <- -0.4 + 1.39 * rl + 0.43 / (1 - rl)
          else if (1 - rl > 1e-9) kap <- 1 / (rl^3 - 4 * rl^2 + 3 * rl)
          pvt <- stats::pnorm(-cb * sqrt(2 * length(bb)))
          if (d3) { rl <- abs(cb); kap <- nav_vmf_kappa(rl); pvt <- stats::pnorm(-cb * sqrt(3 * length(bb))) } }      # about the direction of the reference, in space
        add2(tid, row, epoch, name, "n6.angular_concentration", kap, "1", nr, 3)
        add2(tid, row, epoch, name, "n6.angular_concentration.resultant_length", rl, "1", nr, 3)
        add2(tid, row, epoch, name, "n6.angular_concentration.v_test_p", pvt, "1", nr, 3)
        for (r_ in nav_card_radial(cls, rchain, kap, nr, d3)) add2(tid, row, epoch, name, r_$metric, r_$value, r_$unit, r_$n, r_$need)
        if (nr) dadd(row$subject_id, epoch, name, "n1.range_rate", floor((d[idx + 1L] - d[idx] + eps) / NAV_BIN_L), row$data_kind)
        dadd(row$subject_id, epoch, name, "n1.bearing_to_reference", abin(bb), row$data_kind)
        am <- NaN; wn <- NaN; sw <- NaN
        if (nr && d3) { am <- nav_norm3(colMeans(nav_cross(rv[idx, , drop = FALSE], uv_))) / dt; wn <- nav_winding(rv, idx); sw <- 0.5 * nav_norm3(colSums(nav_cross(rv[idx, , drop = FALSE], rv[idx + 1L, , drop = FALSE]))) }
        else if (nr) {
          am <- mean(((x[idx] - qx[idx]) * uy - (y[idx] - qy[idx]) * ux) / dt)
          b0 <- atan2(y[idx] - qy[idx], x[idx] - qx[idx]); b1 <- atan2(y[idx + 1L] - qy[idx + 1L], x[idx + 1L] - qx[idx + 1L])
          wn <- sum(vapply(b1 - b0, nav_wrap, numeric(1))) / (2 * pi)
          sw <- 0.5 * sum((x[idx] - qx[idx]) * (y[idx + 1L] - qy[idx + 1L]) - (y[idx] - qy[idx]) * (x[idx + 1L] - qx[idx + 1L]))
        }
        add2(tid, row, epoch, name, "n16.angular_momentum", am, paste0(L, "^2/", Tm), nr)
        add2(tid, row, epoch, name, "n16.winding_number", wn, "turns", nr)
        add2(tid, row, epoch, name, "n16.signed_swept_area", sw, paste0(L, "^2"), nr)
        tt <- tang[!is.nan(tang)]; npos <- sum(tt > eps); nneg <- sum(tt < -eps)
        if (d3) { h_ <- nav_chirality(rv, idx); if (hand < 0) h_ <- rev(h_); npos <- h_[1]; nneg <- h_[2] }
        add2(tid, row, epoch, name, "n16.handedness_index", if (npos + nneg) (npos - nneg) / (npos + nneg) else NaN, "1", nr)
        lab3 <- c("outward", "zero", "inward")
        for (a in 1:3) { na <- sum(cnt[a, ]); for (b in 1:3)
          add2(tid, row, epoch, name, sprintf("n4.transition_matrix.%s_to_%s", lab3[a], lab3[b]), if (na > 0) cnt[a, b] / na else NaN, "1", nr, 2) }
        trn <- turn[ok]
        ap <- abs(trn[rho < -eps & !is.nan(trn)]); rc <- abs(trn[rho > eps & !is.nan(trn)])
        add2(tid, row, epoch, name, "n6.klinokinesis_index", if (length(ap) && length(rc)) mean(ap) - mean(rc) else NaN, "rad", nr, 3)
        ct <- NaN
        if (nr) { cum <- cumsum(-rho * dt); if (cum[nr] > eps) { jj <- which(cum >= cum[nr] / 2 - eps)[1]; ct <- (fr[idx[jj]] + 1 - f_lo) * dt } }
        add2(tid, row, epoch, name, "n6.commitment_time", ct, Tm, nr)
        commit[[name]] <- list(ct = ct, d0 = if (length(dd)) dd[1] else NaN, scope = rf$scope)
        pe <- NaN
        if (nr >= 3) { d_r <- stats::var(rho) * dt / 2; if (d_r > NAV_EPS2) pe <- abs(mean(rho)) * mean(dd) / d_r }
        add2(tid, row, epoch, name, "n20.peclet_number", pe, "1", nr, 3)
        qe <- q[q$frame >= f_lo & q$frame <= f_hi, , drop = FALSE]
        rser[[name]] <- list(scope = rf$scope, have = have, qx = qx, qy = qy, qz = qz, d = d, f0 = fr[idx], rho = rho, cls = cls, qf = qe$frame, qfx = qe$x, qfy = qe$y, qfz = if (d3) qe$z else numeric(nrow(qe)))
      }
      # ---- two references: anchor of scope unit, target of wider scope
      anchors <- nav_sort(names(rser)[vapply(rser, function(z) z$scope == "unit", logical(1))])
      targets <- nav_sort(names(rser)[vapply(rser, function(z) z$scope != "unit", logical(1))])
      for (an in anchors) for (tg in targets) {
        A <- rser[[an]]; B <- rser[[tg]]; ys <- numeric(0); zs <- numeric(0); tw <- numeric(0)
        for (i in consec) {
          if (!(A$have[i] && A$have[i + 1L] && B$have[i] && B$have[i + 1L])) next
          axx <- B$qx[i + 1L] - A$qx[i + 1L]; axy <- B$qy[i + 1L] - A$qy[i + 1L]; axz <- B$qz[i + 1L] - A$qz[i + 1L]; la <- sqrt(axx^2 + axy^2 + axz^2)
          if (la == 0) next
          ex <- axx / la; ey <- axy / la
          wx <- (x[i + 1L] - A$qx[i + 1L]) - (x[i] - A$qx[i]); wy <- (y[i + 1L] - A$qy[i + 1L]) - (y[i] - A$qy[i])
          if (d3) { ew <- c(ex, ey, axz / la); wv <- c(wx, wy, (zc[i + 1L] - A$qz[i + 1L]) - (zc[i] - A$qz[i])); ys <- c(ys, sum(wv * ew) / dt); zs <- c(zs, nav_norm3(nav_cross(ew, wv)) / dt) }
          else { ys <- c(ys, (wx * ex + wy * ey) / dt); zs <- c(zs, abs(ex * wy - ey * wx) / dt) }
          ra <- (A$d[i + 1L] - A$d[i]) / dt; rb <- (B$d[i + 1L] - B$d[i]) / dt
          if (abs(ra) + abs(rb) > eps) tw <- c(tw, (ra + rb) / (abs(ra) + abs(rb)))
        }
        lab <- paste0(an, ">", tg); n2r <- length(ys)
        add2(tid, row, epoch, lab, "n6.axis_projected_velocity", if (n2r) mean(ys) else NaN, LT, n2r)
        add2(tid, row, epoch, lab, "n6.off_axis_rate", if (n2r) mean(zs) else NaN, LT, n2r)
        add2(tid, row, epoch, lab, "n6.tug_of_war_index", if (length(tw)) mean(tw) else NaN, "1", n2r)
      }
      key <- paste(tr$subject_id, tr$unit_id, epoch, sep = "\r")
      if (is.null(store[[key]])) store[[key]] <- list(subject_id = tr$subject_id, unit_id = tr$unit_id, epoch = epoch, f_lo = f_lo, f_hi = f_hi, tips = list())
      store[[key]]$tips[[tid]] <- list(tid = tid, fr = fr, x = x, y = y, z = zc, sf = fr[consec], sdx = dx, sdy = dy, sdz = dz, ssp = sp, refs = rser, kind = row$data_kind,
        cellk = cellk, ms = if (ns) mean(sp) else NaN, commit = commit, sx = x[consec], sy = y[consec], sz = zc[consec])
    }
  }
  # ------------------------------------------------------------ metrics of a unit (level N9)
  umet <- list()
  addu <- function(st, ref, metric, value, unit, n, kind, need = 1) {
    v <- if (is.null(value) || length(value) == 0 || is.na(value)) NaN else as.numeric(value)
    umet[[length(umet) + 1L]] <<- data.frame(dataset_id = dsid, subject_id = st$subject_id, unit_id = st$unit_id, epoch = st$epoch, reference = ref, metric = metric,
      value = v, unit = unit, n = as.integer(n), na_reason = if (!is.nan(v)) "" else if (n < need) "too_few_steps" else "not_defined_for_epoch",
      mode = "standard", data_kind = kind, stringsAsFactors = FALSE)
  }
  pv <- function(v) mean((v - mean(v))^2)
  for (st in store) {
    tl <- st$tips[nav_order(names(st$tips))]; kind <- tl[[1]]$kind
    FF <- sort(unique(unlist(lapply(tl, function(t) t$sf))))
    addu(st, "", "n9.active_protrusion_count", if (length(FF)) mean(vapply(FF, function(f) sum(vapply(tl, function(t) { j <- match(f, t$sf); !is.na(j) && t$ssp[j] > 0 }, logical(1))), numeric(1))) else NaN, "count", length(FF), kind)
    dur <- (st$f_hi - st$f_lo + 1) * dt
    addu(st, "", "n9.protrusion_birth_rate", sum(vapply(tl, function(t) t$fr[1] > st$f_lo, logical(1))) / dur, paste0("1/", Tm), length(tl), kind)
    addu(st, "", "n9.protrusion_death_rate", sum(vapply(tl, function(t) t$fr[length(t$fr)] < st$f_hi, logical(1))) / dur, paste0("1/", Tm), length(tl), kind)
    anchors <- nav_sort(unique(unlist(lapply(tl, function(t) names(t$refs)[vapply(t$refs, function(r) r$scope == "unit", logical(1))]))))
    for (an in anchors) {
      gx <- list()
      for (t in tl) { r <- t$refs[[an]]; if (is.null(r)) next
        for (i in seq_along(t$fr)) if (r$have[i] && r$d[i] > 0) { kf <- as.character(t$fr[i]); gx[[kf]] <- rbind(gx[[kf]], c(t$x[i] - r$qx[i], t$y[i] - r$qy[i], r$d[i], t$z[i] - r$qz[i])) } }
      pol <- numeric(0); ord <- numeric(0); cov <- numeric(0)
      for (kf in as.character(sort(as.integer(names(gx))))) { g <- gx[[kf]]; if (nrow(g) < 2) next
        if (d3) { v <- g[, c(1, 2, 4), drop = FALSE]; pol <- c(pol, nav_norm3(colSums(v)) / sum(g[, 3])); v <- v / g[, 3]; ord <- c(ord, nav_norm3(colMeans(v))); cov <- c(cov, (1 + cos(nav_empty_cap(v))) / 2); next }
        pol <- c(pol, sqrt(sum(g[, 1])^2 + sum(g[, 2])^2) / sum(g[, 3]))
        ang <- sort(atan2(g[, 2], g[, 1])); ord <- c(ord, sqrt(mean(cos(ang))^2 + mean(sin(ang))^2))
        cov <- c(cov, 1 - max(c(diff(ang), 2 * pi - (ang[length(ang)] - ang[1]))) / (2 * pi)) }
      addu(st, an, "n9.polarity_vector", if (length(pol)) mean(pol) else NaN, "1", length(pol), kind)
      addu(st, an, "n9.polarization_order", if (length(ord)) mean(ord) else NaN, "1", length(ord), kind)
      addu(st, an, "n9.angular_coverage", if (length(cov)) mean(cov) else NaN, "1", length(cov), kind)
      rs <- Filter(function(r) !is.null(r) && length(r$f0) > 0, lapply(tl, function(t) t$refs[[an]]))
      cors <- numeric(0); kap <- numeric(0)
      if (length(rs) >= 2) for (a in 1:(length(rs) - 1L)) for (b in (a + 1L):length(rs)) {
        cm <- sort(intersect(rs[[a]]$f0, rs[[b]]$f0)); if (length(cm) < 3) next
        ia <- match(cm, rs[[a]]$f0); ib <- match(cm, rs[[b]]$f0)
        va <- rs[[a]]$rho[ia]; vb <- rs[[b]]$rho[ib]
        if (pv(va) > NAV_EPS2 && pv(vb) > NAV_EPS2) cors <- c(cors, mean((va - mean(va)) * (vb - mean(vb))) / sqrt(pv(va) * pv(vb)))
        ca <- rs[[a]]$cls[ia]; cb <- rs[[b]]$cls[ib]
        po <- mean(ca == cb); pe <- sum(vapply(c(1L, 0L, -1L), function(z) mean(ca == z) * mean(cb == z), numeric(1)))
        if (1 - pe > 1e-9) kap <- c(kap, (po - pe) / (1 - pe)) }
      addu(st, an, "n9.tip_cross_correlation", if (length(cors)) mean(cors) else NaN, "1", length(cors), kind)
      addu(st, an, "n9.synchrony_index", if (length(kap)) mean(kap) else NaN, "1", length(kap), kind)
      comp <- NaN; ncm <- 0L
      if (length(rs) >= 2) { cm <- sort(Reduce(intersect, lapply(rs, function(r) r$f0))); ncm <- length(cm)
        if (ncm >= 3) { mat <- do.call(rbind, lapply(rs, function(r) r$rho[match(cm, r$f0)])); den_c <- sum(apply(mat, 1, stats::var))
          if (den_c > NAV_EPS2) comp <- stats::var(colSums(mat)) / den_c } }
      addu(st, an, "n9.extension_retraction_compensation", comp, "1", ncm, kind, 3)
      rq <- Filter(Negate(is.null), lapply(tl, function(t) t$refs[[an]]))[[1]]
      num <- 0; den_s <- 0; nf <- 0L
      for (f in FF) { i0 <- match(f, rq$qf); i1 <- match(f + 1L, rq$qf); if (is.na(i0) || is.na(i1)) next
        mx <- mean(unlist(lapply(tl, function(t) { j <- match(f, t$sf); if (is.na(j)) NULL else t$sdx[j] })))
        my <- mean(unlist(lapply(tl, function(t) { j <- match(f, t$sf); if (is.na(j)) NULL else t$sdy[j] })))
        mz <- if (d3) mean(unlist(lapply(tl, function(t) { j <- match(f, t$sf); if (is.na(j)) NULL else t$sdz[j] }))) else 0
        num <- num + (rq$qfx[i1] - rq$qfx[i0]) * mx + (rq$qfy[i1] - rq$qfy[i0]) * my + (rq$qfz[i1] - rq$qfz[i0]) * mz; den_s <- den_s + mx^2 + my^2 + mz^2; nf <- nf + 1L }
      addu(st, an, "n9.soma_tip_coupling", if (nf && den_s > NAV_EPS2) num / den_s else NaN, "1", nf, kind)
    }
  }
  # ------------------------------------------------------------ territory of a unit, field of a subject, response of a track
  fmet <- list()
  addf <- function(subject, epoch, ref, metric, value, unit, n, kind, need = 1) {
    v <- if (is.null(value) || length(value) == 0 || is.na(value)) NaN else as.numeric(value)
    fmet[[length(fmet) + 1L]] <<- data.frame(dataset_id = dsid, subject_id = subject, epoch = epoch, reference = ref, metric = metric, value = v, unit = unit, n = as.integer(n),
      na_reason = if (!is.nan(v)) "" else if (n < need) "too_few_steps" else "not_defined_for_epoch", mode = "standard", data_kind = kind, stringsAsFactors = FALSE)
  }
  fields <- list()
  for (st in store) {
    tl <- st$tips[nav_order(names(st$tips))]; kind <- tl[[1]]$kind
    af <- unlist(lapply(tl, function(t) t$fr)); ac <- unlist(lapply(tl, function(t) t$cellk)); allc <- unique(ac)
    px <- unlist(lapply(tl, function(t) t$x)); py <- unlist(lapply(tl, function(t) t$y))
    ha_u <- if (length(px) >= 2) { if (d3) nav_hull3(cbind(px, py, unlist(lapply(tl, function(t) t$z)), deparse.level = 0))$volume else nav_hull(px, py)[1] } else NaN
    addu(st, "", "n10.territory_coverage", if (!is.nan(ha_u) && ha_u > NAV_EPS2) length(allc) * NAV_GRID^nd / ha_u else NaN, "1", length(px), kind)
    tsv <- NaN; acc <- character(0)
    for (f in sort(unique(af))) { acc <- union(acc, ac[af == f]); if (length(acc) >= NAV_HALF * length(allc) - 1e-12) { tsv <- (f - st$f_lo) * dt; break } }
    addu(st, "", "n10.full_surveillance_time", tsv, Tm, length(allc), kind)
    fk <- paste(st$subject_id, st$epoch, sep = "\r")
    if (is.null(fields[[fk]])) fields[[fk]] <- list(subject = st$subject_id, epoch = st$epoch, units = list())
    fields[[fk]]$units[[as.character(st$unit_id)]] <- list(allc = allc, tl = tl)
  }
  for (fd in fields) {
    us <- fd$units[nav_order(names(fd$units))]; nu <- length(us); kind <- us[[1]]$tl[[1]]$kind
    tips_ <- do.call(c, unname(lapply(us, function(u) u$tl))); tips_ <- tips_[nav_order(vapply(tips_, function(t) t$tid, ""))]
    ov <- numeric(0)
    if (nu >= 2) for (a in 1:(nu - 1L)) for (b in (a + 1L):nu) ov <- c(ov, length(intersect(us[[a]]$allc, us[[b]]$allc)) / length(union(us[[a]]$allc, us[[b]]$allc)))
    addf(fd$subject, fd$epoch, "", "n10.territory_overlap", if (length(ov)) mean(ov) else NaN, "1", length(ov), kind)
    mt <- Filter(function(t) !is.nan(t$ms), tips_); mor <- NaN
    if (length(mt) >= 3) { z <- vapply(mt, function(t) t$ms, 0); z <- z - mean(z); cx <- vapply(mt, function(t) mean(t$x), 0); cy <- vapply(mt, function(t) mean(t$y), 0); cz <- vapply(mt, function(t) mean(t$z), 0)
      dm <- sqrt(outer(cx, cx, "-")^2 + outer(cy, cy, "-")^2 + outer(cz, cz, "-")^2); w <- ifelse(dm > NAV_EPS_ZERO, 1 / dm, 0); diag(w) <- 0
      if (sum(z^2) > NAV_EPS2 && sum(w) > 0) mor <- (length(mt) / sum(w)) * sum(w * outer(z, z)) / sum(z^2) }
    addf(fd$subject, fd$epoch, "", "n10.speed_spatial_autocorrelation", mor, "1", length(mt), kind, 3)
    X <- unlist(lapply(tips_, function(t) t$sx)); Y <- unlist(lapply(tips_, function(t) t$sy)); DX <- unlist(lapply(tips_, function(t) t$sdx)); DY <- unlist(lapply(tips_, function(t) t$sdy)); div <- NaN
    if (d3 && length(X) >= 4) { P_ <- cbind(X, Y, unlist(lapply(tips_, function(t) t$sz)), deparse.level = 0); P_ <- sweep(P_, 2, colMeans(P_)); G_ <- crossprod(P_); H_ <- crossprod(P_, cbind(DX, DY, unlist(lapply(tips_, function(t) t$sdz)), deparse.level = 0))
      a_ <- lapply(1:3, function(k) nav_solve3(G_, H_[, k])); if (!is.null(a_[[1]])) div <- (a_[[1]][1] + a_[[2]][2] + a_[[3]][3]) / dt }
    else if (!d3 && length(X) >= 3) { xc <- X - mean(X); yc <- Y - mean(Y); sxx <- sum(xc^2); syy <- sum(yc^2); sxy <- sum(xc * yc); det <- sxx * syy - sxy^2
      if (sxx > NAV_EPS2 && syy > NAV_EPS2 && det > 1e-9 * sxx * syy) div <- ((syy * sum(xc * DX) - sxy * sum(yc * DX)) / det + (sxx * sum(yc * DY) - sxy * sum(xc * DY)) / det) / dt }
    addf(fd$subject, fd$epoch, "", "n10.velocity_divergence", div, paste0("1/", Tm), length(X), kind, 3)
    rns <- nav_sort(unique(unlist(lapply(tips_, function(t) names(t$commit)[vapply(t$commit, function(c) c$scope != "unit", logical(1))]))))
    for (rn in rns) { pr <- Filter(function(c) !is.null(c) && !is.nan(c$ct), lapply(tips_, function(t) t$commit[[rn]])); fs <- NaN
      if (length(pr) >= 3) { xs <- vapply(pr, function(c) c$ct, 0); ys <- vapply(pr, function(c) c$d0, 0); vx <- sum((xs - mean(xs))^2)
        if (vx > NAV_EPS2) fs <- sum((xs - mean(xs)) * (ys - mean(ys))) / vx }
      addf(fd$subject, fd$epoch, rn, "n10.recruitment_front_speed", fs, LT, length(pr), kind, 3) }
  }
  bytid <- list()
  for (st in store) for (t in st$tips) { if (is.null(bytid[[t$tid]])) bytid[[t$tid]] <- list(); bytid[[t$tid]][[st$epoch]] <- list(st = st[c("subject_id", "unit_id", "f_lo")], t = t) }
  for (tid in nav_sort(names(bytid))) { bp <- bytid[[tid]][["post"]]; if (is.null(bp)) next
    bb <- bytid[[tid]][["baseline"]]
    row <- list(subject_id = bp$st$subject_id, unit_id = bp$st$unit_id, data_kind = bp$t$kind)
    post <- bp$t$ssp; pf <- bp$t$sf; base <- if (is.null(bb)) numeric(0) else bb$t$ssp; gain <- NaN; lat <- NaN
    if (length(base) && length(post)) { mb <- mean(base); if (mb > NAV_EPS_ZERO) gain <- mean(post) / mb - 1
      out <- which(post > max(base) + eps | post < min(base) - eps); if (length(out)) lat <- (pf[out[1]] - bp$st$f_lo + 1) * dt }
    add2(tid, row, "post", "", "n12.response_gain", gain, "1", length(post))
    add2(tid, row, "post", "", "n12.response_latency", lat, Tm, length(post))
  }
  # ------------------------------------------------------------ metrology of the data set (level N0)
  od <- obs[nav_order(obs$track_id, obs$frame), ]
  same <- c(FALSE, od$track_id[-1] == od$track_id[-nrow(od)]) & c(FALSE, diff(od$frame) == 1L)
  ddx <- c(NA, abs(diff(od$x))); ddy <- c(NA, abs(diff(od$y)))
  qv <- c(ddx[same], ddy[same]); qv <- qv[qv > eps]
  mrow <- list(data.frame(quantity = "n0.quantization_step", reference = "", value = if (length(qv)) min(qv) else NaN, unit = L, n = length(qv), stringsAsFactors = FALSE))
  q_ <- if (length(qv)) min(qv) else NaN; lat <- numeric(0)
  for (s in nav_sort(unique(od$subject_id))) {
    at <- od$subject_id == s; w <- c(ddx[same & at], ddy[same & at]); w <- w[w > eps]; v <- c(od$x[at], od$y[at]); lat[s] <- nav_recording_lattice(v, if (length(w)) min(w) else NaN, q_)
    mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.recording_lattice", reference = s, value = lat[[s]], unit = L, n = length(v), stringsAsFactors = FALSE)
  }
  qs <- unname(lat[od$subject_id]); qs[qs == 0] <- q_
  if (d3) {                                         # the spacing of the planes is a lattice of its own
    ddz <- c(NA, abs(diff(od$z))); w <- ddz[same]; w <- w[w > eps]; qz_ <- if (length(w)) min(w) else NaN; latz <- numeric(0)
    mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.quantization_step.z", reference = "", value = qz_, unit = L, n = length(w), stringsAsFactors = FALSE)
    for (s in nav_sort(unique(od$subject_id))) { at <- od$subject_id == s; w <- ddz[same & at]; w <- w[w > eps]; latz[s] <- nav_recording_lattice(od$z[at], if (length(w)) min(w) else NaN, qz_)
      mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.recording_lattice.z", reference = s, value = latz[[s]], unit = L, n = sum(at), stringsAsFactors = FALSE) }
    qsz <- unname(latz[od$subject_id]); qsz[qsz == 0] <- qz_; qsz[is.nan(qsz)] <- 0
  }
  for (role in nav_sort(unique(od$role[startsWith(od$role, "reference:")]))) {
    sel <- same & od$role == role; stp <- sqrt(ddx[sel]^2 + ddy[sel]^2); nm <- sub("^reference:", "", role); u_ <- sort(unique(qs[sel][is.finite(qs[sel])]))
    pc <- vapply(u_, function(u) { z <- stp[qs[sel] == u]; c(length(z), nav_chance_unmoved(sqrt(mean(z^2)), u)) }, numeric(2)); pc <- matrix(pc, nrow = 2); ok <- !is.nan(pc[2, ])
    chance <- if (any(ok)) sum((pc[1, ] * pc[2, ])[ok]) / sum(pc[1, ]) else NaN
    if (d3) {                                       # plane and z are unmoved together; the rows below are of the steps in space
      sz <- ddz[sel]; for (k in 1:2) mrow[[length(mrow) + 1L]] <- data.frame(quantity = paste0("n0.reference_jitter.rms_step_", c("plane", "z")[k]), reference = nm, value = if (length(stp)) sqrt(mean(list(stp, sz)[[k]]^2)) else NaN, unit = L, n = length(stp), stringsAsFactors = FALSE)
      k <- pc <- 0; fin <- is.finite(qs[sel])
      for (i in split(which(fin), paste(match(qs[sel], u_), match(qsz[sel], unique(qsz[sel])))[fin])) { c1 <- nav_chance_unmoved(sqrt(mean(stp[i]^2)), qs[sel][i[1]]); rz <- sqrt(mean(sz[i]^2))
        c2 <- if (rz <= eps) 1 else sqrt(nav_chance_unmoved(rz * sqrt(2), qsz[sel][i[1]])); k <- k + length(i); if (!is.nan(c1)) pc <- pc + length(i) * c1 * c2 }
      chance <- if (k > 0 && !is.nan(chance)) pc / k else NaN; stp <- sqrt(stp^2 + sz^2)
    }
    mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.reference_jitter.rms_step", reference = nm, value = if (length(stp)) sqrt(mean(stp^2)) else NaN, unit = L, n = length(stp), stringsAsFactors = FALSE)
    mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.reference_jitter.share_of_steps_moved", reference = nm, value = if (length(stp)) mean(stp > eps) else NaN, unit = "1", n = length(stp), stringsAsFactors = FALSE)
    mrow[[length(mrow) + 1L]] <- data.frame(quantity = "n0.reference_jitter.unmoved_by_chance", reference = nm, value = chance, unit = "1", n = length(stp), stringsAsFactors = FALSE)
  }
  mq <- function(q, ref, v, unit, n) mrow[[length(mrow) + 1L]] <<- data.frame(quantity = q, reference = ref, value = v, unit = unit, n = as.integer(n), stringsAsFactors = FALSE)
  pv <- function(v) mean((v - mean(v))^2)
  if (length(nshare)) for (nm in nav_sort(names(nshare))) { z_ <- nshare[[nm]]; mq("n0.reference_noise_share.range_rate", nm, if (nrow(z_) >= 2 && pv(z_[, 1]) > NAV_EPS2) pv(z_[, 2]) / pv(z_[, 1]) else NaN, "1", nrow(z_)) }
  fd_ <- nav_card_drift(obs, dt, AX); mq("n0.field_drift.rms_speed", "", fd_[1], LT, fd_[3]); mq("n0.field_drift.net_speed", "", fd_[2], LT, fd_[3])
  tg <- (c(NA, diff(od$frame))[c(FALSE, od$track_id[-1] == od$track_id[-nrow(od)]) & od$role == "tip"]); mq("n0.effective_temporal_resolution", "", if (length(tg)) 2 * dt * mean(tg) else NaN, Tm, length(tg))
  bind <- function(l) if (length(l)) do.call(rbind, l) else data.frame()
  S <- bind(steps); R <- bind(sref); M <- bind(met)
  if (nrow(S)) S <- S[nav_order(S$track_id, S$epoch, S$frame0), ]
  if (nrow(R)) R <- R[nav_order(R$track_id, R$epoch, R$reference, R$frame0), ]
  M <- M[nav_order(M$track_id, M$epoch, M$reference, M$metric), ]
  U <- bind(umet); if (nrow(U)) U <- U[nav_order(U$unit_id, U$epoch, U$reference, U$metric), ]
  Q <- bind(mrow); Q <- Q[nav_order(Q$quantity, Q$reference), ]
  Fd <- bind(fmet); if (nrow(Fd)) Fd <- Fd[nav_order(Fd$subject_id, Fd$epoch, Fd$reference, Fd$metric), ]
  Cv <- bind(curves); if (nrow(Cv)) Cv <- Cv[nav_order(Cv$track_id, Cv$epoch, Cv$curve, Cv$lag), ]
  Dd <- bind(dl)
  if (nrow(Dd)) {
    Dd$count <- 1L; Dd <- stats::aggregate(count ~ subject_id + epoch + reference + distribution + bin + data_kind, Dd, sum)
    b <- Dd$bin; nm <- Dd$distribution; isl <- startsWith(nm, "n5.displacement"); isr <- nm == "n1.range_rate"; isg <- nm == "n0.gap_length_spectrum"
    Dd$lower <- ifelse(isl, b * NAV_BIN_L, ifelse(isr, b * NAV_BIN_L / dt, ifelse(isg, b, -pi + b * NAV_BIN_A)))
    Dd$upper <- ifelse(isl, (b + 1) * NAV_BIN_L, ifelse(isr, (b + 1) * NAV_BIN_L / dt, ifelse(isg, b, -pi + (b + 1) * NAV_BIN_A)))
    Dd$unit <- ifelse(isl, L, ifelse(isr, LT, ifelse(isg, "frame", "rad"))); Dd$dataset_id <- dsid; Dd$count <- as.integer(Dd$count)
    Dd <- Dd[nav_order(Dd$subject_id, Dd$epoch, Dd$reference, Dd$distribution, Dd$bin), c("dataset_id", "subject_id", "epoch", "reference", "distribution", "bin", "lower", "upper", "count", "unit", "data_kind")]
  }
  St <- data.frame(quantity = c(sprintf("mrg32k3a.draw%d", 1:3), "normal.two_sided.z1", "student_t.two_sided.t2_df2"),
                   value = c(nav_mrg32k3a(rep(NAV_RNG_SEED, 6), 3) * NAV_MRG_NORM, 2 * stats::pnorm(-1), 2 * stats::pt(-2, 2)), stringsAsFactors = FALSE)
  inf <- if (summaries) nav_infer(list(list(M, "track"), list(U, "unit"), list(Fd, "subject")), ds$subjects, ds$acq$contrasts) else list(summaries = data.frame(), contrasts = data.frame())
  list(summaries = inf$summaries, contrasts = inf$contrasts, steps = S, steps_reference = R, track_metrics_long = M, unit_metrics_long = U, metrology = Q, field_metrics_long = Fd, curves = Cv, distributions = Dd, selftest = St)
}

nav_write <- function(res, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (k in names(res)) {
    d <- res[[k]]
    if (!nrow(d)) { writeLines("", file.path(out, paste0(k, ".csv"))); next }
    nav_csv_write(d, file.path(out, paste0(k, ".csv")))
  }
}

NAV_EPS2 <- NAV_EPS_ZERO^2   # a second moment at or below this counts as zero
NAV_GRID <- 2           # side of a grid cell, in length units
NAV_MAX_LAG <- 20L      # largest lag of the curves, in frames
NAV_HALF <- 0.5         # coverage fraction of the surveillance time
NAV_BIN_L <- 0.5        # bin width of the distributions of lengths, in length units
NAV_BIN_A <- pi / 12    # bin width of the distributions of angles
NAV_DIST_LAGS <- c(1L, 5L, 10L)
NAV_RNG_SEED <- 12345   # seed of the generator of the sign-flip null
NAV_NULL_B <- 999L      # sign patterns of the Monte Carlo null
NAV_EXACT_MAX <- 10L    # up to this many increments the null enumerates every sign pattern
NAV_MRG_NORM <- 2.328306549295727688e-10

# L'Ecuyer's combined multiple recursive generator in exact double arithmetic: the integer in (0, m1] of each of n draws.
nav_mrg32k3a <- function(seed, n) {
  m1 <- 4294967087; m2 <- 4294944443
  s10 <- seed[1]; s11 <- seed[2]; s12 <- seed[3]; s20 <- seed[4]; s21 <- seed[5]; s22 <- seed[6]
  out <- numeric(n)
  for (i in seq_len(n)) {
    p1 <- 1403580 * s11 - 810728 * s10; p1 <- p1 - trunc(p1 / m1) * m1; if (p1 < 0) p1 <- p1 + m1
    s10 <- s11; s11 <- s12; s12 <- p1
    p2 <- 527612 * s22 - 1370589 * s20; p2 <- p2 - trunc(p2 / m2) * m2; if (p2 < 0) p2 <- p2 + m2
    s20 <- s21; s21 <- s22; s22 <- p2
    out[i] <- if (p1 > p2) p1 - p2 else p1 - p2 + m1
  }
  out
}
nav_signs_cache <- new.env()
# Sign patterns of the null: all 2^n when n <= NAV_EXACT_MAX, else NAV_NULL_B patterns from bits 8 to 31 of successive draws, row by row.
nav_sign_patterns <- function(n) {
  key <- as.character(n)
  if (is.null(nav_signs_cache[[key]])) {
    if (n <= NAV_EXACT_MAX) { k <- 0:(2^n - 1); S <- matrix(unlist(lapply(0:(n - 1), function(j) ifelse(floor(k / 2^j) %% 2 == 1, 1, -1))), nrow = 2^n) }
    else {
      s <- NAV_RNG_SEED; D <- nav_mrg32k3a(c(s + n, s, s, s, s + n, s), 20 + ceiling(NAV_NULL_B * n / 24))[-(1:20)]
      i <- 0:(NAV_NULL_B * n - 1); S <- matrix(ifelse(floor(D[i %/% 24 + 1] / 2^(8 + i %% 24)) %% 2 == 1, 1, -1), nrow = NAV_NULL_B, byrow = TRUE)
    }
    assign(key, S, envir = nav_signs_cache)
  }
  nav_signs_cache[[key]]
}
# Record count, record asymmetry and maximum of the walks made by flipping the signs of the increments.
nav_signflip_null <- function(inc, eps) {
  S <- nav_sign_patterns(length(inc)); B <- nrow(S)
  y <- numeric(B); mx <- numeric(B); mn <- numeric(B); rmax <- rep(1, B); rmin <- rep(1, B)
  for (j in seq_along(inc)) { y <- y + S[, j] * inc[j]; rmax <- rmax + (y > mx + eps); rmin <- rmin + (y < mn - eps); mx <- pmax(mx, y); mn <- pmin(mn, y) }
  list(rec = rmax + rmin, asym = rmin - rmax, mx = mx)
}

nav_hull <- function(x, y) {
  o <- order(x, y); px <- x[o]; py <- y[o]
  keep <- !duplicated(cbind(px, py)); px <- px[keep]; py <- py[keep]; n <- length(px)
  if (n == 1) return(c(0, 0))
  cr <- function(o1, a, b) (px[a] - px[o1]) * (py[b] - py[o1]) - (py[a] - py[o1]) * (px[b] - px[o1])
  chain <- function(ix) { h <- integer(0)
    for (q in ix) { while (length(h) >= 2 && cr(h[length(h) - 1L], h[length(h)], q) <= 0) h <- h[-length(h)]; h <- c(h, q) }
    h }
  lo <- chain(seq_len(n)); up <- chain(rev(seq_len(n)))
  h <- c(lo[-length(lo)], up[-length(up)])
  if (length(h) == 2) return(c(0, 2 * sqrt((px[h[2]] - px[h[1]])^2 + (py[h[2]] - py[h[1]])^2)))
  area <- 0; per <- 0; m <- length(h)
  for (i in seq_len(m)) { a <- h[i]; b <- h[if (i == m) 1L else i + 1L]
    area <- area + px[a] * py[b] - py[a] * px[b]; per <- per + sqrt((px[b] - px[a])^2 + (py[b] - py[a])^2) }
  c(abs(area) / 2, per)
}

# lengths of maximal runs of equal values; a run also ends where chain_start is TRUE
nav_runs <- function(flags, chain_start) {
  out <- list(); i <- 1L; n <- length(flags)
  while (i <= n) { j <- i
    while (j + 1L <= n && flags[j + 1L] == flags[i] && !chain_start[j + 1L]) j <- j + 1L
    k <- as.character(flags[i]); out[[k]] <- c(out[[k]], j - i + 1L); i <- j + 1L }
  out
}

# ------------------------------------------------------------------ summaries and contrasts between groups
NAV_BOOT_B <- 999L; NAV_PERM_B <- 999L; NAV_PERM_EXACT_MAX <- 10000
nav_idx_cache <- new.env()
nav_boot_indices <- function(n, stream) {
  key <- paste("b", n, stream)
  if (is.null(nav_idx_cache[[key]])) { s <- NAV_RNG_SEED
    D <- nav_mrg32k3a(c(s, s + n, s + stream, s + 1, s, s + n), 20 + NAV_BOOT_B * n)[-(1:20)]
    assign(key, matrix(D %% n + 1, nrow = NAV_BOOT_B, byrow = TRUE), envir = nav_idx_cache) }
  nav_idx_cache[[key]]
}
nav_perm_indices <- function(N) {
  key <- paste("p", N)
  if (is.null(nav_idx_cache[[key]])) { s <- NAV_RNG_SEED
    D <- nav_mrg32k3a(c(s + 2, s, s + N, s + N, s, s), 20 + NAV_PERM_B * (N - 1))[-(1:20)]
    P <- matrix(0L, NAV_PERM_B, N); k <- 0L
    for (b in seq_len(NAV_PERM_B)) { p <- seq_len(N)
      for (i in (N - 1):1) { k <- k + 1L; j <- D[k] %% (i + 1); t <- p[i + 1]; p[i + 1] <- p[j + 1]; p[j + 1] <- t }
      P[b, ] <- p }
    assign(key, P, envir = nav_idx_cache) }
  nav_idx_cache[[key]]
}
nav_qtl <- function(s, p) { h <- (length(s) - 1) * p; lo <- floor(h); hi <- min(lo + 1, length(s) - 1); s[lo + 1] + (h - lo) * (s[hi + 1] - s[lo + 1]) }
nav_boot_ci <- function(v) {
  if (length(v) < 3) return(c(NaN, NaN))
  m <- sort(rowMeans(matrix(v[nav_boot_indices(length(v), 0)], nrow = NAV_BOOT_B))); c(nav_qtl(m, 0.05), nav_qtl(m, 0.95))
}
nav_rowvar <- function(A) rowSums((A - rowMeans(A))^2) / (ncol(A) - 1)
nav_contrast_pairs <- function(gs, contrasts = NULL) {
  # index pairs (first, second) among the groups present; every pair with no declared contrasts, else the declared ones only
  if (is.null(contrasts) || !NROW(contrasts)) {
    if (length(gs) < 2) return(list())
    out <- list(); for (ia in 1:(length(gs) - 1L)) for (ib in (ia + 1L):length(gs)) out[[length(out) + 1L]] <- c(ia, ib); return(out)
  }
  out <- list()
  for (k in seq_len(NROW(contrasts))) { f <- contrasts$first[k]; s <- contrasts$second[k]
    if (f %in% gs && s %in% gs) out[[length(out) + 1L]] <- c(match(f, gs), match(s, gs)) }
  out
}
nav_check_contrasts <- function(contrasts, groups) {
  if (is.null(contrasts) || !NROW(contrasts)) return(invisible(NULL))
  for (k in seq_len(NROW(contrasts))) { f <- contrasts$first[k]; s <- contrasts$second[k]
    if (!(f %in% groups) || !(s %in% groups) || f == s) stop(sprintf("declared contrast %s minus %s names a group that is absent or one group twice", s, f)) }
}
nav_infer <- function(tables, subjects, contrasts = NULL) {
  gcol <- setdiff(names(subjects), c("dataset_id", "subject_id"))[1]
  grp <- stats::setNames(as.character(subjects[[gcol]]), subjects$subject_id)
  gorder <- unique(unname(grp))   # groups in the order of the subjects table; a contrast is later minus earlier
  if (!is.null(contrasts) && !is.data.frame(contrasts)) contrasts <- do.call(rbind, lapply(contrasts, as.data.frame, stringsAsFactors = FALSE))
  nav_check_contrasts(contrasts, gorder)
  srow <- list(); crow <- list()
  for (tb in tables) {
    T_ <- tb[[1]]; uname <- tb[[2]]; if (!nrow(T_)) next
    T_$g <- grp[as.character(T_$subject_id)]; T_ <- T_[!is.na(T_$g), ]
    for (ix in split(seq_len(nrow(T_)), list(T_$epoch, T_$reference, T_$metric), drop = TRUE)) {
      z <- T_[ix, ]; ep <- z$epoch[1]; rf <- z$reference[1]; met <- z$metric[1]; un <- z$unit[1]; kind <- z$data_kind[1]
      gs <- gorder[gorder %in% unique(z$g)]; vv <- list()
      for (g in gs) { raw <- z$value[z$g == g]; v <- sort(raw[!is.nan(raw)]); vv[[g]] <- v; n <- length(v); ci <- nav_boot_ci(v)
        srow[[length(srow) + 1L]] <- data.frame(group = g, epoch = ep, reference = rf, metric = met, unit = un, n_tracks = n, n_missing = length(raw) - n,
          mean = if (n) mean(v) else NaN, sd = if (n > 1) stats::sd(v) else NaN, median = if (n) nav_qtl(v, 0.5) else NaN, q25 = if (n) nav_qtl(v, 0.25) else NaN,
          q75 = if (n) nav_qtl(v, 0.75) else NaN, ci90_low = ci[1], ci90_high = ci[2], unit_of_inference = uname, data_kind = kind, stringsAsFactors = FALSE) }
      for (pr in nav_contrast_pairs(gs, contrasts)) { ia <- pr[1]; ib <- pr[2]
        a <- vv[[gs[ia]]]; b <- vv[[gs[ib]]]; n1 <- length(a); n2 <- length(b); if (n1 < 3 || n2 < 3) next
        pool <- sort(c(a, b)); N <- n1 + n2; tot <- sum(pool); thr <- 1e-9 * max(1, abs(tot / N)); J_ <- 1 - 3 / (4 * (N - 2) - 1)
        d <- mean(b) - mean(a); sp_ <- sqrt(((n1 - 1) * stats::var(a) + (n2 - 1) * stats::var(b)) / (N - 2)); gh <- if (sp_ > thr) J_ * d / sp_ else NaN
        A <- matrix(a[nav_boot_indices(n1, 0)], nrow = NAV_BOOT_B); Bm <- matrix(b[nav_boot_indices(n2, 1)], nrow = NAV_BOOT_B)
        db <- rowMeans(Bm) - rowMeans(A); sb <- sqrt(((n1 - 1) * nav_rowvar(A) + (n2 - 1) * nav_rowvar(Bm)) / (N - 2))
        gb <- sort((J_ * db / sb)[sb > thr]); db <- sort(db)
        tol <- 1e-9 * max(1e-300, mean(abs(pool))); ncomb <- choose(N, n1)
        if (ncomb <= NAV_PERM_EXACT_MAX) { sa <- colSums(matrix(pool[utils::combn(N, n1)], nrow = n1)); kindn <- "exact"; nrel <- ncomb
          cnt <- sum(abs((tot - sa) / n2 - sa / n1) >= abs(d) - tol); pp <- cnt / ncomb; fl <- (if (n1 == n2) 2 else 1) / ncomb
        } else { sa <- rowSums(matrix(pool[nav_perm_indices(N)[, 1:n1]], nrow = NAV_PERM_B)); kindn <- "monte_carlo"; nrel <- NAV_PERM_B
          cnt <- sum(abs((tot - sa) / n2 - sa / n1) >= abs(d) - tol); pp <- (1 + cnt) / (NAV_PERM_B + 1); fl <- 1 / (NAV_PERM_B + 1) }
        Fa <- findInterval(pool, a) / n1; Fb <- findInterval(pool, b) / n2; w1 <- sum(abs(Fa - Fb)[-N] * diff(pool))
        crow[[length(crow) + 1L]] <- data.frame(contrast = paste(gs[ib], "minus", gs[ia]), epoch = ep, reference = rf, metric = met, unit = un, n_first = n1, n_second = n2,
          difference = d, difference_ci90_low = nav_qtl(db, 0.05), difference_ci90_high = nav_qtl(db, 0.95), hedges_g = gh,
          g_ci90_low = if (length(gb)) nav_qtl(gb, 0.05) else NaN, g_ci90_high = if (length(gb)) nav_qtl(gb, 0.95) else NaN,
          median_difference = nav_qtl(b, 0.5) - nav_qtl(a, 0.5), wasserstein_1 = w1, permutation_p = pp, p_floor = fl, relabellings = as.integer(nrel), null_kind = kindn,
          unit_of_inference = uname, data_kind = kind, stringsAsFactors = FALSE)
      }
    }
  }
  bind <- function(l) if (length(l)) do.call(rbind, l) else data.frame()
  S <- bind(srow); C <- bind(crow)
  if (nrow(S)) { S$n_tracks <- as.integer(S$n_tracks); S$n_missing <- as.integer(S$n_missing); S <- S[nav_order(S$unit_of_inference, S$group, S$epoch, S$reference, S$metric), ] }
  if (nrow(C)) { C$n_first <- as.integer(C$n_first); C$n_second <- as.integer(C$n_second); C <- C[nav_order(C$unit_of_inference, C$contrast, C$epoch, C$reference, C$metric), ] }
  list(summaries = S, contrasts = C)
}

# ------------------------------------------------------------------ the instrument twin (see python/ephemeris_nav/twin.py for the definition)
nav_twin <- function(ds, params = list()) {
  old <- nav_collate(); on.exit(Sys.setlocale("LC_COLLATE", old))
  d3 <- nav_ndim(ds$acq) == 3L; known <- list(frame_step = 1, sigma = 0, sigma_reference = NULL, quantum = 0, p_gap = 0, seed = 12345, replicate = 0)
  if (d3) known <- c(known, list(sigma_z = NULL, sigma_z_reference = NULL, quantum_z = 0))      # without a sigma_z the error of z is that of the plane
  odd <- setdiff(names(params), names(known)); if (length(odd)) stop("the instrument twin has no parameter ", paste(nav_sort(odd), collapse = ", "), "; it has ", paste(names(known), collapse = ", "), call. = FALSE)
  p <- utils::modifyList(known, params)
  k <- as.integer(p$frame_step); s <- as.numeric(p$seed); r <- as.numeric(p$replicate)
  sig_t <- as.numeric(p$sigma); sig_r <- if (is.null(p$sigma_reference)) sig_t else as.numeric(p$sigma_reference)
  many <- is.list(p$quantum); pg <- as.numeric(p$p_gap)
  if (d3) { zt <- if (is.null(p[["sigma_z"]])) sig_t else as.numeric(p[["sigma_z"]]); zr <- if (!is.null(p[["sigma_z_reference"]])) as.numeric(p[["sigma_z_reference"]]) else if (is.null(p[["sigma_reference"]])) zt else sig_r; manyz <- is.list(p$quantum_z) }
  nu <- if (d3) 5 else 3                            # draws per mark: two more for z
  obs <- ds$obs; f0 <- min(obs$frame); out <- list()
  ids <- nav_sort(unique(obs$track_id))
  for (i in seq_along(ids)) {
    g <- obs[obs$track_id == ids[i], , drop = FALSE]; g <- g[order(g$frame), , drop = FALSE]; g <- g[(g$frame - f0) %% k == 0, , drop = FALSE]
    if (!nrow(g)) next
    q <- if (many) { z <- p$quantum[[g$subject_id[1]]]; if (is.null(z)) 0 else as.numeric(z) } else as.numeric(p$quantum)
    u <- nav_mrg32k3a(c(s + r, s + i, s, s + 7, s + r, s + i), 20 + nu * nrow(g))[-(1:20)] * NAV_MRG_NORM
    u1 <- u[seq(1, by = nu, length.out = nrow(g))]; u2 <- u[seq(2, by = nu, length.out = nrow(g))]; u3 <- u[seq(3, by = nu, length.out = nrow(g))]
    rad <- sqrt(-2 * log(u1)); sd <- ifelse(g$role == "tip", sig_t, sig_r)
    x <- g$x + sd * rad * cos(2 * pi * u2); y <- g$y + sd * rad * sin(2 * pi * u2)
    if (q > 0) { x <- q * floor(x / q + 0.5); y <- q * floor(y / q + 0.5) }
    if (d3) { u4 <- u[seq(4, by = nu, length.out = nrow(g))]; u5 <- u[seq(5, by = nu, length.out = nrow(g))]; z <- g$z + ifelse(g$role == "tip", zt, zr) * sqrt(-2 * log(u4)) * cos(2 * pi * u5)
      qk <- if (manyz) { w <- p$quantum_z[[g$subject_id[1]]]; if (is.null(w)) 0 else as.numeric(w) } else as.numeric(p$quantum_z); g$z <- if (qk > 0) qk * floor(z / qk + 0.5) else z }
    g$x <- x; g$y <- y; g$frame <- as.integer(f0 + (g$frame - f0) %/% k); g$data_kind <- "in_silico"
    out[[length(out) + 1L]] <- g[!(g$role == "tip" & u3 < pg), , drop = FALSE]
  }
  o <- if (length(out)) do.call(rbind, out) else obs[0, ]
  ev <- ds$events
  if (!is.null(ev) && nrow(ev)) ev$frame <- as.integer(f0 + ceiling((ev$frame - f0) / k))
  acq <- ds$acq; acq$frame_interval <- as.numeric(acq$frame_interval) * k; acq$data_kind <- "in_silico"
  acq$twin <- list(frame_step = k, sigma = sig_t, sigma_reference = sig_r, quantum = p$quantum, p_gap = pg, seed = s, replicate = r)
  if (d3) acq$twin <- c(acq$twin, list(sigma_z = zt, sigma_z_reference = zr, quantum_z = p$quantum_z))
  list(obs = o, tracks = ds$tracks, subjects = ds$subjects, events = ev, acq = acq)
}
nav_twin_write <- function(tw, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  nav_csv_write(tw$obs, file.path(out, "observations.csv")); nav_csv_write(tw$tracks, file.path(out, "tracks.csv")); nav_csv_write(tw$subjects, file.path(out, "subjects.csv"))
  if (!is.null(tw$events) && nrow(tw$events)) nav_csv_write(tw$events, file.path(out, "events.csv"))
  con <- file(file.path(out, "acquisition.json"), "wb"); on.exit(close(con)); writeLines(enc2utf8(jsonlite::toJSON(tw$acq, auto_unbox = TRUE, digits = NA, null = "null")), con, useBytes = TRUE)
}

# ------------------------------------------------------------------ the landscape (level N7) and the response radius
# Definitions in python/ephemeris_nav/landscape.py; the same bands, minimum counts, generator streams and quantiles.
NAV_BIN_D2 <- 10; NAV_BIN_D1 <- 2; NAV_BIN_U <- 1; NAV_MIN_STEPS <- 50L; NAV_A_MIN_SHARE <- 0.10
nav_boot_mean_by_track <- function(vals, tracks) {
  ut <- nav_sort(unique(tracks)); if (length(ut) < 3) return(c(NaN, NaN))
  inv <- match(tracks, ut); s <- vapply(seq_along(ut), function(i) sum(vals[inv == i]), 0); n <- tabulate(inv, length(ut))
  B <- nav_boot_indices(length(ut), 2)
  m <- sort(rowSums(matrix(s[B], nrow = NAV_BOOT_B)) / rowSums(matrix(n[B], nrow = NAV_BOOT_B)))
  c(nav_qtl(m, 0.05), nav_qtl(m, 0.95))
}
nav_landscape <- function(ds, res) {
  SR <- res$steps_reference; dt <- as.numeric(ds$acq$frame_interval); empty <- data.frame()
  out <- list(landscape_fields = empty, landscape_potential = empty, landscape_tracks = empty, response_radius = empty)
  if (!nrow(SR)) return(out)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  tips <- ds$tracks[ds$tracks$role == "tip", c("track_id", "subject_id", "unit_id")]
  tips$group <- as.character(ds$subjects[[gcol]][match(tips$subject_id, ds$subjects$subject_id)])
  kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  X <- SR; X$group <- tips$group[match(X$track_id, tips$track_id)]; X <- X[!is.na(X$group), ]
  ord <- function(...) nav_order(...)
  # fields
  fr <- list(); keys <- unique(X[, c("group", "epoch", "reference")]); keys <- keys[ord(keys$group, keys$epoch, keys$reference), , drop = FALSE]
  for (i in seq_len(nrow(keys))) {
    z <- X[X$group == keys$group[i] & X$epoch == keys$epoch[i] & X$reference == keys$reference[i], ]
    w <- if (keys$reference[i] == "lesion") NAV_BIN_D2 else NAV_BIN_D1
    b <- floor(z$range0 / w); inc <- z$range1 - z$range0
    for (k in sort(unique(b))) {
      sel <- b == k; if (sum(sel) < NAV_MIN_STEPS) next
      v <- inc[sel] / dt; Fm <- mean(v); ci <- nav_boot_mean_by_track(v, z$track_id[sel])
      fr[[length(fr) + 1L]] <- data.frame(group = keys$group[i], epoch = keys$epoch[i], reference = keys$reference[i], bin = as.integer(k), range_low = k * w, range_high = (k + 1) * w,
        n_steps = sum(sel), n_tracks = length(unique(z$track_id[sel])), drift = Fm, drift_ci90_low = ci[1], drift_ci90_high = ci[2],
        diffusion = mean((inc[sel] - Fm * dt)^2) / (2 * dt), data_kind = kind, stringsAsFactors = FALSE)
    }
  }
  F <- if (length(fr)) do.call(rbind, fr) else empty
  # potential
  pr <- list(); Z <- X[X$reference == "soma", ]; keys <- unique(Z[, c("group", "epoch")]); keys <- keys[ord(keys$group, keys$epoch), , drop = FALSE]
  for (i in seq_len(nrow(keys))) {
    z <- Z[Z$group == keys$group[i] & Z$epoch == keys$epoch[i], ]; b <- floor(z$range0 / NAV_BIN_U)
    u <- sort(unique(b)); cnt <- tabulate(match(b, u), length(u)); keep <- cnt >= 20
    if (!any(keep)) next
    U <- -log(cnt[keep] / max(cnt[keep]))
    pr[[length(pr) + 1L]] <- data.frame(group = keys$group[i], epoch = keys$epoch[i], reference = "soma", bin = as.integer(u[keep]), range_low = u[keep] * NAV_BIN_U,
      range_high = (u[keep] + 1) * NAV_BIN_U, n_steps = cnt[keep], potential = U, data_kind = kind, stringsAsFactors = FALSE)
  }
  P <- if (length(pr)) do.call(rbind, pr) else empty
  # tether, per track and epoch
  tr <- list(); Z <- SR[SR$reference == "soma", ]; Z <- Z[ord(Z$track_id, Z$epoch, Z$frame0), ]
  keys <- unique(Z[, c("track_id", "epoch")])
  for (i in seq_len(nrow(keys))) {
    g <- Z[Z$track_id == keys$track_id[i] & Z$epoch == keys$epoch[i], ]; n <- nrow(g); k <- NaN
    if (n >= 10) {
      a <- g$range0 - mean(g$range0); b <- g$range1 - mean(g$range1); den <- sqrt(sum(a * a) * sum(b * b))
      r1 <- if (den > NAV_EPS2) sum(a * b) / den else NaN
      rc <- if (!is.nan(r1)) r1 + (1 + 3 * r1) / n else NaN
      if (!is.nan(rc) && rc > 0 && rc < 1) k <- -log(rc) / dt
    }
    tp <- tips[match(keys$track_id[i], tips$track_id), ]
    base <- data.frame(track_id = keys$track_id[i], epoch = keys$epoch[i], reference = "soma", metric = c("n7.tether_stiffness", "n7.tether_relaxation_time"),
      value = c(k, if (!is.nan(k) && k > 0) 1 / k else NaN), unit = c(paste0("1/", ds$acq$time_unit), ds$acq$time_unit), n_steps = n,
      subject_id = tp$subject_id, unit_id = tp$unit_id, dataset_id = if (is.null(ds$acq$dataset_id)) "" else ds$acq$dataset_id, data_kind = kind, stringsAsFactors = FALSE)
    tr[[length(tr) + 1L]] <- base
  }
  Tt <- if (length(tr)) do.call(rbind, tr) else empty
  # minimum approach rate and response radius
  am <- if (!is.null(ds$acq$response_min_rate)) as.numeric(ds$acq$response_min_rate) else {
    M <- res$track_metrics_long; v <- M[M$metric == "n3.mean_speed" & M$reference == "", ]; a <- NaN
    for (ep in c("baseline", "all", "post")) { x <- v$value[v$epoch == ep & !is.nan(v$value)]; if (length(x)) { a <- NAV_A_MIN_SHARE * stats::median(x); break } }
    a }
  R <- empty
  if (nrow(F) && !is.nan(am)) {
    q <- F[F$reference == "lesion", ]; rr <- list(); keys <- unique(q[, c("group", "epoch")])
    if (nrow(keys)) { keys <- keys[ord(keys$group, keys$epoch), , drop = FALSE]
      for (i in seq_len(nrow(keys))) { z <- q[q$group == keys$group[i] & q$epoch == keys$epoch[i], ]; hit <- z[which(z$drift_ci90_high < -am), ]   # which(): a band without an interval (NaN) is not a hit
        rr[[length(rr) + 1L]] <- data.frame(group = keys$group[i], epoch = keys$epoch[i], reference = "lesion", response_radius = if (nrow(hit)) max(hit$range_high) else NaN,
          a_min = am, bins_reported = nrow(z), bins_approaching = nrow(hit), stringsAsFactors = FALSE) }
      R <- do.call(rbind, rr) }
  }
  list(landscape_fields = F, landscape_potential = P, landscape_tracks = Tt, response_radius = R)
}

# ------------------------------------------------------------------ rung 3: the mechanochemical tip (port of python/ephemeris_nav/mechanics.py)
NAV_MECH_MIN_STEPS <- 5L
NAV_MECH_GRID <- exp(seq(log(0.5), log(1000), length.out = 241))
NAV_MECH_BGRID <- seq(-0.5, 0.5, length.out = 401)
nav_mech_slope <- function(x, y) { xc <- x - mean(x); sxx <- sum(xc * xc); if (sxx > NAV_EPS2) sum(xc * (y - mean(y))) / sxx else NaN }
nav_mech_speed_aic <- function(r, v) {
  n <- length(v); if (n < 10) return(NULL)
  out <- list(constant = n * log(max(sum((v - mean(v))^2), 1e-300) / n) + 2)
  for (nm in c("hyperbolic", "exponential")) {
    best <- Inf
    for (L in NAV_MECH_GRID) { g <- if (nm == "hyperbolic") 1 / (1 + r / L) else exp(-r / L); a <- sum(v * g) / sum(g * g); best <- min(best, sum((v - a * g)^2)) }
    out[[nm]] <- n * log(max(best, 1e-300) / n) + 4
  }
  out
}
nav_mech_cat_aic <- function(r, e, dt) {
  if (length(e) < 10 || sum(e) == 0) return(NULL)
  ll <- function(b) { w <- exp(b * (r - mean(r))); a <- log(sum(e) / (sum(w) * dt)); lam <- exp(a) * w * dt; sum(e * log(lam) - lam) }
  l0 <- ll(0); lb <- max(vapply(NAV_MECH_BGRID, ll, 0))
  list(constant = -2 * l0 + 2, free = -2 * lb + 4)
}
nav_mechanics <- function(ds, res) {
  SR <- res$steps_reference; empty <- data.frame()
  if (!nrow(SR) || !any(SR$reference == "soma")) return(list(speed_length_tracks = empty, rung3_evidence = empty))
  dt <- as.numeric(ds$acq$frame_interval); kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  tips <- ds$tracks[ds$tracks$role == "tip", c("track_id", "subject_id", "unit_id")]
  tips$group <- as.character(ds$subjects[[gcol]][match(tips$subject_id, ds$subjects$subject_id)])
  z <- SR[SR$reference == "soma", ]; z <- z[nav_order(z$track_id, z$epoch, z$frame0), ]
  rows <- list(); key <- paste(z$track_id, z$epoch, sep = "\r")
  for (k in unique(key)) {
    g <- z[key == k, ]; floor_ <- min(min(g$range0), min(g$range1))
    inw <- g[g$radial_class == "inward", ]; sh <- if (nrow(inw)) mean(-inw$range_rate) * dt else 0
    far <- g[g$range0 > floor_ + sh, ]; out <- far[far$radial_class == "outward", ]; inn <- far[far$radial_class == "inward", ]
    bo <- if (nrow(out) >= NAV_MECH_MIN_STEPS && all(out$range0 > 0)) nav_mech_slope(log(out$range0), log(out$range_rate)) else NaN
    bi <- if (nrow(inn) >= NAV_MECH_MIN_STEPS && all(inn$range0 > 0)) nav_mech_slope(log(inn$range0), log(-inn$range_rate)) else NaN
    rows[[length(rows) + 1L]] <- data.frame(track_id = g$track_id[1], epoch = g$epoch[1], reference = "soma", metric = c("n17.speed_length_law.b_out", "n17.speed_length_law.b_in"),
                                            value = c(bo, bi), unit = "1", n_steps = c(nrow(out), nrow(inn)), stringsAsFactors = FALSE)
  }
  T_ <- do.call(rbind, rows); T_ <- T_[T_$track_id %in% tips$track_id, ]
  T_$subject_id <- tips$subject_id[match(T_$track_id, tips$track_id)]; T_$unit_id <- tips$unit_id[match(T_$track_id, tips$track_id)]
  T_$dataset_id <- if (is.null(ds$acq$dataset_id)) "" else ds$acq$dataset_id; T_$data_kind <- kind
  X <- z[z$track_id %in% tips$track_id, ]; X$group <- tips$group[match(X$track_id, tips$track_id)]
  erows <- list(); gk <- unique(X[, c("group", "epoch")]); gk <- gk[nav_order(gk$group, gk$epoch), , drop = FALSE]
  for (i in seq_len(nrow(gk))) {
    w <- X[X$group == gk$group[i] & X$epoch == gk$epoch[i], ]; w <- w[nav_order(w$track_id, w$epoch, w$frame0), ]
    out <- w[w$radial_class == "outward", ]; sp <- nav_mech_speed_aic(out$range0, out$range_rate)
    nx <- c(seq_len(nrow(w))[-1], NA); same <- !is.na(nx) & c(w$track_id[-1], NA) == w$track_id
    nf <- ifelse(same, c(w$frame0[-1], NA), NA); nc <- ifelse(same, c(w$radial_class[-1], NA), NA)
    isout <- w$radial_class == "outward" & !is.na(nf) & nf == w$frame0 + 1
    ev <- !is.na(nc) & nc == "inward" & isout
    ca <- nav_mech_cat_aic(w$range0[isout], as.numeric(ev[isout]), dt)
    if (is.null(sp) || is.null(ca)) next
    aic <- c(polymerisation = sp$constant + ca$constant, supply = sp$hyperbolic + ca$free, load = sp$exponential + ca$constant)
    m <- min(aic); wt <- exp(-(aic - m) / 2); wt <- wt / sum(wt)
    erows[[length(erows) + 1L]] <- data.frame(group = gk$group[i], epoch = gk$epoch[i], n_outward_steps = nrow(out), n_catastrophes = sum(ev),
      n_tracks = length(unique(w$track_id)), best = names(aic)[which.min(aic)], aic_polymerisation = aic[["polymerisation"]], aic_supply = aic[["supply"]],
      aic_load = aic[["load"]], weight_polymerisation = wt[["polymerisation"]], weight_supply = wt[["supply"]], weight_load = wt[["load"]], stringsAsFactors = FALSE)
  }
  E <- if (length(erows)) do.call(rbind, erows) else empty
  if (nrow(E)) { E$data_kind <- kind; E$causal_use <- "model-conditional: the three rung-3 variants" }
  list(speed_length_tracks = T_, rung3_evidence = E)
}
