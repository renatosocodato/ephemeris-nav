# Cards that need a target or a margin declared by the user: port of python/ephemeris_nav/declared.py (same tables in, same rows out).
nav_decl_km <- function(t, e) { s <- 1; for (v in sort(unique(t[e]))) { s <- s * (1 - sum(e & t == v) / sum(t >= v)); if (s <= 0.5 + 1e-12) return(v) }; NaN }
nav_decl_hull <- function(x, y) {
  o <- order(x, y); x <- x[o]; y <- y[o]; k <- !duplicated(cbind(x, y)); x <- x[k]; y <- y[k]; cr <- function(o, a, b) (x[a] - x[o]) * (y[b] - y[o]) - (y[a] - y[o]) * (x[b] - x[o]); out <- integer(0)
  for (q in list(seq_along(x), rev(seq_along(x)))) { h <- integer(0); for (i in q) { while (length(h) >= 2 && cr(h[length(h) - 1], h[length(h)], i) <= 0) h <- h[-length(h)]; h <- c(h, i) }; out <- c(out, h[-length(h)]) }
  cbind(x[out], y[out])
}
nav_decl_detection <- function(f, x, y, a, dt) {
  V <- nav_decl_hull(x, y); h <- a / 2; t <- (f - min(f)) * dt; end <- max(t); if (nrow(V) < 3 || end <= 0) return(c(NaN, NaN, 0))
  g <- function(v) (floor(min(v) / h):floor(max(v) / h) + 0.5) * h; G <- expand.grid(X = g(x), Y = g(y)); X <- G$X; Y <- G$Y; ok <- rep(TRUE, length(X)); m <- nrow(V)
  for (i in seq_len(m)) { p <- V[i, ]; q <- V[i %% m + 1, ]; ok <- ok & (q[1] - p[1]) * (Y - p[2]) - (q[2] - p[2]) * (X - p[1]) >= -1e-9 }
  X <- X[ok]; Y <- Y[ok]; if (length(X) < 10) return(c(NaN, NaN, length(X)))
  best <- rep(Inf, length(X)); for (i in seq_along(t)) { k <- (X - x[i])^2 + (Y - y[i])^2 <= a * a + 1e-9; best[k] <- pmin(best[k], t[i]) }
  c(mean(pmin(best, end)), mean(is.finite(best)), length(X))
}
# nav_decl_detection in space: a cubic lattice of side a / 2 in the volume of the hull, and a target is found within a ball of radius a.
nav_decl_detection3 <- function(f, P, a, dt) {
  H <- nav_hull3(P); h <- a / 2; t <- (f - min(f)) * dt; end <- max(t); if (is.null(H$N) || end <= 0) return(c(NaN, NaN, 0))
  g <- lapply(1:3, function(k) (floor(min(P[, k]) / h):floor(max(P[, k]) / h) + 0.5) * h); ny <- length(g[[2]]); nz <- length(g[[3]])
  T_ <- do.call(rbind, lapply(g[[1]], function(x) { G <- cbind(rep(x, ny * nz), rep(g[[2]], each = nz), rep(g[[3]], ny)); G[nav_row_max(tcrossprod(G, H$N) - rep(H$c, each = nrow(G))) <= 1e-9, , drop = FALSE] }))      # plane by plane
  if (nrow(T_) < 10) return(c(NaN, NaN, nrow(T_)))
  best <- rep(Inf, nrow(T_)); for (i in seq_along(t)) { k <- (T_[, 1] - P[i, 1])^2 + (T_[, 2] - P[i, 2])^2 + (T_[, 3] - P[i, 3])^2 <= a * a + 1e-9; best[k] <- pmin(best[k], t[i]) }
  c(mean(pmin(best, end)), mean(is.finite(best)), nrow(T_))
}
nav_equivalence <- function(C, acq) {
  D <- acq$declared; m <- D$equivalence_margin; if (is.null(m) || !nrow(C)) return(data.frame())
  one <- function(scale, mg, v, lo, hi) { k <- which(!is.na(mg) & !is.na(v) & !is.na(lo) & !is.na(hi)); if (!length(k)) return(NULL); mg <- mg[k]; lo <- lo[k]; hi <- hi[k]; i <- lo > -mg & hi < mg; b <- lo > mg | hi < -mg
    data.frame(C[k, c("contrast", "epoch", "reference", "metric", "unit_of_inference")], scale = scale, margin = mg, estimate = v[k], ci90_low = lo, ci90_high = hi, inside = as.integer(i), beyond = as.integer(b),
      reading = ifelse(i, "equivalent within the margin", ifelse(b, "beyond the margin", "not separated at this size")), reason = if (is.null(D$equivalence_reason)) "no reason declared" else D$equivalence_reason, data_kind = C$data_kind[k], stringsAsFactors = FALSE) }
  mm <- vapply(C$metric, function(k) if (is.null(m[[k]])) NA_real_ else as.numeric(m[[k]]), 0); gg <- rep(if (is.null(m[["hedges_g"]])) NA_real_ else as.numeric(m[["hedges_g"]]), nrow(C))
  r <- rbind(one("hedges_g", gg, C$hedges_g, C$g_ci90_low, C$g_ci90_high), one("difference", mm, C$difference, C$difference_ci90_low, C$difference_ci90_high)); if (is.null(r)) data.frame() else r
}
nav_declared <- function(ds, res) {
  A <- ds$acq; D <- A$declared; R <- res$steps_reference; dt <- as.numeric(A$frame_interval); Tm <- A$time_unit; kind <- if (is.null(A$data_kind)) "empirical" else A$data_kind; e0 <- data.frame()
  out <- list(declared_tracks = e0, declared_units = e0, declared_groups = e0, equivalence = nav_equivalence(res$contrasts, A)); if (is.null(D)) return(out)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]; sg <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id); so <- function(v) sort(unique(as.character(v)), method = "radix")
  tp <- ds$tracks[ds$tracks$role == "tip" & ds$tracks$subject_id %in% names(sg), ]; ts <- stats::setNames(tp$subject_id, tp$track_id); tu <- stats::setNames(tp$unit_id, tp$track_id); G <- list()
  grp <- function(g, ep, ref, metric, v, ci, unit, n, of, what) G[[length(G) + 1L]] <<- data.frame(group = g, epoch = ep, reference = ref, metric = metric, value = v, ci90_low = ci[1], ci90_high = ci[2], unit = unit, n = as.integer(n), n_of = of,
    data_kind = kind, causal_use = paste("conditional on the declared", what), stringsAsFactors = FALSE)
  rad <- D$target_radius
  if (!is.null(rad) && nrow(R)) { Z <- R[R$reference %in% names(rad) & R$track_id %in% names(ts), ]
    P <- do.call(rbind, lapply(split(Z, paste(Z$track_id, Z$epoch, Z$reference, sep = "\r")), function(z) { r <- as.numeric(rad[[z$reference[1]]]); z <- z[order(z$frame0), ]; f <- sort(unique(c(z$frame0, z$frame0 + 1))); d <- numeric(length(f)); d[match(z$frame0, f)] <- z$range0
      d[match(z$frame0 + 1, f)] <- z$range1; h <- which(d <= r + 1e-9); st <- if (length(h) && h[1] == 1) "inside at start" else if (length(h)) "captured" else "censored"; t <- z$track_id[1]
      data.frame(track_id = t, epoch = z$epoch[1], reference = z$reference[1], target_radius = r, first_passage_time = if (st == "captured") (f[h[1]] - f[1]) * dt else NaN, follow_up = (f[length(f)] - f[1]) * dt, status = st, unit = Tm,
        group = unname(sg[ts[t]]), subject_id = unname(ts[t]), unit_id = unname(tu[t]), data_kind = kind, stringsAsFactors = FALSE) }))
    if (!is.null(P)) { out$declared_tracks <- P; for (z in split(P, paste(P$group, P$epoch, P$reference, sep = "\r"))) { g <- z[1, ]; z <- z[z$status != "inside at start", ]; e <- z$status == "captured"; t <- ifelse(e, z$first_passage_time, z$follow_up)
      grp(g$group, g$epoch, g$reference, "n6.capture_probability", if (length(e)) mean(e) else NaN, nav_boot_ci(sort(as.numeric(e))), "1", length(e), "tracks", "target radius")
      grp(g$group, g$epoch, g$reference, "n6.first_passage_time.median", nav_decl_km(t, e), c(NaN, NaN), Tm, length(e), "tracks", "target radius") } } }
  if (!is.null(D$detection_radius)) { a <- as.numeric(D$detection_radius); O <- ds$obs[ds$obs$track_id %in% names(ts), ]; rows <- list()
    for (u in so(O$unit_id)) { z <- O[O$unit_id == u, ]; s <- z$subject_id[1]
      for (ep in nav_epochs(ds, s)) { q <- z[z$frame >= ep[[2]] & z$frame <= ep[[3]], ]; if (nrow(q) < 3) next; d <- if (nav_ndim(A) == 3L) nav_decl_detection3(q$frame, cbind(q$x, q$y, q$z), a, dt) else nav_decl_detection(q$frame, q$x, q$y, a, dt)
        rows[[length(rows) + 1L]] <- data.frame(unit_id = u, epoch = ep[[1]], detection_radius = a, detection_time = d[1], share_found = d[2], targets = as.integer(d[3]), follow_up = (max(q$frame) - min(q$frame)) * dt, unit = Tm, group = unname(sg[s]), subject_id = s, data_kind = kind, stringsAsFactors = FALSE) } }
    P <- do.call(rbind, rows)
    if (!is.null(P)) { out$declared_units <- P; for (z in split(P, paste(P$group, P$epoch, sep = "\r"))) for (k in 1:2) { v <- z[[c("detection_time", "share_found")[k]]]; v <- sort(v[!is.na(v)])
      grp(z$group[1], z$epoch[1], "", c("n18.detection_time.restricted_mean", "n18.detection_time.share_found")[k], if (length(v)) mean(v) else NaN, nav_boot_ci(v), c(Tm, "1")[k], length(v), "units", "detection radius") } } }
  if (length(G)) out$declared_groups <- do.call(rbind, G)
  out
}
