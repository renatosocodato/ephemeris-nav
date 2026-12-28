# Rung 7, filaments under the tip: port of python/ephemeris_nav/filaments.py (run: inversion of the emulator per group and epoch,
# with the bootstrap and the bootstrap-plus-residual intervals); the emulator is read from reference/recovery/rung7_emulator.json.
NAV_FIL_BOUNDS <- list(nu = c(0.3, 6), kc = c(0.05, 2), F = c(0.5, 12))
NAV_FIL_PARAMS <- c("nucleation_rate", "capping_rate", "load_force")
NAV_FIL_MIN_HALF <- 0.05
nav_fil_features <- function(L) { a <- L[, 1]; b <- L[, 2]; c <- L[, 3]; cbind(1, a, b, c, a * a, b * b, c * c, a * b, a * c, b * c) }
nav_fil_grid <- function() {
  g <- lapply(NAV_FIL_BOUNDS, function(r) seq(log(r[1]), log(r[2]), length.out = 41))
  G <- expand.grid(c = g[[3]], b = g[[2]], a = g[[1]]); as.matrix(G[, c("a", "b", "c")])
}
nav_fil_normals <- function(seed, n) {
  s <- NAV_RNG_SEED; m <- 2 * ceiling(n / 2)
  u <- nav_mrg32k3a(c(s, seed, s + 1, seed + 1, s + 2, seed + 2), 20 + m)[-(1:20)] * NAV_MRG_NORM
  u1 <- u[seq(1, m, 2)]; u2 <- u[seq(2, m, 2)]; rad <- sqrt(-2 * log(u1))
  as.numeric(rbind(rad * cos(2 * pi * u2), rad * sin(2 * pi * u2)))[seq_len(n)]
}
nav_fil_summaries_of <- function(V, idx, nk, floor_) {
  vapply(seq_len(nk), function(j) { v <- unlist(lapply(idx, function(i) V[[i]][[j]])); v <- v[is.finite(v)]
    if (length(v)) log(max(stats::median(v), 0) + floor_) else NaN }, 0)
}
nav_filaments <- function(ds, res, emulator_path, sigma = 0) {
  empty <- data.frame(); out0 <- list(filament_groups = empty)
  if (!file.exists(emulator_path)) return(out0)
  EM <- jsonlite::fromJSON(emulator_path, simplifyVector = FALSE)
  dt <- as.numeric(ds$acq$frame_interval)
  des <- EM$designs; fi <- vapply(des, function(e) as.numeric(e$frame_interval), 0); sg <- vapply(des, function(e) as.numeric(e$sigma), 0)
  o <- order(abs(fi - dt), abs(sg - sigma)); near <- c(fi[o[1]], sg[o[1]])
  pool <- des[fi == near[1] & sg == near[2]]
  cw <- vapply(pool, function(e) if (is.null(e$calibration_width)) 1 else as.numeric(e$calibration_width), 0)
  nd <- vapply(pool, function(e) as.numeric((if (is.null(e$summary_set)) "rates" else e$summary_set) != EM$default_summary_set), 0)
  em <- pool[[order(cw, nd)[1]]]
  set <- if (is.null(em$summary_set)) "rates" else em$summary_set; keys <- unlist(EM$summary_sets[[set]])
  coef <- do.call(rbind, lapply(em$coef, function(r) as.numeric(unlist(r)))); sc <- as.numeric(unlist(em$scale)); floor_ <- as.numeric(EM$floor)
  G <- nav_fil_grid(); P <- nav_fil_features(G) %*% coef
  invert <- function(y) { D <- sweep(P, 2, y); D <- sweep(D, 2, sc, "/")^2; D[, !is.finite(y)] <- 0; exp(G[which.min(rowSums(D)), ]) }
  M <- res$track_metrics_long; ref <- if (is.null(M$reference)) rep("", nrow(M)) else M$reference
  T_ <- M[M$metric %in% keys & (is.na(ref) | ref %in% c("", "soma")), ]
  if (!nrow(T_)) return(out0)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  T_$group <- as.character(ds$subjects[[gcol]][match(T_$subject_id, ds$subjects$subject_id)]); T_ <- T_[!is.na(T_$group), ]
  rows <- list(); gk <- unique(T_[, c("group", "epoch")]); gk <- gk[order(gk$group, gk$epoch, method = "radix"), , drop = FALSE]
  cal <- em$calibration
  for (i in seq_len(nrow(gk))) {
    z <- T_[T_$group == gk$group[i] & T_$epoch == gk$epoch[i], ]
    tids <- sort(unique(z$track_id), method = "radix"); nt <- length(tids)
    if (nt < 5) next
    V <- lapply(tids, function(t) lapply(keys, function(k) z$value[z$track_id == t & z$metric == k]))
    est <- invert(nav_fil_summaries_of(V, seq_len(nt), length(keys), floor_))
    B <- nav_boot_indices(nt, 7)[seq_len(min(200, NAV_BOOT_B)), , drop = FALSE]
    Z <- matrix(nav_fil_normals(7007, nrow(B) * length(sc)), nrow = nrow(B), byrow = TRUE)
    bs <- br <- matrix(NaN, nrow(B), 3)
    for (r in seq_len(nrow(B))) { y <- nav_fil_summaries_of(V, B[r, ], length(keys), floor_); bs[r, ] <- invert(y); br[r, ] <- invert(y + Z[r, ] * sc) }
    bs <- log(bs); br <- log(br)
    row <- data.frame(group = gk$group[i], epoch = gk$epoch[i], n_tracks = nt, emulator_frame_interval = as.numeric(em$frame_interval),
                      emulator_sigma = as.numeric(em$sigma), summary_set = set, stringsAsFactors = FALSE)
    for (j in 1:3) { k <- NAV_FIL_PARAMS[j]; a <- sort(bs[, j]); b <- sort(br[, j]); lo <- nav_qtl(b, 0.05); hi <- nav_qtl(b, 0.95)
      half <- max((hi - lo) / 2, NAV_FIL_MIN_HALF); f <- if (is.null(cal[[k]])) 1 else as.numeric(cal[[k]])
      row[[k]] <- est[j]; row[[paste0(k, "_ci90_low")]] <- est[j] * exp(-f * half); row[[paste0(k, "_ci90_high")]] <- est[j] * exp(f * half)
      row[[paste0(k, "_calibration_factor")]] <- f; row[[paste0(k, "_bootstrap_ci90_low")]] <- exp(nav_qtl(a, 0.05)); row[[paste0(k, "_bootstrap_ci90_high")]] <- exp(nav_qtl(a, 0.95)) }
    rows[[length(rows) + 1L]] <- row
  }
  if (!length(rows)) return(out0)
  Gt <- do.call(rbind, rows); Gt$data_kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  Gt$causal_use <- "filament parameters, conditional on the rung-7 model (Brownian ratchet, Poisson filament number) and its emulator; fixed kon, koff, delta, v_r"
  list(filament_groups = Gt)
}
