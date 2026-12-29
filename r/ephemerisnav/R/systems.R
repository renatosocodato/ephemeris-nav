# Cards of control, search and coverage: port of python/ephemeris_nav/systems.py (same tables in, same rows out).
NAV_SYS_LATTICE <- 80; NAV_SYS_NBOOT <- 200L; NAV_LTI <- "a linear time-invariant response to a step of the stimulus at the event"; NAV_LOOP <- "a proportional feedback on the range with one delay"
NAV_SEARCH <- "an intermittent search that detects only while paused, each pause at a new place"
nav_sys_basis <- function(n) { out <- list(); t <- seq_len(n) - 0.5
  for (d in 0:10) { u <- pmax(t - d, 0); for (a in c(0.5, 1, 2, 4, 8)) for (r in c(2, 4, 8, 16)) { A <- cbind(1 - exp(-u / a), exp(-u / (a * r)) - exp(-u / a)); out[[length(out) + 1L]] <- list(d = d, a = a, b = a * r, A = A, P = solve(crossprod(A), t(A))) } }; out }
nav_sys_lti <- function(y, B, dt) {
  yy <- sum(y^2); br <- Inf; best <- NULL; for (z in B) { c_ <- as.numeric(z$P %*% y); r <- sum((y - as.numeric(z$A %*% c_))^2); if (is.null(best) || r < br - 1e-9 * yy) { br <- r; best <- c(z, list(c = c_)) } }
  g <- best$c[1]; k <- best$c[2]; a <- best$a; b <- best$b; f <- 10^(-4 + 0.01 * (0:400)); s <- 2i * pi * f; H <- Mod(g / (1 + s * a) + k * (s * b / (1 + s * b) - s * a / (1 + s * a))); top <- max(H); w <- which(H >= top / sqrt(2)); i <- if (length(w)) max(w) - 1L else 0L; bw <- NaN
  if (i < 400 && top > 0) { h <- (H[i + 1] - top / sqrt(2)) / (H[i + 1] - H[i + 2]); bw <- 10^(-4 + 0.01 * (i + h)) / dt; if (f[i + 1] > 0.5) bw <- NaN }
  v <- as.numeric(best$A %*% best$c); pk <- v[which.max(abs(v))]; c(g, abs(g), bw, best$d * dt, if (abs(pk) > NAV_EPS_ZERO) g / pk else NaN, b * dt)
}
nav_sys_loop <- function(D, Y) {
  br <- NA; best <- c(NaN, NaN); my <- mean(Y)
  for (l in seq_len(ncol(D))) { a <- D[, l] - mean(D[, l]); s <- sum(a^2); if (s <= NAV_EPS2) next; k <- -sum(a * Y) / s; r <- sum((Y - my + k * a)^2); if (is.na(br) || r < br - 1e-9 * abs(br)) { br <- r; best <- c(k, l) } }
  best
}
nav_sys_connect3 <- function(P) {        # in space: the balls become one piece; their holes are not followed
  P <- nav_unique_rows(P); n <- nrow(P); if (n < 3) return(NaN)
  gap <- function(j) sqrt((P[, 1] - P[j, 1])^2 + (P[, 2] - P[j, 2])^2 + (P[, 3] - P[j, 3])^2); d <- gap(1); on <- rep(FALSE, n); on[1] <- TRUE; d[1] <- Inf; far <- 0
  for (i in seq_len(n - 1)) { j <- which.min(d); far <- max(far, d[j]); on[j] <- TRUE; d <- pmin(d, gap(j)); d[on] <- Inf }
  far / 2
}
nav_sys_holes <- function(x, y) {
  P <- unique(cbind(x, y)); P <- P[order(P[, 1], P[, 2]), , drop = FALSE]; n <- nrow(P); if (n < 3) return(list(r = NaN, h = NaN, H = matrix(0, 0, 2)))
  d <- sqrt((P[, 1] - P[1, 1])^2 + (P[, 2] - P[1, 2])^2); on <- rep(FALSE, n); on[1] <- TRUE; d[1] <- Inf; far <- 0
  for (i in seq_len(n - 1)) { j <- which.min(d); far <- max(far, d[j]); on[j] <- TRUE; d <- pmin(d, sqrt((P[, 1] - P[j, 1])^2 + (P[, 2] - P[j, 2])^2)); d[on] <- Inf }
  lo <- c(min(P[, 1]), min(P[, 2])); e <- c(max(P[, 1]), max(P[, 2])) - lo; h <- max(e) / NAV_SYS_LATTICE; m <- ceiling(e / h - 1e-9) + 1; nx <- m[1]; ny <- m[2]; X <- lo[1] + h * rep(0:(nx - 1), each = ny); Y <- lo[2] + h * rep(0:(ny - 1), nx); D <- rep(Inf, nx * ny)
  for (i in seq_len(n)) D <- pmin(D, (X - P[i, 1])^2 + (Y - P[i, 2])^2)
  D <- sqrt(D); o <- order(-D, method = "radix"); N <- nx * ny; out <- N + 1; par <- integer(N + 1); par[out] <- out; top <- c(D, Inf); H <- list()
  for (i in o) { par[i] <- i; a <- (i - 1) %/% ny; b <- (i - 1) %% ny; nb <- integer(0); for (u in -1:1) if (a + u >= 0 && a + u < nx) for (v in -1:1) if ((u != 0 || v != 0) && b + v >= 0 && b + v < ny) nb <- c(nb, (a + u) * ny + b + v + 1); if (a == 0 || a == nx - 1 || b == 0 || b == ny - 1) nb <- c(nb, out)
    for (j in nb) { if (par[j] == 0) next; p <- i; while (par[p] != p) { par[p] <- par[par[p]]; p <- par[p] }; q <- j; while (par[q] != q) { par[q] <- par[par[q]]; q <- par[q] }; if (p == q) next
      if (top[p] > top[q]) { w <- p; p <- q; q <- w }; if (top[p] - D[i] > 2 * h) H[[length(H) + 1L]] <- c(D[i], top[p]); par[p] <- q } }
  H <- if (length(H)) do.call(rbind, H) else matrix(0, 0, 2); H <- H[order(-round(H[, 2] - H[, 1], 6), round(H[, 1], 6)), , drop = FALSE]; list(r = far / 2, h = h, H = H)
}
nav_systems <- function(ds, res) {
  A <- ds$acq; S <- res$steps; R <- res$steps_reference; e0 <- data.frame(); if (!nrow(S)) return(list(system_groups = e0, system_curves = e0, system_units = e0, system_holes = e0))
  dt <- as.numeric(A$frame_interval); L <- A$length_unit; Tm <- A$time_unit; kind <- if (is.null(A$data_kind)) "empirical" else A$data_kind; so <- function(v) sort(unique(as.character(v)), method = "radix"); none <- c(NaN, NaN)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]; sg <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id); tp <- ds$tracks[ds$tracks$role == "tip" & ds$tracks$subject_id %in% names(sg), ]
  ts <- stats::setNames(tp$subject_id, tp$track_id); tu <- stats::setNames(tp$unit_id, tp$track_id); tg <- stats::setNames(unname(sg[tp$subject_id]), tp$track_id); G <- list(); C <- list(); U <- list(); Hs <- list()
  grp <- function(g, ep, ref, m, v, ci, unit, n, of, cause) { if (is.na(v)) ci <- none; G[[length(G) + 1L]] <<- data.frame(group = g, epoch = ep, reference = ref, metric = m, value = as.numeric(v), ci90_low = ci[1], ci90_high = ci[2], unit = unit, n = as.integer(n), n_of = of, data_kind = kind, causal_use = paste("conditional on", cause), stringsAsFactors = FALSE) }
  crv <- function(m, g, ep, lag, x, v, lo, hi, xu, u, n, cause) C[[length(C) + 1L]] <<- data.frame(metric = m, group = g, epoch = ep, lag = as.integer(lag), x = x, value = v, ci90_low = lo, ci90_high = hi, x_unit = xu, unit = u, n = as.integer(n), data_kind = kind, causal_use = paste("conditional on", cause), stringsAsFactors = FALSE)
  ci <- function(b) { b <- sort(b[is.finite(b)]); if (length(b)) c(nav_qtl(b, 0.05), nav_qtl(b, 0.95)) else none }
  S <- S[S$track_id %in% names(tg), ]; S$group <- unname(tg[S$track_id])
  for (g in so(S$group)) for (ep in so(S$epoch[S$group == g])) { z <- S[S$group == g & S$epoch == ep, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; p <- z$planar_speed == 0; n <- length(p); i <- seq_len(n - 1); e <- sum(z$track_id[i + 1] == z$track_id[i] & z$frame0[i + 1] == z$frame0[i] + 1 & !p[i] & p[i + 1])
    sh <- mean(p); ru <- if (e) sum(!p) * dt / e else NaN; k <- "n18.optimal_pause_fraction"; grp(g, ep, "", paste0(k, ".observed"), sh, none, "1", n, "steps", NAV_SEARCH); grp(g, ep, "", paste0(k, ".mean_run"), ru, none, Tm, n, "steps", NAV_SEARCH)
    grp(g, ep, "", paste0(k, ".detection_rate_if_best"), if (e && sh > 0) ((1 - sh) / sh)^2 / ru else NaN, none, paste0("1/", Tm), n, "steps", NAV_SEARCH); if (e) { x <- 10^(-1.5 + 0.25 * (0:12)) / dt; crv(k, g, ep, 0:12, x, 1 / (1 + sqrt(x * ru)), NaN, NaN, paste0("1/", Tm), "1", n, NAV_SEARCH) } }
  if (nrow(R)) { R <- R[R$track_id %in% names(tg) & R$reference == "lesion" & R$epoch == "post", ]; R$group <- unname(tg[R$track_id]); O <- ds$obs; les <- O[O$role == "reference:lesion", ]; les <- les[order(les$frame), ]; les <- les[!duplicated(les$subject_id), ]; Bc <- list()
    for (g in so(R$group)) { z <- R[R$group == g, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; W <- list(); XL <- list(); YL <- list(); own <- list()
      for (t in so(z$track_id)) { q <- z[z$track_id == t, ]; s <- ts[t]; ev <- nav_epochs(ds, s); D <- vapply(1:5, function(l) q$range0[match(q$frame0 - l, q$frame0)], numeric(nrow(q))); D <- matrix(D, ncol = 5); k <- stats::complete.cases(D); if (any(k)) { XL[[t]] <- D[k, , drop = FALSE]; YL[[t]] <- q$range_rate[k]; own[[t]] <- rep(t, sum(k)) }
        j <- match(s, les$subject_id); if (length(ev) < 2 || is.na(j)) next; f0 <- ev[[2]][[2]]; p <- O[O$track_id == t & O$frame < f0, ]; p <- p[order(p$frame), ]; h <- sqrt((p$x - les$x[j])^2 + (p$y - les$y[j])^2 + (if (nav_ndim(A) == 3L) (p$z - les$z[j])^2 else 0)); k <- which(diff(p$frame) == 1); if (length(k) >= 10) W[[length(W) + 1L]] <- list(f = q$frame0 - f0, v = -q$range_rate, b = -mean(h[k + 1] - h[k]) / dt) }
      n <- 0; while (length(W) && 2 * sum(vapply(W, function(w) n %in% w$f, NA)) >= length(W)) n <- n + 1
      if (length(W) >= 5 && n >= 20) { M <- t(vapply(W, function(w) w$v[match(0:(n - 1), w$f)] - w$b, numeric(n))); ok <- !is.na(M); M0 <- ifelse(ok, M, 0); m <- function(ix) colSums(M0[ix, , drop = FALSE]) / pmax(colSums(ok[ix, , drop = FALSE]), 1); nc <- as.character(n); if (is.null(Bc[[nc]])) Bc[[nc]] <- nav_sys_basis(n); B <- Bc[[nc]]
        y <- m(seq_len(nrow(M))); ix <- nav_boot_indices(nrow(M), 13)[seq_len(NAV_SYS_NBOOT), ]; e <- nav_sys_lti(y, B, dt); yb <- t(apply(ix, 1, m)); b <- t(apply(yb, 1, nav_sys_lti, B = B, dt = dt)); nm <- c("n19.control_gain.signed", "n19.control_gain", "n19.bandwidth", "n19.response_delay", "n19.integral_feedback_signature.steady_share", "n19.integral_feedback_signature.adaptation_time"); u <- c(paste0(L, "/", Tm), paste0(L, "/", Tm), paste0("1/", Tm), Tm, "1", Tm)
        for (j in 1:6) grp(g, "post", "lesion", nm[j], e[j], ci(b[, j]), u[j], nrow(M), "tracks", NAV_LTI)
        a <- 2 * pi * outer(seq_len(n %/% 2), 0:(n - 1)) / n; ca <- cos(a); sa <- sin(a); Hf <- function(v) { w <- diff(c(0, v)); cbind(sqrt(as.numeric(ca %*% w)^2 + as.numeric(sa %*% w)^2), atan2(-as.numeric(sa %*% w), as.numeric(ca %*% w))) }; h <- Hf(y); hb <- apply(yb, 1, function(v) Hf(v)[, 1])
        for (i in seq_len(n %/% 2)) { c_ <- ci(hb[i, ]); crv("n19.transfer_function.magnitude", g, "post", i, i / (n * dt), h[i, 1], c_[1], c_[2], paste0("1/", Tm), paste0(L, "/", Tm), nrow(M), NAV_LTI); crv("n19.transfer_function.phase", g, "post", i, i / (n * dt), if (h[i, 1] > NAV_EPS_ZERO) h[i, 2] else NaN, NaN, NaN, paste0("1/", Tm), "rad", nrow(M), NAV_LTI) } }
      us <- names(XL); if (length(us) >= 5 && sum(lengths(YL)) >= 100) { X <- do.call(rbind, XL); Y <- unlist(YL); own <- match(unlist(own), us); marg <- function(e) { k <- e[1]; d <- (e[2] + 0.5) * dt; c(k, d, if (!is.na(k) && k > 0) c(pi / 2 - k * d, pi / (2 * k * d)) else c(NaN, NaN)) }
        rows <- split(seq_along(own), own); e <- marg(nav_sys_loop(X, Y)); b <- t(apply(nav_boot_indices(length(us), 14)[seq_len(NAV_SYS_NBOOT), ], 1, function(i) { j <- unlist(rows[i]); marg(nav_sys_loop(X[j, , drop = FALSE], Y[j])) })); nm <- paste0("n19.stability_margin.", c("loop_rate", "loop_delay", "phase", "gain")); u <- c(paste0("1/", Tm), Tm, "rad", "1")
        for (j in 1:4) grp(g, "post", "lesion", nm[j], e[j], ci(b[, j]), u[j], length(us), "tracks", NAV_LOOP) } } }
  O <- ds$obs[ds$obs$track_id %in% names(tg), ]; O$u <- unname(tu[O$track_id])
  for (s in so(O$subject_id)) for (u in so(O$u[O$subject_id == s])) { z <- O[O$subject_id == s & O$u == u, ]; for (ev in nav_epochs(ds, s)) { q <- z[z$frame >= ev[[2]] & z$frame <= ev[[3]], ]; if (!nrow(q)) next
    if (nav_ndim(A) == 3L) { r <- nav_sys_connect3(cbind(q$x, q$y, q$z)); if (!is.na(r)) U[[length(U) + 1L]] <- data.frame(subject_id = s, unit_id = u, group = unname(sg[s]), epoch = ev[[1]], metric = "n21.coverage_persistent_homology.connecting_radius", value = r,
      unit = L, n = nrow(q), data_kind = kind, causal_use = "descriptive; balls of one radius around every mark", stringsAsFactors = FALSE); next }
    k <- nav_sys_holes(q$x, q$y); if (is.na(k$r)) next; H <- k$H; pe <- H[, 2] - H[, 1]; m <- nrow(H)
    U[[length(U) + 1L]] <- data.frame(subject_id = s, unit_id = u, group = unname(sg[s]), epoch = ev[[1]], metric = paste0("n21.coverage_persistent_homology.", c("connecting_radius", "holes", "largest_hole_radius", "largest_persistence", "total_persistence", "resolution")), value = c(k$r, m, if (m) max(H[, 2]) else 0, if (m) pe[1] else 0, sum(pe), 2 * k$h),
      unit = c(L, "count", L, L, L, L), n = nrow(q), data_kind = kind, causal_use = "descriptive; discs of one radius around every mark", stringsAsFactors = FALSE)
    if (m) Hs[[length(Hs) + 1L]] <- data.frame(subject_id = s, unit_id = u, group = unname(sg[s]), epoch = ev[[1]], rank = seq_len(m), appears = H[, 1], filled = H[, 2], unit = L, data_kind = kind, stringsAsFactors = FALSE) } }
  bind <- function(l) if (length(l)) do.call(rbind, l) else e0; list(system_groups = bind(G), system_curves = bind(C), system_units = bind(U), system_holes = bind(Hs))
}
