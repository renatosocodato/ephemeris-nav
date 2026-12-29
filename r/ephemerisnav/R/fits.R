# Cards that fit a model of their own to the tracks: port of python/ephemeris_nav/fits.py (same tables in, same rows out).
NAV_FIT_LAGS <- 10L; NAV_FIT_CLASSES <- c("brownian", "directed", "confined", "fractional", "run_and_pause"); NAV_FIT_HURST <- 0.05 * (1:19)
NAV_FIT_TERMS <- list(constant = function(d) rep(1, length(d)), inverse = function(d) 1 / d, linear = function(d) d, exp20 = function(d) exp(-d / 20), exp50 = function(d) exp(-d / 50))
nav_fit_chol <- new.env()
nav_fit_chains <- function(f) if (length(f)) split(seq_along(f), cumsum(c(TRUE, diff(f) != 1))) else list()
nav_fit_hmm <- function(Y, K, iters = 100) {
  n <- lengths(Y); m <- length(Y); T_ <- max(n); X <- matrix(0, m, T_); for (i in seq_len(m)) X[i, seq_len(n[i])] <- Y[[i]]; M <- col(X) <= n
  a <- sort(unlist(Y)); vr <- mean((a - mean(a))^2); fl <- 1e-3 * vr; mu <- vapply(seq_len(K), function(k) nav_qtl(a, (k - 0.5) / K), 0); v <- rep(vr, K); P <- matrix(0.2 / max(K - 1, 1), K, K); diag(P) <- if (K > 1) 0.8 else 1; p0 <- rep(1 / K, K)
  for (it in 0:iters) {
    B <- lapply(seq_len(T_), function(t) { b <- vapply(seq_len(K), function(k) exp(-(X[, t] - mu[k])^2 / (2 * v[k])) / sqrt(2 * pi * v[k]) + 1e-300, numeric(m)); b <- matrix(b, m, K); b[!M[, t], ] <- 1; b })
    al <- vector("list", T_); cc <- matrix(1, m, T_); s <- sweep(B[[1]], 2, p0, "*"); cc[, 1] <- rowSums(s); al[[1]] <- s / cc[, 1]
    if (T_ > 1) for (t in 2:T_) { s <- (al[[t - 1]] %*% P) * B[[t]]; cc[, t] <- rowSums(s); al[[t]] <- s / cc[, t] }
    ll <- sum(log(cc[M])); be <- vector("list", T_); be[[T_]] <- matrix(1, m, K); xi <- matrix(0, K, K)
    if (T_ > 1) for (t in (T_ - 1):1) { w <- B[[t + 1]] * be[[t + 1]] / cc[, t + 1]; on <- M[, t + 1]; b <- matrix(1, m, K); b[on, ] <- (w %*% t(P))[on, ]; be[[t]] <- b; xi <- xi + crossprod(al[[t]][on, , drop = FALSE], w[on, , drop = FALSE]) * P }
    g <- lapply(seq_len(T_), function(t) { z <- al[[t]] * be[[t]]; z / rowSums(z) })
    if (it == iters) break
    G <- do.call(rbind, lapply(seq_len(T_), function(t) g[[t]][M[, t], , drop = FALSE])); x <- unlist(lapply(seq_len(T_), function(t) X[M[, t], t])); N <- colSums(G) + 1e-12; mu <- as.numeric(crossprod(G, x)) / N
    v <- pmax(vapply(seq_len(K), function(k) sum(G[, k] * (x - mu[k])^2), 0) / N, fl); p0 <- colMeans(g[[1]]); P <- (xi + 1e-12) / rowSums(xi + 1e-12)
  }
  list(ll = ll, mu = mu, v = v, P = P, g = lapply(seq_len(m), function(i) do.call(rbind, lapply(seq_len(n[i]), function(t) g[[t]][i, , drop = FALSE]))))
}
nav_fit_fgn <- function(n, H) { k <- paste(n, round(H, 2)); if (is.null(nav_fit_chol[[k]])) { i <- 0:n; r <- 0.5 * ((i + 1)^(2 * H) - 2 * i^(2 * H) + abs(i - 1)^(2 * H)); assign(k, t(chol(stats::toeplitz(r[1:n]))), envir = nav_fit_chol) }; nav_fit_chol[[k]] }
nav_fit_walk <- function(xy, quantum) {      # xy: one column per axis
  k <- ncol(xy); u <- diff(xy); n <- nrow(u); N <- k * n; g <- function(ss) -0.5 * N * (log(2 * pi * ss / N) + 1); s0 <- sum(u^2); if (n < 20 || s0 <= 1e-12) return(NULL)
  ll <- g(s0); ll <- c(ll, g(max(sum(sweep(u, 2, colMeans(u))^2), 1e-12 * s0))); a <- xy[-(n + 1), ]; b <- xy[-1, ]; a <- sweep(a, 2, colMeans(a)); b <- sweep(b, 2, colMeans(b)); phi <- min(max(sum(a * b) / sum(a^2), 1e-6), 1 - 1e-6)
  ll <- c(ll, g(max(sum((b - phi * a)^2), 1e-12 * s0))); best <- -Inf
  for (H in NAV_FIT_HURST) { C <- nav_fit_fgn(n, H); z <- forwardsolve(C, u); best <- max(best, g(sum(z^2)) - k * sum(log(diag(C)))) }
  ll <- c(ll, best); r2 <- rowSums(u^2); m <- s0 / N; lo <- max(quantum^2 / 12, 1e-4 * m); v1 <- max(0.05 * m, lo); v2 <- 1.5 * m; w <- 0.3; f <- function(v) exp(-r2 / (2 * v)) / (2 * pi * v)^(k / 2)
  for (i in 1:200) { p <- w * f(v1); q <- (1 - w) * f(v2); t <- p / (p + q + 1e-300); st <- sum(t); w <- min(max(st / n, 1e-6), 1 - 1e-6); v1 <- max(sum(t * r2) / (k * st + 1e-12), lo); v2 <- max(sum((1 - t) * r2) / (k * (n - st) + 1e-12), lo) }
  ll <- c(ll, sum(log(w * f(v1) + (1 - w) * f(v2) + 1e-300))); b <- -2 * ll + c(1, 1 + k, 2 + k, 2, 3) * log(N); w <- exp(-(b - min(b)) / 2); w / sum(w)
}
nav_fit_force <- function(d, y) {
  n <- length(y); out <- list(list("none", numeric(0), n * log(sum(y^2) / n))); X <- lapply(NAV_FIT_TERMS, function(f) f(d)); nm <- names(NAV_FIT_TERMS)
  for (i in seq_along(X)) for (j in i:length(X)) { A <- if (i == j) cbind(X[[i]]) else cbind(X[[i]], X[[j]]); s <- sqrt(colSums(A^2)); if (!all(s > 0)) next; Q <- sweep(A, 2, s, "/"); G <- crossprod(Q); if (i != j && 1 - G[1, 2]^2 < 1e-8) next
    c <- as.numeric(solve(G, crossprod(Q, y))); out[[length(out) + 1L]] <- list(if (i == j) nm[i] else paste(nm[i], "+", nm[j]), c / s, n * log(max(sum((y - as.numeric(Q %*% c))^2), 1e-12 * sum(y^2)) / n) + (if (i == j) 1 else 2) * log(n)) }
  b <- vapply(out, function(o) o[[3]], 0); w <- exp(-(b - min(b)) / 2); w <- w / sum(w); lapply(seq_along(out), function(k) list(out[[k]][[1]], out[[k]][[2]], w[k]))
}
nav_fit_wald <- function(t) {
  bl <- -Inf; best <- rep(NaN, 3)
  for (k in 0:49) { s <- 0.02 * k * min(t); x <- t - s; m <- mean(x); i <- mean(1 / x - 1 / m); if (i <= 1e-12) next; lam <- 1 / i; ll <- 0.5 * sum(log(lam / (2 * pi * x^3))) - lam * sum((x - m)^2 / x) / (2 * m^2); if (ll > bl + 1e-9) { bl <- ll; best <- c(sqrt(lam) / m, sqrt(lam), s) } }
  best
}
nav_fit_mixture <- function(Z, K, iters = 200) {
  n <- nrow(Z); p <- ncol(Z); o <- order(Z[, 1]); mu <- Z[o[floor((seq_len(K) - 0.5) * n / K) + 1], , drop = FALSE]; pv <- colMeans(sweep(Z, 2, colMeans(Z))^2); V <- matrix(pv, K, p, byrow = TRUE); fl <- 0.05 * pv; w <- rep(1 / K, K)
  for (it in 0:iters) { L <- matrix(vapply(seq_len(K), function(k) log(w[k]) - 0.5 * rowSums(sweep(sweep(sweep(Z, 2, mu[k, ])^2, 2, V[k, ], "/"), 2, log(2 * pi * V[k, ]), "+")), numeric(n)), n, K); mx <- do.call(pmax, as.data.frame(L)); E <- exp(L - mx); s <- rowSums(E); R <- E / s; ll <- sum(mx + log(s)); if (it == iters) break
    N <- colSums(R) + 1e-9; w <- N / sum(N); mu <- crossprod(R, Z) / N; V <- t(vapply(seq_len(K), function(k) pmax(colSums(R[, k] * sweep(Z, 2, mu[k, ])^2) / N[k], fl), numeric(p))) }
  list(ll = ll, w = w, mu = mu, R = R)
}
nav_fit_root <- function(S) { e <- eigen(S, symmetric = TRUE); e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors)) }
nav_fit_kalman <- function(x, y, sig, dt, tie = 1e-9) {      # one axis alone: y = x and tie = 2e-9, for its likelihood counts twice
  n <- length(x); r <- sig^2; ref <- max(mean(c(diff(x)^2, diff(y)^2)), r) / dt^3; bl <- -Inf; H <- NULL
  for (g in 0:24) { q <- ref * 10^(-4 + 0.25 * g); X <- c(x[1], 0); Y <- c(y[1], 0); a <- r; b <- 0; d <- 10 * ref * dt; ll <- 0; h <- matrix(0, n, 14); h[1, ] <- c(X, Y, a, b, d, X, Y, a, b, d)
    for (i in 2:n) { Xp <- c(X[1] + dt * X[2], X[2]); Yp <- c(Y[1] + dt * Y[2], Y[2]); ap <- a + 2 * dt * b + dt^2 * d + q * dt^3 / 3; bp <- b + dt * d + q * dt^2 / 2; dp <- d + q * dt; S <- ap + r; k1 <- ap / S; k2 <- bp / S; ex <- x[i] - Xp[1]; ey <- y[i] - Yp[1]
      X <- Xp + c(k1, k2) * ex; Y <- Yp + c(k1, k2) * ey; a <- ap - k1 * ap; b <- bp - k1 * bp; d <- dp - k2 * bp; ll <- ll - log(S) - 0.5 * (ex^2 + ey^2) / S; h[i, ] <- c(X, Y, a, b, d, Xp, Yp, ap, bp, dp) }
    if (ll > bl + tie) { bl <- ll; H <- h } }
  out <- matrix(0, n, 5); s <- H[n, 1:7]; out[n, ] <- s[c(1, 3, 2, 4, 5)]
  for (i in (n - 1):1) { f <- H[i, 1:7]; p <- H[i + 1, 8:14]; CF <- matrix(c(f[5] + dt * f[6], f[6] + dt * f[7], f[6], f[7]), 2); de <- p[5] * p[7] - p[6]^2; J <- CF %*% (matrix(c(p[7], -p[6], -p[6], p[5]), 2) / de)
    X <- f[1:2] + as.numeric(J %*% (s[1:2] - p[1:2])); Y <- f[3:4] + as.numeric(J %*% (s[3:4] - p[3:4])); C <- matrix(f[c(5, 6, 6, 7)], 2) + J %*% (matrix(s[c(5, 6, 6, 7)], 2) - matrix(p[c(5, 6, 6, 7)], 2)) %*% t(J); s <- c(X, Y, C[1, 1], C[1, 2], C[2, 2]); out[i, ] <- s[c(1, 3, 2, 4, 5)] }
  out
}
# Marking error along z: declared, else from the steps of the soma along z, at least that of the lattice of the planes; that of the plane when neither is known.
nav_fit_sigma_z <- function(A, Qm, sig, told) {
  if (!is.null(A[["localization_error_z"]])) return(as.numeric(A[["localization_error_z"]]))
  v <- Qm$value[Qm$quantity == "n0.reference_jitter.rms_step_z" & Qm$reference == "soma"]; q <- Qm$value[Qm$quantity == "n0.quantization_step.z"][1]
  s <- max(if (told && length(v)) v[1] / sqrt(2) else 0, if (is.na(q)) 0 else q / sqrt(12)); if (s > 1e-6) s else sig
}
nav_fits <- function(ds, res) {
  A <- ds$acq; AX <- nav_axes(A); d3 <- length(AX) == 3; S <- res$steps; R <- res$steps_reference; M <- res$track_metrics_long; Qm <- res$metrology; e0 <- data.frame(); if (!nrow(S)) return(list(fit_groups = e0, fit_curves = e0, fit_tracks = e0, fit_steps = e0))
  dt <- as.numeric(A$frame_interval); L <- A$length_unit; Tm <- A$time_unit; kind <- if (is.null(A$data_kind)) "empirical" else A$data_kind; so <- function(v) sort(unique(as.character(v)), method = "radix"); none <- c(NaN, NaN)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]; sg <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id); tp <- ds$tracks[ds$tracks$role == "tip" & ds$tracks$subject_id %in% names(sg), ]
  ts <- stats::setNames(tp$subject_id, tp$track_id); tu <- stats::setNames(tp$unit_id, tp$track_id); tg <- stats::setNames(unname(sg[tp$subject_id]), tp$track_id); all <- so(names(tg))
  qz <- Qm$value[Qm$quantity == "n0.quantization_step"][1]; if (is.na(qz)) qz <- 0; qs <- function(q) { v <- Qm$value[Qm$quantity == q & Qm$reference == "soma"]; if (length(v)) v[1] else NaN }; lat <- nav_recording_lattices(Qm); lp <- unname(lat[lat > 0]); qr <- if (length(unique(lp)) > 1) sqrt(mean(lp^2)) else qz
  sj <- qs("n0.reference_jitter.rms_step"); told <- isTRUE(sj > 0) && isTRUE(1 - qs("n0.reference_jitter.share_of_steps_moved") <= qs("n0.reference_jitter.unmoved_by_chance") + NAV_HELD_MARGIN)
  sig <- if (!is.null(A[["localization_error"]])) as.numeric(A[["localization_error"]]) else max(if (told) (if (d3) qs("n0.reference_jitter.rms_step_plane") else sj) / 2 else 0, qr / sqrt(12), 1e-6); sgz <- if (d3) nav_fit_sigma_z(A, Qm, sig, told) else sig
  zcol <- function(d, z, vz, sd_z) if (d3) cbind(d[names(d) != "data_kind"], data.frame(z = z, vz = vz, sd_z = sd_z), d["data_kind"]) else d
  mk <- function(t, e, r, m) paste(t, e, r, m, sep = "\r"); ok <- !is.na(M$value); val <- stats::setNames(M$value[ok], mk(M$track_id[ok], M$epoch[ok], ifelse(is.na(M$reference[ok]), "", M$reference[ok]), M$metric[ok])); gv <- function(t, e, r, m) unname(val[mk(t, e, r, m)])
  G <- list(); C <- list(); K_ <- list(); P_ <- list()
  grp <- function(g, ep, ref, m, v, ci, unit, n, of, cause) G[[length(G) + 1L]] <<- data.frame(group = g, epoch = ep, reference = ref, metric = m, value = as.numeric(v), ci90_low = ci[1], ci90_high = ci[2], unit = unit, n = as.integer(n), n_of = of, data_kind = kind, causal_use = paste("conditional on", cause), stringsAsFactors = FALSE)
  trk <- function(t, ep, ref, m, v, unit, cause) K_[[length(K_) + 1L]] <<- data.frame(track_id = t, epoch = ep, reference = ref, metric = m, value = as.numeric(v), unit = unit, group = unname(tg[t]), subject_id = unname(ts[t]), unit_id = unname(tu[t]), data_kind = kind, causal_use = paste("conditional on", cause), stringsAsFactors = FALSE)
  S <- S[S$track_id %in% all, ]; S$group <- unname(tg[S$track_id]); O <- ds$obs[ds$obs$track_id %in% all, ]; O <- O[order(O$track_id, O$frame, method = "radix"), ]; pos <- split(O, O$track_id)
  for (g in so(S$group)) for (ep in so(S$epoch[S$group == g])) { z <- S[S$group == g & S$epoch == ep, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; tids <- so(z$track_id); zt <- split(z, factor(z$track_id, levels = tids)); Y <- list(); key <- list()
    for (t in tids) for (i in nav_fit_chains(zt[[t]]$frame0)) if (length(i) >= 2) { Y[[length(Y) + 1L]] <- zt[[t]]$planar_speed[i]; key[[length(key) + 1L]] <- list(t, zt[[t]]$frame0[i]) }
    a <- unlist(Y); n <- length(a); hc <- "a Gaussian hidden Markov model of the square root of speed"; nm <- c("slow", "fast")
    if (n >= 200 && sqrt(mean((a - mean(a))^2)) > NAV_EPS_ZERO) { F <- lapply(1:3, function(k) nav_fit_hmm(lapply(Y, sqrt), k)); b <- vapply(1:3, function(k) -2 * F[[k]]$ll + (k * k + 2 * k - 1) * log(n), 0); grp(g, ep, "", "n4.speed_state_hmm.states", which.min(b), none, "count", n, "steps", hc)
      f <- F[[2]]; o <- order(f$mu); gg <- do.call(rbind, f$g)[, o]; Pm <- f$P[o, o]
      for (k in 1:2) { grp(g, ep, "", paste0("n4.speed_state_hmm.mean_speed_", nm[k]), sum(gg[, k] * a) / sum(gg[, k]), none, paste0(L, "/", Tm), n, "steps", hc); grp(g, ep, "", paste0("n4.speed_state_hmm.occupancy_", nm[k]), mean(gg[, k]), none, "1", n, "steps", hc)
        grp(g, ep, "", paste0("n4.speed_state_hmm.dwell_", nm[k]), dt / max(1 - Pm[k, k], 1e-9), none, Tm, n, "steps", hc) }
      for (i in seq_along(key)) P_[[length(P_) + 1L]] <- zcol(data.frame(track_id = key[[i]][[1]], epoch = ep, frame = as.integer(key[[i]][[2]]), quantity = "probability_fast", x = f$g[[i]][, o[2]], y = NaN, vx = NaN, vy = NaN, sd = NaN, data_kind = kind, stringsAsFactors = FALSE), NaN, NaN, NaN) }
    nl <- NAV_FIT_LAGS + 2L; num <- cnt <- matrix(0, length(tids), nl)
    for (i in seq_along(tids)) { q <- zt[[i]]; for (k in 0:(nl - 1L)) { j <- match(q$frame0 + k, q$frame0); w <- which(!is.na(j)); num[i, k + 1] <- sum(q$dx[j[w]] * q$dx[w] + q$dy[j[w]] * q$dy[w] + (if (d3) q$dz[j[w]] * q$dz[w] else 0)) / dt^2; cnt[i, k + 1] <- length(w) } }
    kernel <- function(ix) { s <- colSums(num[ix, , drop = FALSE]); c_ <- colSums(cnt[ix, , drop = FALSE]); if (any(c_ == 0) || s[1] <= 0) return(rep(NaN, nl - 1)); a <- s / c_; if (!is.null(A[["localization_error"]])) { e <- (2 * as.numeric(A[["localization_error"]])^2 + (if (d3) sgz^2 else 0)) / dt^2; a[1] <- a[1] - 2 * e; a[2] <- a[2] + e }
      om <- numeric(0); for (k in 0:(nl - 2L)) om <- c(om, (a[k + 2] - if (k) sum(om * a[k - (0:(k - 1)) + 1]) else 0) / a[1]); -(om - c(1, rep(0, nl - 2))) / dt^2 }
    kv <- kernel(seq_along(tids))
    if (all(is.finite(kv)) && length(tids) >= 5) { B <- t(apply(nav_boot_indices(length(tids), 11), 1, kernel)); for (k in 0:NAV_FIT_LAGS) { b <- sort(B[is.finite(B[, k + 1]), k + 1]); C[[length(C) + 1L]] <- data.frame(metric = "n7.memory_kernel", group = g, epoch = ep, coordinate = "", lag = k, lag_time = k * dt, value = kv[k + 1],
      ci90_low = nav_qtl(b, 0.05), ci90_high = nav_qtl(b, 0.95), unit = sprintf("1/%s^2", Tm), n = length(tids), data_kind = kind, causal_use = "conditional on a linear memory of the velocity (discrete-time generalised Langevin equation)", stringsAsFactors = FALSE) } }
    ws <- NULL
    for (t in tids) { e <- Filter(function(e) e[[1]] == ep, nav_epochs(ds, ts[t]))[[1]]; p <- pos[[t]]; p <- p[p$frame >= e[[2]] & p$frame <= e[[3]], ]; ch <- nav_fit_chains(p$frame); i <- ch[[which.max(lengths(ch))]]; w <- nav_fit_walk(unname(as.matrix(p[i, AX])), if (isTRUE(lat[[ts[[t]]]] > 0)) lat[[ts[[t]]]] else qz)
      if (!is.null(w)) { ws <- rbind(ws, w); trk(t, ep, "", paste0("n5.motion_model_class.weight_", NAV_FIT_CLASSES), w, "1", "the five candidate walks") }
      if (length(i) >= 5) { s <- nav_fit_kalman(p$x[i], p$y[i], sig, dt); sz <- if (d3) nav_fit_kalman(p$z[i], p$z[i], sgz, dt, 2e-9) else s; P_[[length(P_) + 1L]] <- zcol(data.frame(track_id = t, epoch = ep, frame = as.integer(p$frame[i]), quantity = "smoothed_state", x = s[, 1], y = s[, 2], vx = s[, 3], vy = s[, 4], sd = sqrt(pmax(s[, 5], 0)), data_kind = kind, stringsAsFactors = FALSE), sz[, 1], sz[, 3], sqrt(pmax(sz[, 5], 0))) } }
    cl <- if (is.null(ws)) integer(0) else apply(ws, 1, which.max); for (k in 1:5) { sh <- as.numeric(cl == k); grp(g, ep, "", paste0("n5.motion_model_class.share_", NAV_FIT_CLASSES[k]), if (length(sh)) mean(sh) else NaN, nav_boot_ci(sort(sh)), "1", length(sh), "tracks", "the five candidate walks") }
  }
  if (nrow(R)) { R <- R[R$track_id %in% all, ]; R$group <- unname(tg[R$track_id])
    for (g in so(R$group)) for (ep in so(R$epoch[R$group == g])) for (ref in so(R$reference[R$group == g & R$epoch == ep])) { z <- R[R$group == g & R$epoch == ep & R$reference == ref, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; j <- match(paste(z$track_id, z$frame0 - 1), paste(z$track_id, z$frame0)); d <- z$range0[j]; k <- which(!is.na(j) & d > NAV_EPS_ZERO); y <- z$range_rate[k]
      if (length(k) >= 100 && stats::sd(y) > NAV_EPS_ZERO) for (o in nav_fit_force(d[k], y)) { grp(g, ep, ref, paste0("n7.force_law.weight: ", o[[1]]), o[[3]], none, "1", length(k), "steps", "the library of terms"); pr <- strsplit(o[[1]], " + ", fixed = TRUE)[[1]]
        for (i in seq_along(o[[2]])) grp(g, ep, ref, sprintf("n7.force_law.coefficient: %s in %s", pr[i], o[[1]]), o[[2]][i], none, switch(pr[i], inverse = paste0(L, "^2/", Tm), linear = paste0("1/", Tm), paste0(L, "/", Tm)), length(k), "steps", "the library of terms") }
      if (ref == "lesion" && ep == "post") { x <- gv(so(z$track_id), ep, ref, "n6.commitment_time"); x <- x[!is.na(x) & x > 0]
        if (length(x) >= 10 && sqrt(mean((x - mean(x))^2)) > NAV_EPS_ZERO) { e <- nav_fit_wald(x); B <- t(apply(nav_boot_indices(length(x), 12)[1:200, ], 1, function(i) nav_fit_wald(x[i]))); for (k in 1:3) { b <- sort(B[is.finite(B[, k]), k])
          grp(g, ep, ref, c("n11.decision_drift_rate", "n11.decision_bound", "n11.non_decision_time")[k], e[k], if (length(b)) c(nav_qtl(b, 0.05), nav_qtl(b, 0.95)) else none, c(paste0("1/", Tm), "1", Tm)[k], length(x), "tracks", "a drift-diffusion to one bound with unit noise per square root of time") } } } } }
  les <- ds$obs[ds$obs$role == "reference:lesion", ]; cs <- "the pre-event segment continued as a tethered walk"; lk <- paste(les$subject_id, les$frame)
  for (t in all) { e <- nav_epochs(ds, ts[t]); p <- pos[[t]]; if (length(e) < 2 || is.null(p)) next; f1 <- e[[2]][[2]]; a <- p[p$frame < f1, ]; b <- p[p$frame >= f1, ]; j <- match(paste(ts[t], b$frame), lk); b <- b[!is.na(j), ]; j <- j[!is.na(j)]; if (nrow(a) < 20 || nrow(b) < 10) next
    w0 <- function(v) if (d3) v else 0; cx <- mean(a$x); cy <- mean(a$y); cz <- w0(mean(a$z)); zx <- a$x - cx; zy <- a$y - cy; zz <- if (d3) a$z - cz else 0 * zx; i <- which(diff(a$frame) == 1); phi <- min(max(sum(zx[i] * zx[i + 1] + zy[i] * zy[i + 1] + zz[i] * zz[i + 1]) / max(sum(zx[i]^2 + zy[i]^2 + zz[i]^2), 1e-300), 0), 1 - 1e-6); s2 <- mean(c(zx, zy, if (d3) zz)^2); m <- nrow(a); h <- b$frame - a$frame[m]
    fx <- cx + phi^h * zx[m]; fy <- cy + phi^h * zy[m]; fz <- cz + phi^h * zz[m]; ap <- sqrt((fx - les$x[j])^2 + (fy - les$y[j])^2 + w0((fz - les$z[j])^2)) - sqrt((b$x - les$x[j])^2 + (b$y - les$y[j])^2 + w0((b$z - les$z[j])^2)); l <- length(ap); sdv <- sqrt(max(s2 * (1 - phi^(2 * h[l])), 1e-300))
    trk(t, "post", "lesion", "n12.counterfactual_effect.approach", mean(ap), L, cs); trk(t, "post", "lesion", "n12.counterfactual_effect.final_approach", ap[l], L, cs); trk(t, "post", "lesion", "n12.counterfactual_effect.final_in_sd", if (s2 > NAV_EPS2) ap[l] / sdv else NaN, "1", cs) }
  KT <- if (length(K_)) do.call(rbind, K_) else e0; if (nrow(KT)) { z <- KT[startsWith(KT$metric, "n12."), ]; for (q in split(z, paste(z$group, z$metric, sep = "\r"))) { v <- sort(q$value[!is.na(q$value)]); grp(q$group[1], "post", "lesion", q$metric[1], if (length(v)) mean(v) else NaN, nav_boot_ci(v), q$unit[1], length(v), "tracks", cs) } }
  gs <- unique(unname(sg)); gs <- gs[gs %in% tg]; mc <- "a mixture of Gaussians on the two components of the fingerprint"
  for (ep in so(S$epoch)) { X <- matrix(vapply(NAV_ENS_FINGER, function(f) gv(all, ep, f[2], f[1]), numeric(length(all))), ncol = length(NAV_ENS_FINGER)); k <- stats::complete.cases(X); q <- all[k]; X <- X[k, , drop = FALSE]; n <- length(q); if (n < 20) next; X <- sweep(X, 2, colMeans(X)); sdv <- sqrt(colMeans(X^2)); if (any(sdv <= NAV_EPS_ZERO)) next
    Z <- sweep(X, 2, sdv, "/"); V <- eigen(crossprod(Z) / n, symmetric = TRUE)$vectors[, 1:2]; V <- sweep(V, 2, ifelse(colSums(V) < 0, -1, 1), "*"); Y <- Z %*% V; F <- lapply(1:3, function(k) nav_fit_mixture(Y, k)); b <- vapply(1:3, function(k) -2 * F[[k]]$ll + (5 * k - 1) * log(n), 0); best <- which.min(b); bw <- exp(-(b - min(b)) / 2)
    grp("all groups", ep, "", "n13.behavioural_mixture.types", best, none, "count", n, "tracks", mc); for (k in 1:3) grp("all groups", ep, "", paste0("n13.behavioural_mixture.weight_of_", k), bw[k] / sum(bw), none, "1", n, "tracks", mc)
    r <- F[[best]]$R[, order(F[[best]]$mu[, 1]), drop = FALSE]; for (i in seq_len(n)) trk(q[i], ep, "", "n13.behavioural_mixture.type", which.max(r[i, ]), "type", mc)
    for (g in gs) { k <- unname(tg[q]) == g; for (j in seq_len(best)) grp(g, ep, "", paste0("n13.behavioural_mixture.share_type_", j), if (any(k)) mean(r[k, j]) else NaN, none, "1", sum(k), "tracks", mc) }
    for (pr in nav_contrast_pairs(gs, A$contrasts)) { a <- Z[unname(tg[q]) == gs[pr[1]], , drop = FALSE]; b <- Z[unname(tg[q]) == gs[pr[2]], , drop = FALSE]; if (min(nrow(a), nrow(b)) < 10) next; d <- colMeans(b) - colMeans(a); cv <- function(m) { m <- sweep(m, 2, colMeans(m)); crossprod(m) / nrow(m) }; Sa <- cv(a); Sb <- cv(b); ra <- nav_fit_root(Sa)
      sp <- diag(Sa) + diag(Sb) - 2 * diag(nav_fit_root(ra %*% Sb %*% ra)); tot <- sum(d^2) + sum(sp)
      for (i in seq_along(NAV_ENS_FINGER)) for (pt in c("mean", "share")) { f <- NAV_ENS_FINGER[[i]]; C[[length(C) + 1L]] <- data.frame(metric = paste0("n13.condition_transport_map.", pt), group = paste(gs[pr[2]], "minus", gs[pr[1]]), epoch = ep, coordinate = paste0(f[1], if (nzchar(f[2])) paste0("@", f[2]) else ""), lag = 0, lag_time = 0,
        value = if (pt == "mean") d[i] else if (tot > 1e-12) (d[i]^2 + sp[i]) / tot else NaN, ci90_low = NaN, ci90_high = NaN, unit = "1", n = nrow(a) + nrow(b), data_kind = kind, causal_use = "conditional on Gaussian clouds of standardised metrics", stringsAsFactors = FALSE) } } }
  bind <- function(l) if (length(l)) do.call(rbind, l) else e0
  list(fit_groups = bind(G), fit_curves = bind(C), fit_tracks = bind(K_), fit_steps = bind(P_))
}
