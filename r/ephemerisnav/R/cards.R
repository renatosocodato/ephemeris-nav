# Track metrics computed from the tables alone: port of python/ephemeris_nav/cards.py (same definitions; conformance).
NAV_CARD_MIN <- c(spectrum = 16, dfa = 24, change = 10, pairs = 10); NAV_CARD_QS <- c(1, 2, 4); NAV_CARD_SMALL <- 1e-18
nav_card_slope <- function(x, y) { xc <- x - mean(x); sum(xc * (y - mean(y))) / sum(xc * xc) }
nav_card_row <- function(metric, value, unit, n, need) list(metric = metric, value = value, unit = unit, n = n, need = need)
nav_card_longest <- function(consec) {
  if (!length(consec)) return(integer(0))
  g <- cumsum(c(TRUE, diff(consec) != 1L)); which(g == which.max(tabulate(g)))
}
nav_card_spectral <- function(s) {
  n <- length(s); x <- s - mean(s); tot <- sum(x * x)
  if (n < NAV_CARD_MIN[["spectrum"]] || tot / n <= NAV_CARD_SMALL) return(NaN)
  k <- seq_len((n - 1) %/% 2); a <- 2 * pi * (outer(k, 0:(n - 1)) %% n) / n
  p <- as.numeric((cos(a) %*% x)^2 + (sin(a) %*% x)^2); ok <- p > 1e-12 * n * tot
  if (sum(ok) >= 5) nav_card_slope(log(k[ok]), log(p[ok])) else NaN
}
nav_card_dfa <- function(s) {
  n <- length(s); if (n < NAV_CARD_MIN[["dfa"]]) return(NaN)
  y <- cumsum(s - mean(s)); ws <- 4:(n %/% 4); f <- numeric(0)
  for (w in ws) { m <- n %/% w; Y <- matrix(y[seq_len(m * w)], nrow = w); t <- (0:(w - 1)) - (w - 1) / 2
    Yc <- sweep(Y, 2, colMeans(Y)); b <- as.numeric(t %*% Yc) / sum(t * t); f2 <- mean((Yc - outer(t, b))^2)
    if (f2 <= NAV_CARD_SMALL) return(NaN)
    f <- c(f, 0.5 * log(f2)) }
  nav_card_slope(log(ws), f)
}
nav_card_changes <- function(s) {       # indices (from 1) of the first step of each new segment; NULL when the series is too short
  n <- length(s); if (n < NAV_CARD_MIN[["change"]]) return(NULL)
  tol <- 1e-9 * (1 + sum(s * s)); if (sum((s - mean(s))^2) <= tol) return(integer(0))
  d1 <- mean(diff(s)^2) / 2; d2 <- mean(diff(s, 2)^2) / 2; r <- min(max(d2 / d1 - 1, 0), 0.5); pen <- 3 * log(n) * d1 * (1 + r) / (1 - r)^2
  c1 <- c(0, cumsum(s)); c2 <- c(0, cumsum(s * s)); F <- rep(Inf, n + 1); F[1] <- -pen; prev <- integer(n + 1)
  for (t in 2:n) { a <- 0:(t - 2); v <- F[a + 1] + (c2[t + 1] - c2[a + 1]) - (c1[t + 1] - c1[a + 1])^2 / (t - a) + pen
    j <- which(v <= min(v) + tol)[1]; F[t + 1] <- v[j]; prev[t + 1] <- j - 1L }
  out <- integer(0); t <- n; while (prev[t + 1] > 0) { t <- prev[t + 1]; out <- c(t + 1L, out) }
  out
}
nav_card_kinematic <- function(x, y, fr, consec, sp, dt, L, Tm, z = NULL) {      # z: positions along z, NULL in the plane
  d3 <- !is.null(z); if (!d3) z <- numeric(length(x))
  rows <- list(); n_obs <- length(fr); ns <- length(consec); v <- NaN
  if (n_obs >= 2) { cx <- x - mean(x); cy <- y - mean(y); sxx <- mean(cx^2); syy <- mean(cy^2); sxy <- mean(cx * cy)
    if (d3) v <- nav_gyration3(cbind(x, y, z, deparse.level = 0)) else if (sxx + syy > NAV_CARD_SMALL) v <- ((sxx - syy)^2 + 4 * sxy^2) / (sxx + syy)^2 }
  rows[[1]] <- nav_card_row("n2.gyration_anisotropy", v, "1", ns, 1)
  mom <- matrix(NaN, 3, 4)
  for (k in 1:4) { j <- match(fr + k, fr); i <- which(!is.na(j)); if (length(i)) { r2 <- (x[j[i]] - x[i])^2 + (y[j[i]] - y[i])^2 + (z[j[i]] - z[i])^2
    for (q in 1:3) mom[q, k] <- mean(r2^(NAV_CARD_QS[q] / 2)) } }
  ok <- !anyNA(mom[2, ]) && all(mom[2, ] > 0); lk <- log(1:4); K <- NaN
  if (ok) { al <- nav_card_slope(lk, log(mom[2, ])); K <- exp(mean(log(mom[2, ])) - al * mean(lk + log(dt))) / (if (d3) 6 else 4) }
  rows[[2]] <- nav_card_row("n5.generalized_diffusion_coefficient", K, paste0(L, "^2/", Tm, "^alpha"), ns, 4)
  for (q in 1:3) rows[[2 + q]] <- nav_card_row(paste0("n5.moment_scaling_spectrum.q", NAV_CARD_QS[q]), if (ok) nav_card_slope(lk, log(mom[q, ])) else NaN, "1", ns, 4)
  ix <- nav_card_longest(consec); s <- sp[ix]; n <- length(s)
  rows[[6]] <- nav_card_row("n3.spectral_slope", if (n) nav_card_spectral(s) else NaN, "1", n, NAV_CARD_MIN[["spectrum"]])
  rows[[7]] <- nav_card_row("n3.hurst_exponent", if (n) nav_card_dfa(s) else NaN, "1", n, NAV_CARD_MIN[["dfa"]])
  cp <- if (n) nav_card_changes(s) else NULL
  rows[[8]] <- nav_card_row("n3.change_points.count", if (is.null(cp)) NaN else length(cp), "count", n, NAV_CARD_MIN[["change"]])
  rows[[9]] <- nav_card_row("n3.change_points.first_time", if (length(cp)) (fr[consec[ix[cp[1]]]] - fr[1]) * dt else NaN, Tm, n, NAV_CARD_MIN[["change"]])
  rows
}
nav_card_q <- function(x) x + exp(-x) * expm1(-x)
nav_card_persistence <- function(m1, m2, m3, dt) {      # P and S P from the mean squared displacements at 1, 2 and 3 steps
  if (anyNA(c(m1, m2, m3)) || !(m2 - m1 > max(NAV_CARD_SMALL, 1e-12 * m1))) return(c(NaN, NaN))
  R <- (m3 - m2) / (m2 - m1); f <- function(x) (x + exp(-2 * x) * expm1(-x)) / nav_card_q(x); lo <- 1e-3; hi <- 50
  if (R <= f(hi)) return(c(0, 0)); if (R >= f(lo)) return(c(NaN, NaN))
  for (i in 1:60) { m <- sqrt(lo * hi); if (f(m) > R) lo <- m else hi <- m }
  x <- sqrt(lo * hi); P <- dt / x; c(P, P * sqrt((m2 - m1) / (2 * P * P * nav_card_q(x))))
}
NAV_CARD_DISC <- 2; NAV_CARD_LATTICE <- 0.2
nav_card_explored <- function(x, y) {
  o <- -(ceiling(NAV_CARD_DISC / NAV_CARD_LATTICE) + 1):(ceiling(NAV_CARD_DISC / NAV_CARD_LATTICE) + 1); h <- NAV_CARD_LATTICE
  k <- !duplicated(cbind(x, y)); x <- x[k]; y <- y[k]
  cells <- lapply(seq_along(x), function(p) { i <- floor(x[p] / h); j <- floor(y[p] / h)
    dx <- (i + o + 0.5) * h - x[p]; dy <- (j + o + 0.5) * h - y[p]; w <- which(outer(dx^2, dy^2, "+") <= NAV_CARD_DISC^2 + 1e-9, arr.ind = TRUE)
    (i + o[w[, 1]]) * 4194304 + (j + o[w[, 2]]) })
  length(unique(unlist(cells))) * h^2
}
nav_card_kinematic2 <- function(x, y, fr, consec, ln, turn, dt, L, Tm, zc = NULL) {
  d3 <- !is.null(zc); if (!d3) zc <- numeric(length(x)); top <- if (d3) 3 else 2
  ns <- length(consec); n_obs <- length(fr); m1 <- m2 <- rep(NaN, 4)
  for (k in 1:4) { j <- match(fr + k, fr); i <- which(!is.na(j)); if (length(i)) { r2 <- (x[j[i]] - x[i])^2 + (y[j[i]] - y[i])^2 + (zc[j[i]] - zc[i])^2; m1[k] <- mean(sqrt(r2)); m2[k] <- mean(r2) } }
  D <- NaN; if (!anyNA(m1) && all(m1 > 0)) { z <- nav_card_slope(log(1:4), log(m1)); D <- if (z > 1e-9) min(max(1 / z, 1), top) else top }
  dur <- (fr[n_obs] - fr[1]) * dt; p <- nav_card_persistence(m2[1], m2[2], m2[3], dt); rg <- sqrt(mean((x - mean(x))^2 + (y - mean(y))^2 + (zc - mean(zc))^2))
  small <- !is.nan(turn) & cos(turn) > 1e-9; run <- if (ns) small | c(FALSE, small[-ns]) else logical(0)
  ct <- cos(turn[!is.nan(turn)]); mc <- if (length(ct)) mean(ct) else NaN; lp <- if (is.nan(mc) || mc >= 1 - 1e-9) NaN else if (mc <= 1e-9) 0 else -mean(ln[ln > 0]) / ((if (d3) 1 else 2) * log(mc))
  list(nav_card_row("n2.path_fractal_dimension", D, "1", ns, 4), nav_card_row("n2.explored_area_rate", if (dur > 0 && !d3) nav_card_explored(x, y) / dur else NaN, paste0(L, "^2/", Tm), ns, 1),
       nav_card_row("n5.persistence_time", p[1], Tm, ns, 3), nav_card_row("n5.persistence_length", p[2], L, ns, 3),
       nav_card_row("n20.persistence_number", if (rg > 1e-9) p[2] / rg else NaN, "1", ns, 3), nav_card_row("n20.observation_deborah_number", if (dur > 0) p[1] / dur else NaN, "1", ns, 3),
       nav_card_row("n20.activity_ratio", if (ns) sum(run) / ns else NaN, "1", ns, 2), nav_card_row("n17.bundle_persistence_length", lp, L, ns, 2))
}
nav_card_steps <- function(dx, dy, consec, turn, ln, dt) {
  n <- length(consec); nx <- if (n) c(diff(consec) == 1L, FALSE) else logical(0); sh <- function(v) if (n) c(v[-1], NA) else v
  pick <- function(v) { v[!nx] <- NaN; v }
  ax <- pick((sh(dx) - dx) / dt^2); ay <- pick((sh(dy) - dy) / dt^2); k <- pick(abs(turn) / (0.5 * (ln + sh(ln)))); k[is.na(k)] <- NaN
  jx <- pick((sh(ax) - ax) / dt); jy <- pick((sh(ay) - ay) / dt); jx[is.na(jx)] <- NaN; jy[is.na(jy)] <- NaN
  data.frame(acceleration_x = ax, acceleration_y = ay, jerk_x = jx, jerk_y = jy, path_curvature = k)
}
nav_card_drift <- function(obs, dt, AX = c("x", "y")) {
  v <- net <- numeric(0)
  for (s in sort(unique(obs$subject_id), method = "radix")) { g <- obs[obs$subject_id == s, ]; g <- g[order(g$track_id, g$frame, method = "radix"), ]; n <- nrow(g)
    if (n < 2) next
    ok <- g$track_id[-1] == g$track_id[-n] & diff(g$frame) == 1L; if (!any(ok)) next
    f <- g$frame[-n][ok]; k <- tapply(f, f, length); mx <- tapply(diff(g$x)[ok], f, mean)[k >= 3]; my <- tapply(diff(g$y)[ok], f, mean)[k >= 3]; mz <- if ("z" %in% AX) tapply(diff(g$z)[ok], f, mean)[k >= 3] else 0
    if (length(mx)) { v <- c(v, (mx^2 + my^2 + mz^2) / dt^2); net <- c(net, sqrt(mean(mx)^2 + mean(my)^2 + mean(mz)^2) / dt) } }
  if (length(v)) c(sqrt(mean(v)), mean(net), length(v)) else c(NaN, NaN, 0)
}
nav_card_stationary <- function(cnt) {
  seen <- which(rowSums(cnt) + colSums(cnt) > 0); if (!length(seen) || any(rowSums(cnt)[seen] == 0)) return(NULL)
  P <- cnt / pmax(rowSums(cnt), 1); w <- numeric(3)
  if (length(seen) == 1) w[seen] <- 1
  else if (length(seen) == 2) { i <- seen[1]; j <- seen[2]; w[i] <- P[j, i]; w[j] <- P[i, j] }
  else for (r in list(c(1, 2, 3), c(2, 3, 1), c(3, 1, 2))) { i <- r[1]; j <- r[2]; k <- r[3]; w[i] <- P[j, i] * P[k, i] + P[j, i] * P[k, j] + P[j, k] * P[k, i] }
  if (sum(w) > 0) w / sum(w) else NULL
}
nav_card_radial <- function(cls, chain, kappa, nr, d3 = FALSE) {
  code <- function(v) 2L - as.integer(v); cnt <- matrix(0, 3, 3); at_risk <- left <- matrix(0, 3, 2); age <- 0L
  for (j in seq_len(nr)) {
    if (chain[j]) age <- 0L else if (cls[j] != cls[j - 1]) age <- 1L else if (age > 0L) age <- age + 1L
    if (j < nr && !chain[j + 1]) { a <- code(cls[j]); b <- code(cls[j + 1]); cnt[a, b] <- cnt[a, b] + 1
      if (age > 0L) { g <- if (age > 1L) 2L else 1L; at_risk[a, g] <- at_risk[a, g] + 1; left[a, g] <- left[a, g] + (a != b) } }
  }
  p <- nav_card_stationary(cnt); if (is.null(p)) p <- rep(NaN, 3); lab <- c("outward", "zero", "inward")
  rows <- lapply(1:3, function(i) nav_card_row(paste0("n4.stationary_distribution.", lab[i]), p[i], "1", nr, 2))
  num <- 0; den <- 0
  for (i in 1:3) { n1 <- at_risk[i, 1]; n2 <- at_risk[i, 2]
    if (n1 > 0 && n2 > 0) { w <- n1 * n2 / (n1 + n2); den <- den + w; num <- num + w * (left[i, 2] / n2 - left[i, 1] / n1) } }
  rows[[4]] <- nav_card_row("n4.semi_markov_memory", if (den > 0) num / den else NaN, "1", nr, 2)
  n <- sum(cnt); H <- function(c) { c <- c[c > 0]; q <- c / n; -sum(q * log(q)) + (length(c) - 1) / (2 * n) }
  rows[[5]] <- nav_card_row("n11.predictive_information", if (n >= NAV_CARD_MIN[["pairs"]]) (H(rowSums(cnt)) + H(colSums(cnt)) - H(as.numeric(cnt))) / log(2) else NaN,
                            "bits", nr, NAV_CARD_MIN[["pairs"]] + 1)
  rows[[6]] <- nav_card_row("n11.direction_fisher_information", if (is.nan(kappa)) NaN else if (d3) kappa * nav_langevin(kappa) else kappa * besselI(kappa, 1, TRUE) / besselI(kappa, 0, TRUE), "1/rad^2", nr, 3)
  rows
}
