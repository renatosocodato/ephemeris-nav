# Cards of a group of tracks: port of python/ephemeris_nav/ensemble.py (same tables in, same rows out; conformance).
NAV_ENS_FINGER <- list(c("n3.mean_speed", ""), c("n3.speed_cv", ""), c("n3.pause_fraction", ""), c("n5.anomalous_exponent", ""), c("n2.radius_of_gyration", ""),
                       c("n4.radial_persistence", "soma"), c("n6.approach_rate", "soma"), c("n4.entropy_rate", "soma"))
NAV_ENS_K <- 8L; NAV_ENS_W <- 10L; NAV_ENS_BR <- 10; NAV_ENS_BT <- 10; NAV_ENS_BG <- 5; NAV_ENS_RM <- 50
nav_ens_ols <- function(x, y) { xc <- x - mean(x); s <- sum(xc * xc); if (is.finite(s) && s > NAV_EPS2) sum(xc * (y - mean(y))) / s else NaN }
nav_ens_boot <- function(n, f, need = 5) {
  if (n < need) return(c(NaN, NaN))
  v <- apply(nav_boot_indices(n, 9), 1, f); v <- sort(v[is.finite(v)]); if (length(v)) c(nav_qtl(v, 0.05), nav_qtl(v, 0.95)) else c(NaN, NaN)
}
nav_ens_runs <- function(g) {
  out <- numeric(0); cur <- 0; f <- g$frame0; s <- g$planar_speed; t <- g$turning_angle; n <- length(f)
  for (j in seq_len(n)) { if (s[j] > 0) cur <- cur + s[j]
    go <- s[j] > 0 && j < n && f[j + 1] == f[j] + 1 && !is.nan(t[j]) && cos(t[j]) > 1e-9
    if (!go && cur > 0) { out <- c(out, cur); cur <- 0 } }
  out
}
nav_ens_transfer <- function(y1, y0, x0) {
  n <- length(y1); H <- function(v) { p <- v[v > 0] / n; -sum(p * log(p)) }
  te <- function(x) { c3 <- array(tabulate(y1 * 9 + y0 * 3 + x + 1, 27), c(3, 3, 3))      # dimensions x, y0, y1
    H(apply(c3, c(2, 3), sum)) + H(apply(c3, c(1, 2), sum)) - H(apply(c3, 2, sum)) - H(c3) }
  (te(x0) - mean(vapply(1:9, function(k) { s <- k * (n %/% 10); te(c(x0[(s + 1):n], x0[seq_len(s)])) }, 0))) / log(2)
}
nav_ens_composite <- function(x) {
  m <- mean(x); a <- 2 / m; b <- 0.5 / m; w <- 0.5; n <- length(x)
  for (i in 1:200) { p <- w * a * exp(-a * x); q <- (1 - w) * b * exp(-b * x); r <- p / (p + q); sr <- sum(r); sa <- sum(r * x); sb <- sum((1 - r) * x)
    if (min(sr, n - sr) < 1e-9 || min(sa, sb) < 1e-9 * m) break
    w <- sr / n; a <- sr / sa; b <- (n - sr) / sb }
  sum(log(w * a * exp(-a * x) + (1 - w) * b * exp(-b * x)))
}
nav_ens_capacity <- function(cnt) {
  cnt <- cnt[rowSums(cnt) > 0, colSums(cnt) > 0, drop = FALSE]; P <- cnt / rowSums(cnt); p <- rep(1 / nrow(P), nrow(P))
  Df <- function(p) { q <- as.numeric(p %*% P); rowSums(ifelse(P > 0, P * log(sweep(ifelse(P > 0, P, 1), 2, q, "/")), 0)) }
  for (i in 1:300) { p <- p * exp(Df(p)); p <- p / sum(p) }
  (sum(p * Df(p)) - (nrow(cnt) - 1) * (ncol(cnt) - 1) / (2 * sum(cnt))) / log(2)
}
nav_ens_partition <- function(y, keys) {
  n <- length(y); K <- c(list(rep(1L, n)), lapply(keys, function(k) match(k, unique(k))), list(seq_len(n))); m <- length(K); A <- matrix(0, m, m); T_ <- numeric(m)
  for (g in 1:m) { ng <- tabulate(K[[g]]); T_[g] <- sum(as.numeric(rowsum(y, K[[g]]))^2 / ng[as.integer(rownames(rowsum(y, K[[g]])))]); A[g, 1] <- n
    for (l in 2:m) if (l <= g) A[g, l] <- n else { nl <- tabulate(K[[l]]); par <- integer(length(nl)); par[K[[l]]] <- K[[g]]; A[g, l] <- sum(nl^2 / ng[par]) } }
  D <- (A[-1, , drop = FALSE] - A[-m, , drop = FALSE])[, -1, drop = FALSE]; t <- diff(T_); v <- numeric(m - 1)
  for (i in (m - 1):1) { if (abs(D[i, i]) < 1e-9 * n) return(NULL); v[i] <- (t[i] - if (i < m - 1) sum(D[i, (i + 1):(m - 1)] * v[(i + 1):(m - 1)]) else 0) / D[i, i] }
  v <- pmax(v, 0); if (sum(v) > 0) v / sum(v) else NULL
}
nav_ensemble <- function(ds, res) {
  d3 <- nav_ndim(ds$acq) == 3L
  S <- res$steps; R <- res$steps_reference; M <- res$track_metrics_long; empty <- data.frame()
  if (!nrow(S)) return(list(ensemble_metrics = empty, ensemble_maps = empty, fingerprints = empty))
  so <- function(v) sort(unique(as.character(v)), method = "radix"); none <- c(NaN, NaN)
  dt <- as.numeric(ds$acq$frame_interval); L <- ds$acq$length_unit; Tm <- ds$acq$time_unit; kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]; sg <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id)
  tp <- ds$tracks[ds$tracks$role == "tip" & ds$tracks$subject_id %in% names(sg), ]; tp <- tp[order(tp$track_id, method = "radix"), ]
  tg <- stats::setNames(unname(sg[tp$subject_id]), tp$track_id); tu <- stats::setNames(tp$unit_id, tp$track_id); ts <- stats::setNames(tp$subject_id, tp$track_id)
  S <- S[S$track_id %in% names(tg), ]; S$group <- unname(tg[S$track_id]); if (nrow(R)) { R <- R[R$track_id %in% names(tg), ]; R$group <- unname(tg[R$track_id]) }
  mk <- function(t, e, r, m) paste(t, e, r, m, sep = "\r"); ok <- !is.na(M$value); val <- stats::setNames(M$value[ok], mk(M$track_id[ok], M$epoch[ok], ifelse(is.na(M$reference[ok]), "", M$reference[ok]), M$metric[ok]))
  gv <- function(t, e, r, m) { v <- unname(val[mk(t, e, r, m)]); v }                          # NA where the metric is not defined
  rows <- list(); maps <- list(); fing <- empty
  add <- function(g, ep, ref, metric, v, ci, unit, n, of, cause = "descriptive") rows[[length(rows) + 1L]] <<- data.frame(group = g, epoch = ep, reference = ref, metric = metric, value = as.numeric(v),
    ci90_low = ci[1], ci90_high = ci[2], unit = unit, n = as.integer(n), n_of = of, data_kind = kind, causal_use = cause, stringsAsFactors = FALSE)
  cell <- function(metric, g, ep, ref, b1, w1, b2, w2, v, n, unit) maps[[length(maps) + 1L]] <<- data.frame(metric = metric, group = g, epoch = ep, reference = ref, bin1 = as.integer(b1), low1 = b1 * w1, high1 = (b1 + 1) * w1,
    bin2 = as.integer(b2), low2 = b2 * w2, high2 = (b2 + 1) * w2, value = v, n = as.integer(n), unit = unit, data_kind = kind, stringsAsFactors = FALSE)
  ob <- ds$obs; o_ <- ob[ob$track_id %in% names(tg), ]
  ev <- list(); for (s in names(sg)) { e <- nav_epochs(ds, s); if (length(e) > 1) ev[[s]] <- e[[2]][[2]] }
  for (g in so(S$group)) for (ep in so(S$epoch[S$group == g])) {
    z <- S[S$group == g & S$epoch == ep, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; tids <- so(z$track_id)
    x <- gv(tids, ep, "", "n5.msd.lag1"); x <- x[!is.na(x)]; eb <- function(v) { m <- mean(v); if (m > NAV_EPS2) mean((v - m)^2) / m^2 else NaN }
    add(g, ep, "", "n5.ergodicity_breaking", if (length(x) >= 5) eb(x) else NaN, nav_ens_boot(length(x), function(i) eb(x[i])), "1", length(x), "tracks")
    l <- z$planar_speed * dt; tc <- match(z$track_id, tids); mu <- vz <- NaN; ci <- none; nt <- 0
    if (sum(l > 0) >= 40) { x0 <- nav_qtl(sort(l[l > 0]), 0.75); up <- l >= x0 - 1e-9; q <- log(pmax(l[up] / x0, 1)); nt <- sum(up); e <- pmax(l[up] - x0, 0)
      if (sum(q) > 1e-9) { mu <- 1 + nt / sum(q); lam <- 1 / mean(e); d <- (log((mu - 1) / x0) - mu * q) - (log(lam) - lam * e); sdv <- sqrt(mean((d - mean(d))^2)); vz <- if (sdv > 1e-12) sum(d) / (sqrt(nt) * sdv) else NaN
        a <- tabulate(tc[up], length(tids)); b <- numeric(length(tids)); w <- tapply(q, tc[up], sum); b[as.integer(names(w))] <- w; ci <- nav_ens_boot(length(tids), function(i) if (sum(b[i]) > 1e-9) 1 + sum(a[i]) / sum(b[i]) else NaN) } }
    add(g, ep, "", "n5.step_tail_exponent.mu", mu, ci, "1", nt, "steps"); add(g, ep, "", "n5.step_tail_exponent.vuong_z", vz, none, "1", nt, "steps")
    rl <- unlist(lapply(tids, function(t) nav_ens_runs(z[z$track_id == t, ]))) * dt; n <- length(rl); w <- rep(NaN, 3); mu <- NaN
    if (n >= 50 && max(rl) > min(rl) * (1 + 1e-9)) { x0 <- min(rl); q <- log(rl / x0); e <- rl - x0; mu <- 1 + n / sum(q)
      aic <- c(2 - 2 * (n * log((mu - 1) / x0) - mu * sum(q)), 2 - 2 * (-n * log(mean(e)) - n), 6 - 2 * nav_ens_composite(e)); w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w) }
    for (i in 1:4) add(g, ep, "", paste0("n18.levy_foraging_test.", c("weight_power_law", "weight_exponential", "weight_composite", "mu")[i]), c(w, mu)[i], none, "1", n, "runs", "conditional on the three candidate laws")
    pt <- if (nrow(z) >= 10) nav_ens_partition(z$planar_speed, list(unname(ts[z$track_id]), unname(tu[z$track_id]), z$track_id)) else NULL; if (is.null(pt)) pt <- rep(NaN, 4)
    for (i in 1:4) add(g, ep, "", paste0("n13.variance_partition.", c("subject", "unit", "track", "step")[i]), pt[i], none, "1", nrow(z), "steps")
  }
  refs <- if (nrow(R)) so(R$reference) else character(0)
  if (nrow(R)) for (g in so(R$group)) for (ep in so(R$epoch[R$group == g])) for (rf in so(R$reference[R$group == g & R$epoch == ep])) {
    z <- R[R$group == g & R$epoch == ep & R$reference == rf, ]; z <- z[order(z$track_id, z$frame0, method = "radix"), ]; tids <- so(z$track_id); zt <- split(z, factor(z$track_id, levels = tids))
    st <- t(vapply(zt, function(q) { f <- sort(unique(c(q$frame0, q$frame0 + 1))); d <- numeric(length(f)); d[match(q$frame0, f)] <- q$range0; d[match(q$frame0 + 1, f)] <- q$range1; m <- mean(q$range1 - q$range0)
      c(m * nrow(q), nrow(q), unlist(lapply(1:4, function(k) { j <- match(f + k, f); i <- which(!is.na(j)); c(sum((d[j[i]] - d[i] - k * m)^2), length(i)) }))) }, numeric(10)))
    ddl <- function(i) { s <- colSums(st[i, , drop = FALSE]); v <- s[1] / s[2]; if (min(s[c(4, 6, 8, 10)]) == 0 || abs(v) <= NAV_EPS_ZERO) NaN else nav_ens_ols(1:4, s[c(3, 5, 7, 9)] / s[c(4, 6, 8, 10)]) / abs(v) }
    add(g, ep, rf, "n20.drift_diffusion_length", ddl(seq_len(nrow(st))), nav_ens_boot(nrow(st), ddl), L, nrow(st), "tracks")
    j <- match(paste(z$track_id, z$epoch, z$frame0), paste(S$track_id, S$epoch, S$frame0)); hd <- S$heading[j]; h <- which(S$planar_speed[j] > 0 & !is.na(z$bearing)); cp <- NaN
    if (length(h) >= 8 * NAV_ENS_K^2) { md <- function(a) a - 2 * pi * floor(a / (2 * pi)); sec <- function(a) floor((md(a + pi) + 1e-9) / (2 * pi / NAV_ENS_K)) %% NAV_ENS_K
      a <- hd[h]; b <- md(a + z$bearing[h] + pi) - pi; if (d3) { a <- nav_octant(a, S$elevation[j[h]]); b <- nav_octant(z$target_azimuth[h], z$target_elevation[h]) } else { a <- sec(a); b <- sec(b) }; cp <- nav_ens_capacity(matrix(tabulate(b * NAV_ENS_K + a + 1, NAV_ENS_K^2), NAV_ENS_K, byrow = TRUE)) }
    add(g, ep, rf, "n11.gradient_sensing_capacity", cp, none, "bits/step", length(h), "steps", "conditional on a memoryless channel")
    ct <- gv(tids, ep, rf, "n6.commitment_time"); er <- vapply(zt, function(q) { b <- q$bearing[!is.na(q$bearing)]; if (length(b)) abs(b[length(b)]) else NaN }, 0); k <- !is.na(ct) & !is.na(er); ct <- ct[k]; er <- unname(er[k])
    add(g, ep, rf, "n11.speed_accuracy_tradeoff", if (length(ct) >= 5) nav_ens_ols(ct, er) else NaN, nav_ens_boot(length(ct), function(i) nav_ens_ols(ct[i], er[i])), paste0("rad/", Tm), length(ct), "tracks")
    if (rf == "soma") {
      us <- so(tu[tids]); a <- NULL
      for (u in us) { q <- tids[tu[tids] == u]; v <- gv(q, ep, "", "n3.mean_speed"); q <- q[!is.na(v)]; if (length(q)) a <- rbind(a, c(mean(v[!is.na(v)]), mean(vapply(q, function(t) mean(zt[[t]]$range0), 0)))) }
      a <- if (is.null(a)) matrix(0, 0, 2) else log(a[pmin(a[, 1], a[, 2]) > 0, , drop = FALSE])
      add(g, ep, rf, "n20.speed_length_allometry", if (nrow(a) >= 5) nav_ens_ols(a[, 2], a[, 1]) else NaN, nav_ens_boot(nrow(a), function(i) nav_ens_ols(a[i, 2], a[i, 1])), "1", nrow(a), "units")
      cd <- c(outward = 0, zero = 1, inward = 2); te <- numeric(0)
      for (u in us) { q <- tids[tu[tids] == u]; v <- numeric(0)
        for (a_ in q) for (b_ in q) if (a_ != b_) { X <- zt[[a_]]; Y <- zt[[b_]]; i1 <- match(Y$frame0 + 1, Y$frame0); ix <- match(Y$frame0, X$frame0); k <- which(!is.na(i1) & !is.na(ix))
          if (length(k) >= 20) v <- c(v, nav_ens_transfer(unname(cd[Y$radial_class[i1[k]]]), unname(cd[Y$radial_class[k]]), unname(cd[X$radial_class[ix[k]]]))) }
        if (length(v)) te <- c(te, mean(v)) }
      add(g, ep, rf, "n11.transfer_entropy", if (length(te)) mean(te) else NaN, nav_ens_boot(length(te), function(i) mean(te[i])), "bits/step", length(te), "units")
    }
    if (rf == "lesion" && ep == "post") {
      e0 <- unlist(ev[ts[z$track_id]]); b1 <- floor(z$range0 / NAV_ENS_BR); b2 <- floor((z$frame0 - e0) * dt / NAV_ENS_BT + 1e-9); i0 <- min(b1) - 1; j0 <- min(b2) - 1
      sm <- cn <- matrix(0, max(b1) - i0 + 2, max(b2) - j0 + 2); for (k in seq_along(b1)) { a <- b1[k] - i0 + 1; b <- b2[k] - j0 + 1; sm[a, b] <- sm[a, b] - z$range_rate[k]; cn[a, b] <- cn[a, b] + 1 }
      w <- outer(c(1, 2, 1), c(1, 2, 1)); for (a in 2:(nrow(cn) - 1)) for (b in 2:(ncol(cn) - 1)) if (cn[a, b] > 0)
        cell("n10.response_surface", g, ep, rf, a + i0 - 1, NAV_ENS_BR, b + j0 - 1, NAV_ENS_BT, sum(w * sm[a + -1:1, b + -1:1]) / sum(w * cn[a + -1:1, b + -1:1]), cn[a, b], paste0(L, "/", Tm))
    }
  }
  if (identical(refs, c("lesion", "soma"))) { A <- R[R$reference == "lesion", ]; B <- R[R$reference == "soma", ]; j <- match(paste(A$track_id, A$epoch, A$frame0), paste(B$track_id, B$epoch, B$frame0)); A <- A[!is.na(j), ]; B <- B[j[!is.na(j)], ]
    for (g in so(A$group)) for (ep in so(A$epoch[A$group == g])) { k <- A$group == g & A$epoch == ep; a <- A[k, ]; b <- B[k, ]; i <- floor((a$range0 + a$range1) / 2 / NAV_ENS_BR); h <- floor((b$range0 + b$range1) / 2 / NAV_ENS_BR)
      for (q in split(seq_along(i), paste(i, h))) if (length(q) >= 10) { cell("n7.probability_current.lesion", g, ep, "lesion and soma", i[q[1]], NAV_ENS_BR, h[q[1]], NAV_ENS_BR, sum(a$range1[q] - a$range0[q]) / (length(i) * dt * NAV_ENS_BR^2), length(q), sprintf("1/(%s*%s)", L, Tm))
        cell("n7.probability_current.soma", g, ep, "lesion and soma", i[q[1]], NAV_ENS_BR, h[q[1]], NAV_ENS_BR, sum(b$range1[q] - b$range0[q]) / (length(i) * dt * NAV_ENS_BR^2), length(q), sprintf("1/(%s*%s)", L, Tm)) } } }
  for (g in so(tg)) { D <- numeric(0); E <- numeric(0)
    for (s in so(names(sg)[sg == g])) { fs <- range(ob$frame[ob$subject_id == s]); p <- o_[o_$subject_id == s, ]; for (q in split(p$frame, p$track_id)) { D <- c(D, (max(q) - min(q) + 1) * dt); E <- c(E, min(q) > fs[1] && max(q) < fs[2]) } }
    sv <- 1; med <- NaN; n <- length(D); for (t in sort(unique(D[E == 1]))) { sv <- sv * (1 - sum(E == 1 & D == t) / sum(D >= t)); if (is.nan(med) && sv <= 0.5 + 1e-12) med <- t }
    add(g, "all", "", "n9.protrusion_lifetime.median", med, none, Tm, n, "tracks"); add(g, "all", "", "n9.protrusion_lifetime.share_seen_whole", if (n) sum(E) / n else NaN, none, "1", n, "tracks") }
  pc <- list(); nb <- NAV_ENS_RM / NAV_ENS_BG
  for (s in so(ts)) { q <- o_[o_$subject_id == s, ]
    for (e in nav_epochs(ds, s)) { z <- q[q$frame >= e[[2]] & q$frame <= e[[3]], ]; if (nrow(z) < 3) next; A <- if (d3) nav_hull3(cbind(z$x, z$y, z$z))$volume else nav_hull(z$x, z$y)[1]; if (A <= NAV_EPS2) next
      k <- paste(sg[s], e[[1]], sep = "\r"); if (is.null(pc[[k]])) pc[[k]] <- list(c = numeric(nb), e = 0, g = unname(sg[s]), ep = e[[1]])
      for (p in split(seq_len(nrow(z)), z$frame)) if (length(p) > 1) { ij <- utils::combn(p, 2); b <- floor(sqrt((z$x[ij[1, ]] - z$x[ij[2, ]])^2 + (z$y[ij[1, ]] - z$y[ij[2, ]])^2 + (if (d3) (z$z[ij[1, ]] - z$z[ij[2, ]])^2 else 0)) / NAV_ENS_BG); pc[[k]]$c <- pc[[k]]$c + tabulate(b[b < nb] + 1, nb); pc[[k]]$e <- pc[[k]]$e + ncol(ij) / A } } }
  for (p in pc) if (p$e > 0) for (b in 0:(nb - 1)) cell("n10.tip_pair_correlation", p$g, p$ep, "", b, NAV_ENS_BG, 0, 0, p$c[b + 1] / (if (d3) p$e * (4 / 3 * pi * NAV_ENS_BG^3 * ((b + 1)^3 - b^3)) else p$e * pi * NAV_ENS_BG^2 * ((b + 1)^2 - b^2)), p$c[b + 1], "1")
  if (all(c("lesion", "soma") %in% refs)) { sm <- ob[ob$role == "reference:soma", ]; j <- match(paste(tu[o_$track_id], o_$frame), paste(sm$unit_id, sm$frame)); e0 <- vapply(ts[o_$track_id], function(s) if (is.null(ev[[s]])) 1e9 else as.numeric(ev[[s]]), 0)
    k <- !is.na(j) & o_$frame >= e0; an <- atan2(o_$y[k] - sm$y[j[k]], o_$x[k] - sm$x[j[k]]); if (d3) { v3 <- cbind(o_$x[k] - sm$x[j[k]], o_$y[k] - sm$y[j[k]], o_$z[k] - sm$z[j[k]], deparse.level = 0); l3 <- nav_norm3(v3); v3 <- v3 / ifelse(l3 > 0, l3, 1); an <- seq_along(an) }; au <- tu[o_$track_id[k]]; af <- o_$frame[k]; q <- R[R$reference == "lesion" & R$epoch == "post", ]; post <- tapply(q$frame0, q$track_id, min); out <- list()
    for (u in so(au)) { q <- names(tg)[tu == u & names(tg) %in% names(post)]; ct <- gv(q, "post", "lesion", "n6.commitment_time"); q <- q[!is.na(ct)]; ct <- ct[!is.na(ct)]; if (length(q) < 2) next
      fc <- floor(nav_qtl(sort(as.numeric(post[q]) + ct / dt), 0.5) + 1e-9); O <- vapply(split(an[au == u], af[au == u]), function(b) if (length(b) >= 2 && d3) nav_norm3(colMeans(v3[b, , drop = FALSE])) else if (length(b) >= 2) sqrt(mean(cos(b))^2 + mean(sin(b))^2) else NaN, 0); O <- O[!is.nan(O)]; W <- NULL; e <- fc
      repeat { x <- O[as.character((e - NAV_ENS_W):(e - 1))]; if (anyNA(x)) break; xc <- unname(x) - mean(x); v <- mean(xc^2); W <- rbind(W, c(v, if (v > 1e-18) sum(xc[-1] * xc[-NAV_ENS_W]) / sum(xc^2) else 0)); e <- e - NAV_ENS_W }
      if (!is.null(W) && nrow(W) >= 3 && mean(W[-1, 1]) > 1e-18) { g <- unname(tg[q[1]]); out[[g]] <- rbind(out[[g]], c(W[1, 1] / mean(W[-1, 1]), W[1, 2] - mean(W[-1, 2]))) } }
    for (g in so(tg)) { v <- if (is.null(out[[g]])) matrix(0, 0, 2) else out[[g]]; for (j in 1:2) add(g, "post", "lesion", paste0("n20.critical_fluctuation_peak.", c("variance_ratio", "autocorrelation_change")[j]),
      if (nrow(v)) nav_qtl(sort(v[, j]), 0.5) else NaN, nav_ens_boot(nrow(v), function(i) nav_qtl(sort(v[i, j]), 0.5)), "1", nrow(v), "units") } }
  for (ep in so(S$epoch)) { X <- vapply(NAV_ENS_FINGER, function(f) gv(names(tg), ep, f[2], f[1]), numeric(length(tg))); X <- matrix(X, ncol = length(NAV_ENS_FINGER)); k <- stats::complete.cases(X); q <- names(tg)[k]; X <- X[k, , drop = FALSE]
    if (length(q) < 10) next; X <- sweep(X, 2, colMeans(X)); sdv <- sqrt(colMeans(X^2)); if (any(sdv <= NAV_EPS_ZERO)) next
    Z <- sweep(X, 2, sdv, "/"); E <- eigen(crossprod(Z) / nrow(Z), symmetric = TRUE); V <- E$vectors[, 1:2]; V <- sweep(V, 2, ifelse(colSums(V) < 0, -1, 1), "*"); P <- Z %*% V
    fing <- rbind(fing, data.frame(track_id = q, epoch = ep, group = unname(tg[q]), subject_id = unname(ts[q]), unit_id = unname(tu[q]), pc1 = P[, 1], pc2 = P[, 2], data_kind = kind, stringsAsFactors = FALSE))
    for (j in 1:2) add("all groups", ep, "", paste0("n13.kinematic_fingerprint.explained_pc", j), E$values[j] / sum(E$values), none, "1", length(q), "tracks") }
  bind <- function(l) if (length(l)) do.call(rbind, l) else empty
  list(ensemble_metrics = bind(rows), ensemble_maps = bind(maps), fingerprints = fing)
}
