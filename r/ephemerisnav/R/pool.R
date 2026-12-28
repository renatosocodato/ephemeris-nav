# Rung 5, protrusions of one cell sharing a polymer pool: port of python/ephemeris_nav/pool.py (same tables in, same rows out; conformance).
nav_pool_per_cell <- function(SR, tips) {
  z <- SR[SR$reference == "soma" & SR$track_id %in% tips$track_id, ]; z$unit_id <- tips$unit_id[match(z$track_id, tips$track_id)]
  keys <- unique(z[, c("unit_id", "epoch")]); keys <- keys[order(keys$unit_id, keys$epoch, method = "radix"), , drop = FALSE]
  rows <- list()
  for (i in seq_len(nrow(keys))) {
    g <- z[z$unit_id == keys$unit_id[i] & z$epoch == keys$epoch[i], ]
    tids <- sort(unique(g$track_id), method = "radix"); n <- length(tids)
    if (n < 2) next
    g$ext <- g$range0 - stats::ave(g$range0, g$track_id, FUN = min)
    fr <- sort(unique(g$frame0)); E <- R <- Cl <- matrix(NA_real_, length(fr), n)
    for (j in seq_len(n)) {
      q <- g[g$track_id == tids[j], ]; q <- q[!duplicated(q$frame0), ]; k <- match(q$frame0, fr)
      E[k, j] <- q$ext; R[k, j] <- q$range_rate; Cl[k, j] <- as.numeric(q$range_rate > NAV_EPS_ZERO)
    }
    full <- stats::complete.cases(E); E <- E[full, , drop = FALSE]; R <- R[full, , drop = FALSE]; Cl <- Cl[full, , drop = FALSE]
    xs <- c(); ys <- c()
    for (j in seq_len(n)) {
      grow <- Cl[, j] > 0.5; other <- rowSums(E[, -j, drop = FALSE])[grow]; r <- R[grow, j]
      if (length(r) >= 5) { xs <- c(xs, other - mean(other)); ys <- c(ys, r - mean(r)) }
    }
    beta <- NaN
    if (length(xs)) { sxx <- sum(xs * xs); beta <- if (sxx > NAV_EPS2) sum(xs * ys) / sxx else NaN }
    rows[[length(rows) + 1L]] <- data.frame(unit_id = keys$unit_id[i], epoch = keys$epoch[i], n_tips = n, mean_extension = mean(g$ext), pool_coupling = beta,
                                            frames_all_tips = sum(full), stringsAsFactors = FALSE)
  }
  if (length(rows)) do.call(rbind, rows) else data.frame()
}
nav_pool_slope <- function(xx, yy) { xc <- xx - mean(xx); s <- sum(xc * xc); if (s > 0) sum(xc * (yy - mean(yy))) / s else NaN }
nav_pool <- function(ds, res) {
  SR <- res$steps_reference; empty <- data.frame(); out0 <- list(pool_cells = empty, pool_groups = empty)
  if (!nrow(SR) || !any(SR$reference == "soma")) return(out0)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  tips <- ds$tracks[ds$tracks$role == "tip", c("track_id", "subject_id", "unit_id")]
  C <- nav_pool_per_cell(SR, tips)
  if (!nrow(C)) return(out0)
  kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind
  ug <- tips[!duplicated(tips$unit_id), c("unit_id", "subject_id")]
  ug$group <- as.character(ds$subjects[[gcol]][match(ug$subject_id, ds$subjects$subject_id)]); ug <- ug[!is.na(ug$group), ]
  C <- C[C$unit_id %in% ug$unit_id, ]; m <- match(C$unit_id, ug$unit_id); C$group <- ug$group[m]; C$subject_id <- ug$subject_id[m]; C$data_kind <- kind
  U <- res$unit_metrics_long
  comp <- if (!is.null(U) && nrow(U)) U[U$metric == "n9.extension_retraction_compensation" & U$reference == "soma", c("unit_id", "epoch", "value")] else data.frame(unit_id = character(0), epoch = character(0), value = numeric(0))
  G <- list(); gk <- unique(C[, c("group", "epoch")]); gk <- gk[order(gk$group, gk$epoch, method = "radix"), , drop = FALSE]
  for (i in seq_len(nrow(gk))) {
    z <- C[C$group == gk$group[i] & C$epoch == gk$epoch[i], ]; z <- z[z$mean_extension > 0, ]
    cv <- unlist(lapply(seq_len(nrow(z)), function(k) comp$value[comp$unit_id == z$unit_id[k] & comp$epoch == z$epoch[k]]))
    x <- log(as.numeric(z$n_tips)); y <- log(z$mean_extension); e <- nav_pool_slope(x, y); lo <- hi <- NaN
    if (nrow(z) >= 5) { B <- nav_boot_indices(nrow(z), 4); b <- sort(apply(B, 1, function(r) nav_pool_slope(x[r], y[r]))); b <- b[is.finite(b)]
      if (length(b)) { lo <- nav_qtl(b, 0.05); hi <- nav_qtl(b, 0.95) } }
    pc <- z$pool_coupling[!is.na(z$pool_coupling)]; pcl <- pch <- NaN
    if (length(pc) >= 3) { B <- nav_boot_indices(length(pc), 5); mm <- sort(apply(B, 1, function(r) stats::median(pc[r]))); pcl <- nav_qtl(mm, 0.05); pch <- nav_qtl(mm, 0.95) }
    cvv <- cv[!is.na(cv)]
    G[[length(G) + 1L]] <- data.frame(group = gk$group[i], epoch = gk$epoch[i], n_cells = nrow(z), sharing_exponent = e, sharing_ci90_low = lo, sharing_ci90_high = hi,
      pool_coupling_median = if (length(pc)) stats::median(pc) else NaN, pool_coupling_ci90_low = pcl, pool_coupling_ci90_high = pch,
      compensation_median = if (length(cvv)) stats::median(cvv) else NaN, tips_per_cell_median = stats::median(as.numeric(z$n_tips)), stringsAsFactors = FALSE)
  }
  G <- do.call(rbind, G); G$data_kind <- kind; G$causal_use <- "competition for a shared pool, conditional on the rung-5 reading; the unit of inference is the cell"
  list(pool_cells = C, pool_groups = G)
}
