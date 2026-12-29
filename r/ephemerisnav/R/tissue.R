# Rung 6, a tissue of cells searching their surroundings: port of python/ephemeris_nav/tissue.py (same tables in, same rows out; conformance).
nav_tissue <- function(ds, res = NULL) {
  empty <- data.frame(); out0 <- list(tissue_cells = empty, tissue_subjects = empty, tissue_groups = empty)
  obs <- ds$obs[ds$obs$role == "tip", ]
  if (!nrow(obs) || length(unique(obs$unit_id)) < 2) return(out0)
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]
  grp <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id)
  rows <- list(); srows <- list(); d3 <- nav_ndim(ds$acq) == 3L
  for (sid in sort(unique(obs$subject_id), method = "radix")) {
    g <- obs[obs$subject_id == sid, ]
    if (length(unique(g$unit_id)) < 2) next
    gg <- if (sid %in% names(grp)) unname(grp[sid]) else ""
    for (ep in nav_epochs(ds, sid)) {
      z <- g[g$frame >= ep[[2]] & g$frame <= ep[[3]], ]
      if (!nrow(z)) next
      key <- paste(floor(z$x / NAV_GRID), floor(z$y / NAV_GRID)); if (d3) key <- paste(key, floor(z$z / NAV_GRID))
      us <- sort(unique(z$unit_id), method = "radix")
      cells <- lapply(us, function(u) unique(key[z$unit_id == u])); names(cells) <- us
      cnt <- table(unlist(cells))
      for (u in us) { v <- cells[[u]]; shared <- sum(cnt[v] > 1)
        rows[[length(rows) + 1L]] <- data.frame(subject_id = sid, unit_id = u, epoch = ep[[1]], group = gg, visited_cells = length(v),
                                                neighbour_redundancy = if (length(v)) shared / length(v) else NaN, stringsAsFactors = FALSE) }
      area <- if (nrow(z) < 3) NaN else if (d3) nav_hull3(cbind(z$x, z$y, z$z))$volume else nav_hull(z$x, z$y)[1]
      srows[[length(srows) + 1L]] <- data.frame(subject_id = sid, epoch = ep[[1]], group = gg, cells = length(us), visited_cells = length(cnt),
        tissue_coverage = if (!is.na(area) && area > NAV_EPS2) length(cnt) * NAV_GRID^(if (d3) 3 else 2) / area else NaN, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(out0)
  C <- do.call(rbind, rows); Sb <- do.call(rbind, srows)
  kind <- if (is.null(ds$acq$data_kind)) "empirical" else ds$acq$data_kind; C$data_kind <- kind; Sb$data_kind <- kind
  G <- list(); gk <- unique(C[, c("group", "epoch")]); gk <- gk[order(gk$group, gk$epoch, method = "radix"), , drop = FALSE]
  for (i in seq_len(nrow(gk))) {
    z <- C[C$group == gk$group[i] & C$epoch == gk$epoch[i], ]; v <- z$neighbour_redundancy[!is.na(z$neighbour_redundancy)]; lo <- hi <- NaN
    if (length(v) >= 3) { B <- nav_boot_indices(length(v), 6); m <- sort(apply(B, 1, function(r) stats::median(v[r]))); lo <- nav_qtl(m, 0.05); hi <- nav_qtl(m, 0.95) }
    sc <- Sb[Sb$group == gk$group[i] & Sb$epoch == gk$epoch[i], ]; cv <- sc$tissue_coverage[!is.na(sc$tissue_coverage)]
    G[[length(G) + 1L]] <- data.frame(group = gk$group[i], epoch = gk$epoch[i], n_cells = length(v), n_subjects = nrow(sc),
      redundancy_median = if (length(v)) stats::median(v) else NaN, redundancy_ci90_low = lo, redundancy_ci90_high = hi,
      coverage_median = if (length(cv)) stats::median(cv) else NaN, data_kind = kind,
      causal_use = "overlap of territories between neighbouring cells; the unit of inference is the cell for redundancy and the subject for coverage", stringsAsFactors = FALSE)
  }
  list(tissue_cells = C, tissue_subjects = Sb, tissue_groups = do.call(rbind, G))
}
