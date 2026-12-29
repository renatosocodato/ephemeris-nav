# Noise floor and recoverability of every value, through the instrument twin. The definition is in python/ephemeris_nav/noise.py; the same
# replicates of the same generator are drawn here, so the three languages give the same table.
NAV_TAU <- 0.25; NAV_Z_FLOOR <- 2; NAV_PATH <- "n2.path_length"
NAV_BUILT_ON_PATH <- c("n2.straightness", "n2.tortuosity", "n2.sinuosity", "n5.persistence_length", "n6.chemotactic_index", "n6.forward_migration_index", "n12.response_gain",
                       "n15.maximum_excursion", "n15.hull_perimeter_ratio", "n15.hull_area_ratio", "n15.hull_volume_ratio", "n17.bundle_persistence_length", "n18.search_efficiency", "n20.persistence_number")
NAV_BOTH_EPOCHS <- "n12.response_gain"
NAV_ENTITY <- c(track_metrics_long = "track_id", unit_metrics_long = "unit_id", field_metrics_long = "subject_id")

# Per-axis SD of the marking error: declared, else half the root-mean-square step of the stillest reference marked anew in every frame, else not known (NA).
nav_marking_error <- function(ds, Q) {
  for (k in c("localization_error", "marking_error")) if (!is.null(ds$acq[[k]])) return(as.numeric(ds$acq[[k]]))
  g <- function(q) { m <- Q[Q$quantity == paste0("n0.reference_jitter.", q), ]; stats::setNames(m$value, m$reference) }
  rms <- g("rms_step"); if (!length(rms)) return(NA_real_)
  z <- 1 - g("share_of_steps_moved")[names(rms)]; ok <- is.finite(rms) & rms > 0 & z <= g("unmoved_by_chance")[names(rms)] + NAV_HELD_MARGIN; ok[is.na(ok)] <- FALSE
  if (!any(ok)) return(NA_real_)
  if (nav_ndim(ds$acq) == 3L) unname(g("rms_step_plane")[nav_stillest(rms[ok])]) / 2 else min(rms[ok]) / 2      # in space: its steps in the plane alone
}
nav_stillest <- function(rms) names(rms)[nav_order(rms, names(rms))[1]]
# SD of the marking error along z: declared, else the root-mean-square step along z of the stillest usable reference over sqrt(2), else that of the plane.
nav_marking_error_z <- function(ds, Q, sigma) {
  if (!is.null(ds$acq[["localization_error_z"]])) return(as.numeric(ds$acq[["localization_error_z"]]))
  g <- function(q) { m <- Q[Q$quantity == paste0("n0.reference_jitter.", q), ]; stats::setNames(m$value, m$reference) }
  rms <- g("rms_step"); if (!length(rms)) return(sigma)
  z <- 1 - g("share_of_steps_moved")[names(rms)]; ok <- is.finite(rms) & rms > 0 & z <= g("unmoved_by_chance")[names(rms)] + NAV_HELD_MARGIN; ok[is.na(ok)] <- FALSE; if (!any(ok)) return(sigma)
  s <- g("rms_step_z")[[nav_stillest(rms[ok])]]; if (isTRUE(s > 0)) s / sqrt(2) else sigma
}

nav_freeze <- function(ds) { ds$obs$x <- stats::ave(ds$obs$x, ds$obs$track_id); ds$obs$y <- stats::ave(ds$obs$y, ds$obs$track_id); if (nav_ndim(ds$acq) == 3L) ds$obs$z <- stats::ave(ds$obs$z, ds$obs$track_id); ds$obs$data_kind <- "in_silico"; ds }

nav_noise <- function(ds, res, replicates = 20L, seed = NAV_RNG_SEED) {
  key <- function(d, k) paste(k, d[[NAV_ENTITY[[k]]]], d$epoch, d$reference, d$metric, sep = "\r"); tabs <- Filter(function(k) nrow(res[[k]]) > 0, names(NAV_ENTITY))
  sigma <- nav_marking_error(ds, res$metrology); known <- !is.na(sigma); lat <- nav_recording_lattices(res$metrology)
  par <- list(sigma = if (known) sigma else 0, quantum = if (length(unique(lat)) > 1) as.list(lat) else max(lat, 0), seed = seed); still <- nav_freeze(ds)
  if (nav_ndim(ds$acq) == 3L) { lz <- res$metrology[res$metrology$quantity == "n0.recording_lattice.z", ]; lz <- stats::setNames(lz$value, lz$reference)
    par <- c(par, list(sigma_z = nav_marking_error_z(ds, res$metrology, par$sigma), quantum_z = if (length(unique(lz)) > 1) as.list(lz) else max(lz, 0))) }
  T_ <- do.call(rbind, lapply(tabs, function(k) { d <- res[[k]]; data.frame(table = k, entity = d[[NAV_ENTITY[[k]]]], epoch = d$epoch, reference = d$reference, metric = d$metric, value = d$value, key = key(d, k), stringsAsFactors = FALSE) }))
  seen <- function(base, r) { m <- nav_compute(nav_twin(base, c(par, replicate = r)), summaries = FALSE); v <- rep(NaN, nrow(T_))
    for (k in tabs) if (nrow(m[[k]])) { i <- match(T_$key, key(m[[k]], k)); h <- !is.na(i); v[h] <- m[[k]]$value[i[h]] }; v }
  draws <- function(base, first) vapply(seq_len(replicates) - 1L + first, function(r) seen(base, r), numeric(nrow(T_)))
  st <- function(m) { m <- matrix(m, nrow = nrow(T_)); m[!is.finite(m)] <- NA; n <- rowSums(!is.na(m)); a <- rowMeans(m, na.rm = TRUE); s <- sqrt(rowSums((m - a)^2, na.rm = TRUE) / (n - 1)); s[n < 2] <- NaN; list(n = n, mean = a, sd = s) }
  f <- st(draws(still, 0L)); d <- st(draws(ds, replicates)); v <- T_$value; g <- paste(T_$table, T_$epoch, T_$reference, T_$metric, sep = "\r")
  sp <- unname(tapply(v, g, function(x) { x <- x[!is.na(x)]; if (length(x) > 1) stats::sd(x) else NaN })[g]); sp[is.na(sp)] <- NaN
  tol <- 1e-9 * pmax(1, abs(v)); use <- known & is.finite(v) & f$n >= 2 & d$n >= 2; immune <- use & d$sd <= tol & abs(d$mean - v) <= tol; w <- use & !immune; hs <- w & is.finite(sp) & sp > 0
  dis <- stab <- und <- rep(NA, length(v)); dis[immune] <- stab[immune] <- und[immune] <- TRUE
  dis[w] <- abs(v[w] - f$mean[w]) > ifelse(f$sd[w] > tol[w], NAV_Z_FLOOR * f$sd[w], 0) + tol[w]; stab[hs] <- d$sd[hs] <= NAV_TAU * sp[hs] + tol[hs]; und[hs] <- abs(d$mean[hs] - v[hs]) <= NAV_TAU * sp[hs] + tol[hs]
  rec <- ifelse(is.na(stab), "unknown", ifelse(dis & stab & und, "yes", "no"))
  p <- T_$metric == NAV_PATH; one <- stats::setNames(rec[p], paste(T_$entity[p], T_$epoch[p], sep = "\r")); via <- rep(NA, length(v))
  for (i in which(T_$metric %in% NAV_BUILT_ON_PATH)) {
    s <- if (T_$metric[i] %in% NAV_BOTH_EPOCHS) rec[p & T_$entity == T_$entity[i]] else unname(one[paste(T_$entity[i], T_$epoch[i], sep = "\r")]); s[is.na(s)] <- "unknown"
    via[i] <- if ("no" %in% s) FALSE else if (length(s) && all(s == "yes")) TRUE else NA
  }
  b <- T_$metric %in% NAV_BUILT_ON_PATH & rec == "yes"; rec[b & is.na(via)] <- "unknown"; rec[b & !is.na(via) & !via] <- "no"
  data.frame(T_[c("table", "entity", "epoch", "reference", "metric", "value")], floor_mean = f$mean, floor_sd = f$sd, n_floor = as.integer(f$n), renoise_mean = d$mean, renoise_sd = d$sd, n_renoise = as.integer(d$n), between_sd = sp,
             distinguishable = dis, stable = stab, undrifted = und, path_recoverable = via, recoverable = rec, stringsAsFactors = FALSE)
}

# Writes noise_floor and recoverable into the metric tables and adds the table noise.
nav_attach_noise <- function(res, N) {
  for (k in names(NAV_ENTITY)) if (nrow(res[[k]])) {
    q <- N[N$table == k, ]; i <- match(paste(res[[k]][[NAV_ENTITY[[k]]]], res[[k]]$epoch, res[[k]]$reference, res[[k]]$metric, sep = "\r"), paste(q$entity, q$epoch, q$reference, q$metric, sep = "\r"))
    res[[k]]$noise_floor <- q$floor_mean[i]; res[[k]]$recoverable <- q$recoverable[i]
  }
  res$noise <- N; res
}
