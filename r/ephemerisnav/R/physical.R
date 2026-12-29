# Bridge cards: port of python/ephemeris_nav/physical.py (same tables in, same rows out; conformance).
NAV_PHYS_AVOGADRO <- 602.214; NAV_PHYS_K <- 8L
nav_physics <- function(acq, path) { cc <- jsonlite::fromJSON(path); ov <- acq$physics; k <- as.character(intersect(names(ov), names(cc))); for (i in k) cc[i] <- list(ov[[i]]); list(c = cc, over = sort(k, method = "radix")) }
nav_phys_quantum <- function(f, l) {
  if (!length(f)) return(NaN)
  g <- cumsum(c(TRUE, diff(f) != 1)); x <- l[g %in% which(tabulate(g) >= 3)]; if (length(x) >= 10) mean((x - mean(x))^2) / mean(x) else NaN
}
nav_phys_sensing <- function(c) {
  y <- 3 * pi * c$cue_diffusion_um2_min * c$tip_radius_um^3 * c$sensing_time_min * c$cue_uM * NAV_PHYS_AVOGADRO * c$cue_gradient_per_um^2
  sqrt(pi * y / 2) * (besselI(y, 0, TRUE) + besselI(y, 1, TRUE))
}
nav_phys_sensing3 <- function(c) {       # the same mean cosine for a direction read in space: the same noise on each of three axes
  r <- sqrt(4 * 3 * pi * c$cue_diffusion_um2_min * c$tip_radius_um^3 * c$sensing_time_min * c$cue_uM * NAV_PHYS_AVOGADRO * c$cue_gradient_per_um^2)
  if (r > 1e-2) (1 - 1 / (r * r)) * (1 - 2 * stats::pnorm(-r)) + sqrt(2 / pi) * exp(-r * r / 2) / r else 2 * sqrt(2) * r / (3 * sqrt(pi))
}
nav_physical <- function(ds, res, constants) {
  A <- ds$acq; d3 <- nav_ndim(A) == 3L; empty <- data.frame(); out0 <- list(physical_tracks = empty, physical_groups = empty); S <- res$steps; R <- res$steps_reference; M <- res$track_metrics_long
  um <- c(um = 1, micrometre = 1, micrometer = 1, nm = 1e-3, mm = 1e3); um[["\u00b5m"]] <- 1; mn <- c(min = 1, s = 1 / 60, h = 60); fl <- unname(um[A$length_unit]); ft <- unname(mn[A$time_unit])
  if (is.na(fl) || is.na(ft) || !nrow(S)) return(out0)
  P <- nav_physics(A, constants); c <- P$c; dt <- as.numeric(A$frame_interval) * ft; kind <- if (is.null(A$data_kind) || A$data_kind == "empirical") "hybrid" else A$data_kind
  gcol <- setdiff(names(ds$subjects), c("dataset_id", "subject_id"))[1]; sg <- stats::setNames(as.character(ds$subjects[[gcol]]), ds$subjects$subject_id); so <- function(v) sort(unique(as.character(v)), method = "radix")
  RA <- "conditional on filaments that push by adding subunits"; EN <- "conditional on one ATP per subunit added and the stated number of filaments"; DR <- "conditional on a sphere of the tip radius in the stated fluid"; FA <- paste(RA, "and on the free actin assumed")
  mk <- function(t, e, r, m) paste(t, e, r, m, sep = "\r"); ok <- !is.na(M$value); val <- stats::setNames(M$value[ok], mk(M$track_id[ok], M$epoch[ok], ifelse(is.na(M$reference[ok]), "", M$reference[ok]), M$metric[ok]))
  who <- M[!duplicated(M[, c("track_id", "epoch")]), c("track_id", "epoch", "subject_id", "unit_id")]; who <- who[who$subject_id %in% names(sg), ]; who <- who[order(who$track_id, who$epoch, method = "radix"), ]
  gv <- function(m, r = "") { v <- unname(val[mk(who$track_id, who$epoch, r, m)]); ifelse(is.na(v), NaN, v) }
  key <- paste(who$track_id, who$epoch, sep = "\r"); sk <- paste(S$track_id, S$epoch, sep = "\r"); dur <- tabulate(match(sk, key), nrow(who)) * dt
  kd <- c$kT_pN_nm / (c$delta_um * 1000); v0 <- c$delta_um * (c$kon_per_uM_min * c$free_actin_uM - c$koff_per_min); N <- c$filaments_per_tip; a <- c$tip_radius_um; gam <- 6 * pi * c$viscosity_mPa_s * 1e-3 * a / 60; rows <- list(); G <- list()
  add <- function(i, ref, metric, v, unit, cause) if (length(i)) rows[[length(rows) + 1L]] <<- data.frame(track_id = who$track_id[i], epoch = who$epoch[i], reference = ref, metric = metric, value = ifelse(is.na(v), NaN, v), unit = unit,
    group = unname(sg[who$subject_id[i]]), subject_id = who$subject_id[i], unit_id = who$unit_id[i], data_kind = kind, causal_use = cause, stringsAsFactors = FALSE)
  all <- seq_len(nrow(who)); sp <- gv("n3.mean_speed") * fl / ft; cost <- ifelse(dur > 0, N * gv("n2.path_length") * fl / (c$delta_um * dur), NaN)
  add(all, "", "n8.surveillance_energy_cost", cost, "ATP/min", EN); add(all, "", "n18.coverage_per_energy", ifelse(!is.na(cost) & cost > 0, (if (d3) gv("n2.explored_volume_rate") * fl else gv("n2.explored_area_rate")) * fl^2 / ft / cost, NaN), if (d3) "um^3/ATP" else "um^2/ATP", EN)
  add(all, "", "n17.drag_force", gam * sp, "pN", DR); add(all, "", "n17.reynolds_number", c$density_kg_m3 * sp * 1e-6 / 60 * a * 1e-6 / (c$viscosity_mPa_s * 1e-3), "1", DR)
  add(all, "", "n8.pause_gtpase_ratio", gv("n3.pause_durations.mean") * ft / c$gtpase_cycle_min, "1", "conditional on pauses timed by a GTPase cycle")
  refs <- if (nrow(R)) so(R$reference) else character(0); rk <- if (nrow(R)) match(paste(R$track_id, R$epoch, sep = "\r"), key) else integer(0)
  for (r in refs) { k <- which(R$reference == r & !is.na(rk)); f <- factor(rk[k], levels = all); w <- as.numeric(tapply(R$range_rate[k]^2, f, sum)); n <- tabulate(rk[k], nrow(who)); w <- gam * w * (fl / ft)^2 * dt / (c$kT_pN_nm * 1e-3)
    add(all, r, "n7.work_toward_target", w, "k_B T", DR); add(all, r, "n7.power_toward_target", w / (n * dt), "k_B T/min", DR) }
  k <- which(R$reference == "soma" & !is.na(rk)); i <- sort(unique(rk[k]))
  if (length(i)) {
    v <- (gv("n4.growth_velocity", "soma") * fl / ft)[i]; s <- (gv("n4.shrink_velocity", "soma") * fl / ft)[i]; C <- (v / c$delta_um + c$koff_per_min) / c$kon_per_uM_min; L <- as.numeric(tapply(R$range0[k], factor(rk[k], levels = i), mean)) * fl
    add(i, "soma", "n8.subunit_addition_rate", v / c$delta_um, "1/min", RA); add(i, "soma", "n8.depolymerization_rate", s / c$delta_um, "1/min", "upper bound: retraction by subunit loss alone")
    add(i, "soma", "n8.implied_monomer_concentration", ifelse(!is.na(C) & C <= c$linear_limit_uM, C, NaN), "uM", RA); ok <- !is.na(v) & v > 0 & v < v0; ld <- rep(NaN, length(v)); ld[ok] <- kd * log(v0 / v[ok]); add(i, "soma", "n8.ratchet_load", ld, "pN", FA)
    add(i, "soma", "n8.rate_limiting_polymer.actin", v / v0, "1", FA); add(i, "soma", "n8.rate_limiting_polymer.microtubule", v / c$microtubule_um_min, "1", "conditional on growth by microtubules")
    add(i, "soma", "n8.catastrophe_capping_ratio", gv("n4.catastrophe_frequency", "soma")[i] / ft / (c$kcap_per_uM_min * c$capping_protein_uM), "1", "conditional on retraction started by capping")
    aq <- vapply(i, function(j) { z <- R[k[rk[k] == j], ]; z <- z[z$radial_class == "outward", ]; z <- z[order(z$frame0), ]; nav_phys_quantum(z$frame0, (z$range1 - z$range0) * fl) }, 0); add(i, "soma", "n8.advance_quantum", aq, "um", "conditional on a one-way stepper; marking error raises it")
    add(i, "soma", "n20.damkohler_number", c$kon_per_uM_min * N * L / (NAV_PHYS_AVOGADRO * pi * a^2 * c$actin_diffusion_um2_min), "1", "conditional on monomer supplied by diffusion along a process of the tip radius")
  }
  T_ <- do.call(rbind, rows); none <- base::c(NaN, NaN)
  grp <- function(g, ep, ref, metric, v, ci, unit, n, of, cause) G[[length(G) + 1L]] <<- data.frame(group = g, epoch = ep, reference = ref, metric = metric, value = v, ci90_low = ci[1], ci90_high = ci[2], unit = unit, n = as.integer(n), n_of = of,
    data_kind = kind, causal_use = cause, stringsAsFactors = FALSE)
  for (z in split(T_, paste(T_$group, T_$epoch, T_$reference, T_$metric, sep = "\r"))) { v <- sort(z$value[!is.na(z$value)]); grp(z$group[1], z$epoch[1], z$reference[1], z$metric[1], if (length(v)) mean(v) else NaN, nav_boot_ci(v), z$unit[1], length(v), "tracks", z$causal_use[1]) }
  if (nrow(R)) { j <- match(paste(R$track_id, R$epoch, R$frame0), paste(S$track_id, S$epoch, S$frame0)); hd <- S$heading[j]; ps <- S$planar_speed[j]; rg <- unname(sg[who$subject_id[rk]]); md <- function(x) x - 2 * pi * floor(x / (2 * pi)); K <- NAV_PHYS_K
    sec <- function(x) floor((md(x + pi) + 1e-9) / (2 * pi / K)) %% K
    for (z in split(which(!is.na(rg)), paste(rg, R$epoch, R$reference, sep = "\r")[!is.na(rg)])) { g <- rg[z[1]]; ep <- R$epoch[z[1]]; ref <- R$reference[z[1]]; z <- z[ps[z] > 0 & !is.na(R$bearing[z])]; n <- length(z); b <- NaN
      cg <- T_$value[T_$group == g & T_$epoch == ep & T_$metric == "n8.surveillance_energy_cost"]; cg <- mean(cg[!is.na(cg)])
      if (n >= 2 * K^2 && !is.na(cg) && cg > 0) { x <- hd[z]; y <- md(x + R$bearing[z] + pi) - pi; if (d3) { u <- nav_octant(x, S$elevation[j[z]]); w <- nav_octant(R$target_azimuth[z], R$target_elevation[z]) } else { u <- sec(x); w <- sec(y) }; q <- matrix(tabulate(u * K + w + 1, K^2), K, byrow = TRUE); H <- function(k) { k <- k[k > 0]; p <- k / n; -sum(p * log(p)) + (length(k) - 1) / (2 * n) }
        b <- (H(rowSums(q)) + H(colSums(q)) - H(q)) / log(2) / dt / cg }
      grp(g, ep, ref, "n11.bits_per_atp", b, none, "bits/ATP", n, "steps", EN)
      if (ref == "lesion") { r <- NaN
        if (n && !is.null(c$cue_uM) && !is.null(c$cue_diffusion_um2_min) && !is.null(c$cue_gradient_per_um) && !is.null(c$sensing_time_min)) { ob <- mean(cos(R$bearing[z])); best <- if (d3) nav_phys_sensing3(c) else nav_phys_sensing(c)
          r <- if (ob >= 1 - 1e-12) 0 else if (ob > 0 && best > 0 && best < 1) sqrt(log(ob) / log(best)) else NaN }
        grp(g, ep, ref, "n11.sensing_limit_ratio", r, none, "1", n, "steps", "conditional on a perfect absorber of the tip radius and the declared cue") } } }
  f1 <- kd * log(c$free_actin_uM / c$critical_uM)
  grp("constants", "all", "", "n8.atp_per_length", N / c$delta_um, none, "ATP/um", 1, "constants", EN)
  grp("constants", "all", "", "n8.min_filament_number", c$tube_force_pN / (c$load_sharing * f1), none, "count", 1, "constants", paste0("filaments that hold the membrane tube force; ", RA))
  grp("constants", "all", "", "n17.membrane_tension_load", 2 * pi * sqrt(2 * c$bending_pN_um * c$tension_pN_um), none, "pN", 1, "constants", "conditional on a membrane tube of the stated rigidity and tension")
  Gt <- do.call(rbind, G); Gt$overridden <- paste(P$over, collapse = ", "); list(physical_tracks = T_, physical_groups = Gt)
}
