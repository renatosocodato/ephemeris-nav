# The eight cross-level invariants, R port of python/ephemeris_nav/invariants.py (same tables in, same rows out; conformance).
# Needs core.R (nav_boot_indices, nav_qtl) and the constants the bundle wrote to tables/models/invariants_constants.json.

NAV_TO_UM <- stats::setNames(c(1, 1, 1, 1, 1e-3, 1e3), c("um", intToUtf8(c(181L, 109L)), "micrometre", "micrometer", "nm", "mm"))
nav_fg <- function(x, d) trimws(formatC(x, digits = d, format = "g"))
NAV_INV_LEVELS <- c(energy_covers_dissipation = "N8, N7", information_within_cost = "N11, N8", polymer_conservation = "N9, N8",
                    activity_consistency = "N12, N7", geometry_consistency = "N1, N6", sensing_within_physics = "N11, N10, N18",
                    load_within_mechanics = "N17, N8", control_matches_response = "N19, N12")
NAV_INV_RESPONSE <- c("m.onset_median|post", "m.rise_median|post", "lesion.n6.approach_rate|post")

nav_inv_read <- function(T_, sub, name) {
  p <- file.path(T_, sub, paste0(name, ".csv"))
  if (!file.exists(p) || file.size(p) < 3) return(NULL)
  if (name == "subjects") return(nav_csv(p, na.strings = c("", "NA", "NaN", "nan"), colClasses = "character"))
  h <- names(nav_csv(p, nrows = 1)); cc <- stats::setNames(rep("character", 6), c("unit_id", "subject_id", "track_id", "group", "epoch", "reference"))
  d <- nav_csv(p, na.strings = c("", "NA", "NaN", "nan"), colClasses = cc[names(cc) %in% h]); if (nrow(d)) d
}
nav_inv_status <- function(m, valid = TRUE) {
  if (is.null(m) || is.na(m)) return("not_computable")
  if (!valid) return("outside_validity")
  if (m >= 0) "holds" else "violated"
}
nav_l10 <- function(a, b) if (is.finite(a) && is.finite(b) && a > 0 && b > 0) log10(a / b) else NaN
nav_wrap_mod <- function(a, m) a - m * floor(a / m)

nav_invariants <- function(bundle) {
  old <- nav_collate(); on.exit(Sys.setlocale("LC_COLLATE", old))
  T_ <- file.path(bundle, "tables")
  acq <- jsonlite::fromJSON(file.path(T_, "ingest", "acquisition.json"))
  K_ <- jsonlite::fromJSON(file.path(T_, "models", "invariants_constants.json"))
  C <- K_$constants; MC <- K_$model_constants; PEND <- K_$pending; over <- unlist(K_$overridden)
  d3 <- nav_ndim(acq) == 3L; AX <- nav_axes(acq); QX <- paste0("q", AX); long <- function(v) sqrt(Reduce(`+`, lapply(v, function(u) u^2)))      # v: one vector per axis
  dt <- as.numeric(acq$frame_interval); tu <- acq$time_unit; lu <- acq$length_unit
  f_um <- if (lu %in% names(NAV_TO_UM)) unname(NAV_TO_UM[lu]) else NA_real_
  S <- nav_inv_read(T_, "ingest", "subjects"); K <- nav_inv_read(T_, "ingest", "tracks"); O <- nav_inv_read(T_, "ingest", "observations")
  gcol <- setdiff(names(S), c("dataset_id", "subject_id"))[1]
  grp <- stats::setNames(as.character(S[[gcol]]), S$subject_id); groups <- unique(unname(grp))
  tips <- K[K$role == "tip", c("track_id", "unit_id", "subject_id")]; tips$group <- unname(grp[tips$subject_id])
  tgroup <- stats::setNames(tips$group, tips$track_id); tunit <- stats::setNames(tips$unit_id, tips$track_id)
  SR <- nav_inv_read(T_, "primitives", "steps_reference"); ST <- nav_inv_read(T_, "primitives", "steps")
  if (is.null(SR)) SR <- data.frame(track_id = character(), epoch = character(), reference = character(), frame0 = integer(), range0 = numeric(),
                                    range1 = numeric(), range_rate = numeric(), bearing = numeric())     # no reference point: no rows
  SR <- SR[SR$track_id %in% names(tgroup), ]; SR$group <- unname(tgroup[SR$track_id]); SR$reference <- as.character(SR$reference)
  FG <- nav_inv_read(T_, "models", "filament_groups"); SP <- nav_inv_read(T_, "models", "sbi_posteriors"); PP <- nav_inv_read(T_, "models", "sbi_predictive")
  LT <- nav_inv_read(T_, "models", "landscape_tracks")
  dk <- if (is.null(acq$data_kind)) "empirical" else acq$data_kind; kind <- if (dk == "empirical") "hybrid" else dk
  note <- if (length(over)) paste0("constants overridden by the data set: ", paste(over, collapse = ", ")) else ""
  rows <- list()
  add <- function(inv, check, g, ep, ref, ln, l, rn, r, unit, margin, status, reason, inputs, causal) {
    rs <- c(reason, note); rs <- rs[nzchar(rs)]
    rows[[length(rows) + 1L]] <<- data.frame(invariant = inv, check = check, levels = unname(NAV_INV_LEVELS[inv]), group = g, epoch = ep, reference = ref,
      lhs_name = ln, lhs = l, rhs_name = rn, rhs = r, unit = unit, margin = margin, status = status, reason = paste(rs, collapse = "; "), inputs = inputs,
      data_kind = kind, causal_use = causal, stringsAsFactors = FALSE)
  }
  eps <- sort(unique(SR$epoch), method = "radix"); rfs <- sort(unique(SR$reference), method = "radix")
  keys <- list()
  for (g in groups) for (ep in eps) for (rf in rfs) if (any(SR$group == g & SR$epoch == ep & SR$reference == rf)) keys[[length(keys) + 1L]] <- c(g, ep, rf)
  nbar <- list()
  if (!is.null(FG)) for (i in seq_len(nrow(FG))) nbar[[paste(FG$group[i], FG$epoch[i], sep = "\r")]] <- max(FG$nucleation_rate[i] / FG$capping_rate[i], 1)
  supply <- list()

  # 1. energy covers dissipation
  for (k in keys) { g <- k[1]; ep <- k[2]; rf <- k[3]
    z <- SR[SR$group == g & SR$epoch == ep & SR$reference == rf, ]; dd <- z$range1 - z$range0
    tr <- sort(unique(z$track_id), method = "radix"); ti <- match(z$track_id, tr)
    J <- as.numeric(tapply(dd, factor(ti, levels = seq_along(tr)), sum)); out <- as.numeric(tapply(pmax(dd, 0), factor(ti, levels = seq_along(tr)), sum))
    n <- as.numeric(tabulate(ti, length(tr))); Tt <- n * dt
    cause <- "conditional on one ATP per subunit added, on N filaments of the rung-7 model (1 when not fitted) and on a steady state"
    inp <- "primitives/steps_reference, models/filament_groups"
    if (length(tr) < 3 || is.na(f_um)) {
      add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", NaN, "dissipation bound", NaN, paste0("k_B T/", tu), NaN, "not_computable",
          if (length(tr) < 3) "fewer than three tracks" else sprintf("length unit %s has no conversion to um", lu), inp, cause); next }
    m <- sum(J) / sum(Tt); s2 <- sum((J - m * Tt)^2) / sum(Tt); sig <- if (s2 > 0) 2 * m * m / s2 else NaN
    N <- nbar[[paste(g, ep, sep = "\r")]]; adv <- sum(out) / sum(Tt) * f_um
    P <- adv / C$delta_um * (if (is.null(N)) 1 else N) * C$atp_free_energy_kT; supply[[paste(g, ep, rf, sep = "\r")]] <- P
    rs <- if (!is.null(N)) sprintf("N = %s filaments (rung 7, at least 1)", nav_fg(N, 3)) else "N = 1 (rung 7 not fitted): the lowest ATP power"
    if ((is.finite(sig) && sig == 0) || m == 0) {
      add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", P, "dissipation bound", 0, paste0("k_B T/", tu), Inf, "holds", paste0(rs, "; zero mean current"), inp, cause); next }
    mg <- nav_l10(P, sig); valid <- ep != "post"
    add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", P, "dissipation bound", sig, paste0("k_B T/", tu), mg, nav_inv_status(mg, valid),
        paste0(rs, if (valid) "" else "; the uncertainty relation assumes a steady state, which the post epoch is not"), inp, cause)
  }

  # 2. information within cost
  if (!is.null(ST)) {
    J_ <- merge(SR, ST[, c("track_id", "epoch", "frame0", "heading", "planar_speed", if (d3) "elevation")], by = c("track_id", "epoch", "frame0"))
    J_ <- J_[J_$planar_speed > 0 & !is.na(J_$heading) & !is.na(J_$bearing), ]
    kk <- if (d3) 8L else as.integer(C$heading_sectors)      # in space: the eight octants
    sec <- function(a) as.integer(floor((nav_wrap_mod(a + pi, 2 * pi) + 1e-9) / (2 * pi / kk))) %% kk
    for (k in keys) { g <- k[1]; ep <- k[2]; rf <- k[3]
      z <- J_[J_$group == g & J_$epoch == ep & J_$reference == rf, ]
      cause <- "conditional on the sectors, on the information per step standing for the learning rate of the cited bound, and on the ATP power of the energy check as the dissipation available"
      inp <- "primitives/steps, primitives/steps_reference, the energy check"
      P <- supply[[paste(g, ep, rf, sep = "\r")]]
      if (nrow(z) < 2 * kk * kk || is.null(P)) {
        add("information_within_cost", "heading_target", g, ep, rf, "information rate", NaN, "cost bound", NaN, paste0("bits/", tu), NaN, "not_computable",
            if (!is.null(P)) sprintf("fewer than %d steps", 2 * kk * kk) else "no ATP power for this group, epoch and reference", inp, cause); next }
      h <- z$heading; tgt <- nav_wrap_mod(h + z$bearing + pi, 2 * pi) - pi
      if (d3) { x <- nav_octant(h, z$elevation); y <- nav_octant(z$target_azimuth, z$target_elevation) } else { x <- sec(h); y <- sec(tgt) }; n <- length(x)
      H <- function(cn) { cn <- cn[cn > 0]; p <- cn / n; -sum(p * log(p)) + (length(cn) - 1) / (2 * n) }
      I <- (H(tabulate(x + 1L, kk)) + H(tabulate(y + 1L, kk)) - H(tabulate(x * kk + y + 1L, kk * kk))) / log(2) / dt
      bound <- P / log(2)
      if (I <= 0) { add("information_within_cost", "heading_target", g, ep, rf, "information rate", I, "cost bound", bound, paste0("bits/", tu), Inf, "holds",
                        "no information above the bias correction", inp, cause); next }
      mg <- nav_l10(bound, I)
      add("information_within_cost", "heading_target", g, ep, rf, "information rate", I, "cost bound", bound, paste0("bits/", tu), mg, nav_inv_status(mg), "", inp, cause)
    }
  }

  # 3. polymer conservation
  r5 <- MC$rung5; inp <- "primitives/steps_reference, models/sbi_posteriors (rung 5)"
  cause <- "conditional on the rung-5 model (one pool, polymer proportional to tip length above r_base)"
  for (g in groups) for (ep in eps) {
    z <- SR[SR$group == g & SR$epoch == ep & SR$reference == "soma", ]
    if (!nrow(z)) next
    z$unit <- unname(tunit[z$track_id]); z$L <- pmax(z$range0 * (if (is.na(f_um)) NaN else f_um) - r5$r_base_um, 0) * r5$rho
    cm <- c()
    for (u in sort(unique(z$unit), method = "radix")) {
      gu <- z[z$unit == u, ]; trs <- unique(gu$track_id)
      if (length(trs) < 2) next
      fr <- sort(unique(gu$frame0)); W <- matrix(NA_real_, length(fr), length(trs))
      for (j in seq_along(trs)) { q <- gu[gu$track_id == trs[j], ]; q <- q[!duplicated(q$frame0), ]; W[match(q$frame0, fr), j] <- q$L }
      W <- W[stats::complete.cases(W), , drop = FALSE]
      if (nrow(W)) cm <- c(cm, max(rowSums(W)))
    }
    pr <- NULL
    if (!is.null(SP)) { q <- SP[SP$rung == 5 & SP$parameter == "pool" & as.character(SP$group) == g & as.character(SP$epoch) == ep, ]; if (nrow(q)) pr <- q$ci90_high[1] }
    if (!length(cm) || is.null(pr) || is.na(f_um)) {
      add("polymer_conservation", "shared_pool", g, ep, "soma", "committed polymer", NaN, "pool (upper 90%)", NaN, "um", NaN, "not_computable",
          if (!length(cm)) "no cell with two tips marked together" else if (is.null(pr)) "rung 5 not fitted" else sprintf("length unit %s", lu), inp, cause); next }
    lhs <- nav_qtl(sort(cm), 0.9); mg <- if (lhs > 0) nav_l10(pr, lhs) else Inf
    add("polymer_conservation", "shared_pool", g, ep, "soma", "committed polymer (90th percentile of cells)", lhs, "pool (upper 90%)", pr, "um", mg, nav_inv_status(mg),
        sprintf("%d cells", length(cm)), inp, cause)
  }

  # 4. activity consistency
  inp <- "primitives/steps_reference, models/landscape_tracks"
  cause <- "conditional on the rung-2 tether being a passive, reversible process in a steady state"
  for (k in keys) { g <- k[1]; ep <- k[2]; rf <- k[3]
    z <- SR[SR$group == g & SR$epoch == ep & SR$reference == rf, ]
    fitted <- !is.null(LT) && nrow(LT) > 0 && any(LT$epoch == ep & as.character(LT$reference) == rf & LT$track_id %in% z$track_id)
    tr <- sort(unique(z$track_id), method = "radix")
    if (!fitted || length(tr) < 3) {
      add("activity_consistency", "time_reversal", g, ep, rf, "increment asymmetry", NaN, "reversible model", 0, "1", NaN, "not_computable",
          if (!fitted) "rung 2 not fitted for this epoch and reference" else "fewer than three tracks", inp, cause); next }
    dd <- z$range1 - z$range0; ti <- factor(match(z$track_id, tr), levels = seq_along(tr))
    s2 <- as.numeric(tapply(dd^2, ti, sum)); s3 <- as.numeric(tapply(dd^3, ti, sum)); nn <- as.numeric(table(ti))
    A1 <- function(ix) (sum(s3[ix]) / sum(nn[ix])) / max(sum(s2[ix]) / sum(nn[ix]), 1e-300)^1.5
    a0 <- A1(seq_along(tr)); B <- nav_boot_indices(length(tr), 0)
    ab <- sort(apply(B, 1, A1)); lo <- nav_qtl(ab, 0.05); hi <- nav_qtl(ab, 0.95); half <- (hi - lo) / 2
    mg <- if (half > 0) min(hi, -lo) / half else NaN; valid <- ep != "post"
    add("activity_consistency", "time_reversal", g, ep, rf, "increment asymmetry", a0, "reversible model", 0, "1", mg, nav_inv_status(mg, valid),
        paste0(sprintf("90%% interval %s to %s", nav_fg(lo, 3), nav_fg(hi, 3)), if (valid) "" else "; the post epoch is not a steady state"), inp, cause)
  }

  # 5. geometry consistency
  inp <- "ingest/observations, primitives/steps_reference"; cause <- "arithmetic of the positions: no model"
  R_ <- O[startsWith(as.character(O$role), "reference:"), ]; R_$name <- sub("^reference:", "", R_$role)
  Tp <- O[O$track_id %in% names(tgroup), c("track_id", "subject_id", "unit_id", "frame", AX)]
  pos <- list()
  for (rf in rfs) {
    q <- R_[R_$name == rf, ]; q$unit_id[is.na(q$unit_id)] <- ""; sub_ <- all(q$unit_id == "")
    on <- if (sub_) c("subject_id", "frame") else c("unit_id", "frame")
    qq <- q[, c(on, AX)]; names(qq) <- c(on, QX); pos[[rf]] <- merge(Tp, qq, by = on)
  }
  for (k in keys) { g <- k[1]; ep <- k[2]; rf <- k[3]
    z <- SR[SR$group == g & SR$epoch == ep & SR$reference == rf, c("track_id", "frame0", "range0", "range1")]
    P0 <- pos[[rf]][, c("track_id", "frame", AX, QX)]
    a0 <- P0; names(a0)[2] <- "frame0"; a <- merge(z, a0, by = c("track_id", "frame0"))
    a1 <- P0; a1$frame0 <- a1$frame - 1; a1$frame <- NULL; names(a1)[names(a1) %in% c(AX, QX)] <- paste0(names(a1)[names(a1) %in% c(AX, QX)], "_1")
    a <- merge(a, a1, by = c("track_id", "frame0"))
    if (!nrow(a)) next
    w <- long(lapply(AX, function(k) (a[[paste0(k, "_1")]] - a[[paste0("q", k, "_1")]]) - (a[[k]] - a[[paste0("q", k)]])))
    ex <- max(abs(a$range1 - a$range0) - w); sc <- if (any(w > 0)) nav_qtl(sort(w[w > 0]), 0.5) else 1
    tol <- 1e-9 * max(1, max(abs(a$range0))); mg <- (tol - ex) / sc
    add("geometry_consistency", "reverse_triangle", g, ep, rf, "largest |range change| - |relative step|", ex, "numerical zero", tol, lu, mg, nav_inv_status(mg),
        sprintf("%d steps", nrow(a)), inp, cause)
  }
  refs <- sort(as.character(names(pos)), method = "radix")
  if (length(refs) >= 2) for (i in 1:(length(refs) - 1)) for (j in (i + 1):length(refs)) {
    r1 <- refs[i]; r2 <- refs[j]
    p1 <- pos[[r1]]; p2 <- pos[[r2]]; names(p1)[names(p1) %in% QX] <- paste0(QX, 1); names(p2)[names(p2) %in% QX] <- paste0(QX, 2)
    m_ <- merge(p1, p2, by = c("track_id", "subject_id", "unit_id", "frame", AX))
    if (!nrow(m_)) next
    m_$group <- unname(tgroup[m_$track_id])
    gap <- function(p, q) long(Map(function(i, j) m_[[i]] - m_[[j]], p, q)); d1 <- gap(AX, paste0(QX, 1)); d2 <- gap(AX, paste0(QX, 2)); D <- gap(paste0(QX, 1), paste0(QX, 2))
    m_$ex <- pmax(abs(d1 - d2) - D, D - (d1 + d2)); m_$sc <- D
    for (g in unique(m_$group)) { gg <- m_[m_$group == g, ]
      ex <- max(gg$ex); sc <- nav_qtl(sort(gg$sc), 0.5); if (sc == 0) sc <- 1; tol <- 1e-9 * max(1, max(gg$sc)); mg <- (tol - ex) / sc
      add("geometry_consistency", "two_centre_triangle", g, "all frames", paste(r1, "and", r2), "largest triangle excess", ex, "numerical zero", tol, lu, mg,
          nav_inv_status(mg), sprintf("%d frames", nrow(gg)), inp, cause) }
  }

  # 6. sensing within physics
  PG <- nav_inv_read(T_, "models", "physical_groups")
  for (g in groups) { z <- if (!is.null(PG)) PG$value[as.character(PG$group) == g & PG$epoch == "post" & PG$metric == "n11.sensing_limit_ratio"] else numeric(0); r <- if (length(z) && !is.na(z[1])) z[1] else NaN; mg <- nav_l10(r, 1)
    add("sensing_within_physics", "sensing_limit", g, "post", "lesion", "angular error / smallest possible", r, "limit", 1, "1", mg, nav_inv_status(mg),
        if (is.nan(mg) && !is.null(PEND$sensing_within_physics)) PEND$sensing_within_physics else "", "models/physical_groups", "conditional on a perfect absorber of the tip radius and the declared cue") }

  # 7. load within mechanics
  r7 <- MC$rung7; inp <- "models/filament_groups, primitives/steps_reference"
  cause <- "conditional on the rung-7 model (Brownian ratchet, Poisson filament number, equal load sharing)"
  f1 <- C$kT_pN_nm / (C$delta_um * 1000) * log(r7$kon_per_min / r7$koff_per_min)
  for (g in groups) for (ep in eps) {
    r <- if (!is.null(FG)) FG[as.character(FG$group) == g & as.character(FG$epoch) == ep, ] else NULL
    if (is.null(r) || !nrow(r)) {
      for (ck in c("stall", "buckling")) add("load_within_mechanics", ck, g, ep, "soma", "", NaN, "", NaN, if (ck == "stall") "pN" else "um", NaN, "not_computable",
                                             "rung 7 not fitted", inp, cause)
      next }
    F <- r$load_force[1]; N <- nbar[[paste(g, ep, sep = "\r")]]; mg <- nav_l10(N * f1, F)
    add("load_within_mechanics", "stall", g, ep, "soma", "load", F, "stall force of N filaments", N * f1, "pN", mg, nav_inv_status(mg),
        sprintf("N = %s; one filament %s pN", nav_fg(N, 3), nav_fg(f1, 3)), inp, cause)
    z <- SR[SR$group == g & SR$epoch == ep & SR$reference == "soma", ]
    if (!nrow(z) || is.na(f_um)) {
      add("load_within_mechanics", "buckling", g, ep, "soma", "protrusion length", NaN, "buckling length", NaN, "um", NaN, "not_computable",
          if (!is.na(f_um)) "no soma ranges" else sprintf("length unit %s", lu), inp, cause); next }
    mx <- tapply(pmax(z$range0, z$range1), z$track_id, max); Lm <- nav_qtl(sort(as.numeric(mx)), 0.5) * f_um
    I <- if (C$bundle_moment == "weak") N else 0.5 * N * N
    Lb <- (pi / 2) * sqrt(C$kT_pN_nm * 1e-3 * C$persistence_length_um * I / F); mg <- nav_l10(Lb, Lm)
    add("load_within_mechanics", "buckling", g, ep, "soma", "protrusion length (median longest range)", Lm, "buckling length", Lb, "um", mg, nav_inv_status(mg),
        paste0("I(N) ", if (C$bundle_moment == "weak") "= N" else "= N^2/2"), inp, cause)
  }

  # 8. control matches response
  inp <- "models/sbi_predictive (rung 4)"; cause <- "conditional on the rung-4 model, its prior and the reference table"
  for (g in groups) {
    q <- if (!is.null(PP)) PP[PP$rung == 4 & as.character(PP$group) == g, ] else NULL
    if (is.null(q) || !nrow(q)) { add("control_matches_response", "response", g, "post", "lesion", "observed", NaN, "predictive median", NaN, "", NaN, "not_computable",
                                      "rung 4 not fitted", inp, cause); next }
    want <- c(NAV_INV_RESPONSE, sort(q$summary[startsWith(q$summary, "m.app_t") & endsWith(q$summary, "|post")], method = "radix"))
    for (s in want) { r <- q[q$summary == s, ]
      if (!nrow(r)) next
      r <- r[1, ]; lo <- r$predictive_low; hi <- r$predictive_high; half <- (hi - lo) / 2
      mg <- if (half > 0) 1 - abs(r$observed - (lo + hi) / 2) / half else NaN
      add("control_matches_response", strsplit(s, "|", fixed = TRUE)[[1]][1], g, "post", "lesion", "observed", r$observed, "predictive median", r$predictive_median, "",
          mg, nav_inv_status(mg), sprintf("90%% predictive interval %s to %s", nav_fg(lo, 4), nav_fg(hi, 4)), inp, cause) }
  }
  do.call(rbind, rows)
}
