# Geometry of positions with z (n_dim: 3): port of python/ephemeris_nav/space.py (same definitions, in spec/three_dimensions.yaml; conformance).
# Vectors are the rows of a matrix with the columns x, y, z. Nothing here but nav_ndim and nav_axes runs for a data set in the plane.
NAV_BALL <- 2; NAV_LATTICE3 <- 0.25      # radius of the visited ball and side of the lattice that measures it
NAV_FLAT <- 1e-9                         # a length at or below this share of the extent of the points counts as zero
NAV_PLANE_ONLY <- c("n2.convex_hull_perimeter", "n2.explored_area_rate", "n15.hull_perimeter_ratio")      # no counterpart in space
NAV_MAX_CAP <- 60                        # up to this many directions the largest empty cap is searched among all their triples

nav_ndim <- function(acq) if (is.numeric(acq$n_dim) && isTRUE(acq$n_dim == 3)) 3L else 2L
nav_axes <- function(acq) c("x", "y", "z")[seq_len(nav_ndim(acq))]
nav_rows <- function(v) if (is.matrix(v)) v else matrix(v, nrow = 1)
nav_norm3 <- function(v) { v <- nav_rows(v); sqrt(v[, 1]^2 + v[, 2]^2 + v[, 3]^2) }
nav_dot3 <- function(a, b) { a <- nav_rows(a); b <- nav_rows(b); a[, 1] * b[, 1] + a[, 2] * b[, 2] + a[, 3] * b[, 3] }
nav_cross <- function(a, b) { a <- nav_rows(a); b <- nav_rows(b)
  cbind(a[, 2] * b[, 3] - a[, 3] * b[, 2], a[, 3] * b[, 1] - a[, 1] * b[, 3], a[, 1] * b[, 2] - a[, 2] * b[, 1], deparse.level = 0) }
# Angle between two vectors, 0 to pi; a reversal within 1e-9 is pi and a parallel pair within 1e-9 is 0.
nav_angle <- function(a, b) { w <- atan2(nav_norm3(nav_cross(a, b)), nav_dot3(a, b)); w[which(pi - w < 1e-9)] <- pi; w[which(w < 1e-9)] <- 0; w }
# Signed angle between the plane of a, b and the plane of b, c; missing when three steps do not span two planes.
nav_torsion <- function(a, b, c) {
  n1 <- nav_cross(a, b); n2 <- nav_cross(b, c); la <- nav_norm3(a); lb <- nav_norm3(b); lc <- nav_norm3(c)
  w <- atan2(lb * nav_dot3(a, n2), nav_dot3(n1, n2)); w[which(pi - abs(w) < 1e-9)] <- pi; w[which(abs(w) < 1e-9)] <- 0
  w[nav_norm3(n1) <= NAV_FLAT * la * lb | nav_norm3(n2) <= NAV_FLAT * lb * lc] <- NaN; w
}
# 1 when the recorded axes are right-handed, -1 when left-handed; right-handed when z_orientation is not declared.
nav_handedness <- function(acq) { z <- acq$z_orientation; if (is.null(z) || is.na(z) || identical(acq$axis_orientation, "y_down") == identical(z, "into_sample")) 1 else -1 }

nav_unique_rows <- function(P) {         # sorted by x, then y, then z
  P <- P[order(P[, 1], P[, 2], P[, 3]), , drop = FALSE]; n <- nrow(P); if (n < 2) return(P)
  P[c(TRUE, rowSums(P[-1, , drop = FALSE] != P[-n, , drop = FALSE]) > 0), , drop = FALSE]
}
nav_row_max <- function(S) S[cbind(seq_len(nrow(S)), max.col(S, "first"))]
# Convex hull in space: area of its surface (a flat hull counts both faces), volume, and the outward unit normals N and offsets c of its faces
# (N x <= c inside; NULL for a flat hull). From a tetrahedron of extreme points, each point outside replaces the faces it sees by a fan on their outline.
nav_hull3 <- function(P) {
  P <- nav_unique_rows(P); none <- list(area = 0, volume = 0, N = NULL, c = NULL); n <- nrow(P)
  if (n < 3) return(none)
  o <- P[1, ]; Q <- cbind(P[, 1] - o[1], P[, 2] - o[2], P[, 3] - o[3], deparse.level = 0); d <- nav_norm3(Q); i1 <- which.max(d); ext <- d[i1]; tol <- NAV_FLAT * ext
  e1 <- Q[i1, ] / ext; w <- Q - outer(as.numeric(Q %*% e1), e1); r <- nav_norm3(w); i2 <- which.max(r)
  if (r[i2] <= tol) return(none)
  e2 <- w[i2, ] / r[i2]; h <- as.numeric(Q %*% as.numeric(nav_cross(e1, e2))); i3 <- which.max(abs(h))
  if (abs(h[i3]) <= tol) { none$area <- 2 * nav_hull(as.numeric(Q %*% e1), as.numeric(Q %*% e2))[1]; return(none) }
  mid <- (Q[1, ] + Q[i1, ] + Q[i2, ] + Q[i3, ]) / 4
  normals <- function(F) { a <- Q[F[, 1], , drop = FALSE]; m <- nav_cross(Q[F[, 2], , drop = FALSE] - a, Q[F[, 3], , drop = FALSE] - a); l <- nav_norm3(m); z <- l <= 1e-3 * tol * ext; m[z, ] <- 0; l[z] <- 1; m / l }
  F <- rbind(c(1, i1, i2), c(1, i1, i3), c(1, i2, i3), c(i1, i2, i3), deparse.level = 0); a <- Q[F[, 1], , drop = FALSE]
  out <- nav_dot3(nav_cross(Q[F[, 2], , drop = FALSE] - a, Q[F[, 3], , drop = FALSE] - a), sweep(a, 2, mid)) > 0; F[!out, 2:3] <- F[!out, 3:2]
  N <- normals(F); C <- nav_dot3(N, Q[F[, 1], , drop = FALSE]); at <- setdiff(seq_len(n), c(1, i1, i2, i3))
  while (length(at)) {
    m <- nav_row_max(tcrossprod(Q[at, , drop = FALSE], N) - rep(C, each = length(at))); far <- m > tol; at <- at[far]; m <- m[far]      # the points still outside, and by how much
    if (!length(at)) break
    k <- at[which.max(m)]; at <- at[at != k]; see <- as.numeric(N %*% Q[k, ]) - C > tol                                                 # the farthest one next
    G <- F[see, , drop = FALSE]; e1_ <- as.numeric(t(G)); e2_ <- as.numeric(t(G[, c(2, 3, 1), drop = FALSE])); rim <- !(e2_ * (n + 1) + e1_) %in% (e1_ * (n + 1) + e2_)
    new <- cbind(e1_[rim], e2_[rim], rep(k, sum(rim)), deparse.level = 0); F <- rbind(F[!see, , drop = FALSE], new); M <- normals(new)
    N <- rbind(N[!see, , drop = FALSE], M); C <- c(C[!see], nav_dot3(M, Q[new[, 1], , drop = FALSE]))
  }
  a <- Q[F[, 1], , drop = FALSE]; m <- nav_cross(Q[F[, 2], , drop = FALSE] - a, Q[F[, 3], , drop = FALSE] - a); ok <- nav_norm3(N) > 0.5
  list(area = sum(nav_norm3(m)) / 2, volume = abs(sum(nav_dot3(sweep(a, 2, mid), m))) / 6, N = N[ok, , drop = FALSE], c = C[ok] + as.numeric(N[ok, , drop = FALSE] %*% o))
}

# Angular radius of the largest cap of the sphere that holds none of the unit vectors in the rows of U.
nav_empty_cap <- function(U) {
  U <- nav_unique_rows(round(U, 12)); n <- nrow(U); if (n == 1) return(pi)
  i <- rep(seq_len(n - 1), (n - 1):1); j <- sequence((n - 1):1, 2:n); C <- -(U[i, , drop = FALSE] + U[j, , drop = FALSE])
  if (n > 2 && n <= NAV_MAX_CAP) { more <- lapply(seq_len(n - 2), function(a) { k <- which(i > a); u <- rep(1, length(k)) %o% U[a, ]; nav_cross(U[i[k], , drop = FALSE] - u, U[j[k], , drop = FALSE] - u) }); more <- do.call(rbind, more); C <- rbind(C, more, -more) }
  l <- nav_norm3(C); C <- C[l > 1e-9, , drop = FALSE] / l[l > 1e-9]
  if (!nrow(C)) return(pi / 2)                       # two opposite directions: any point of the circle between them
  acos(min(max(min(nav_row_max(tcrossprod(C, U))), -1), 1))
}
# Sector 0 to 7 of the sphere: the quadrant of the azimuth, and 4 more above the plane. A direction on an edge goes to the upper sector.
nav_octant <- function(az, el) floor((az - 2 * pi * floor(az / (2 * pi)) + 1e-9) / (pi / 2)) %% 4 + 4 * (sin(el) >= -1e-9)
nav_langevin <- function(k) if (k < 1e-4) k / 3 else 1 / tanh(k) - 1 / k      # mean cosine of a von Mises-Fisher distribution
# Concentration of a von Mises-Fisher distribution whose mean cosine is m: 0 when m is not positive, missing when m is 1.
nav_vmf_kappa <- function(m) {
  if (m >= 1 - 1e-9) return(NaN)
  if (m <= 1e-9) return(0)
  lo <- 1e-9; hi <- 1 / (1 - m) + 1
  for (i in 1:200) { k <- 0.5 * (lo + hi); if (nav_langevin(k) < m) lo <- k else hi <- k }
  0.5 * (lo + hi)
}

# Volume of the union of balls of radius NAV_BALL about the positions, by counting the centres of a lattice of side NAV_LATTICE3.
nav_explored_volume <- function(P) {
  h <- NAV_LATTICE3; k <- ceiling(NAV_BALL / h) + 1; o <- -k:k; m <- length(o); I <- rep(o, m * m); J <- rep(rep(o, each = m), m); K <- rep(o, each = m * m); P <- nav_unique_rows(P)
  out <- lapply(seq_len(nrow(P)), function(p) { q <- P[p, ]; g <- floor(q / h); d <- function(a) ((g[a] + o + 0.5) * h - q[a])^2; w <- which(outer(outer(d(1), d(2), "+"), d(3), "+") <= NAV_BALL^2 + 1e-9)
    ((g[1] + I[w] + 65536) * 131072 + (g[2] + J[w] + 65536)) * 131072 + (g[3] + K[w] + 65536) })      # below 2^53: exact in every language
  length(unique(unlist(out))) * h^3
}
# 1 - 3 (l1 l2 + l2 l3 + l3 l1) / (l1 + l2 + l3)^2 from the traces of the gyration tensor and of its square.
nav_gyration3 <- function(P) { S <- crossprod(sweep(P, 2, colMeans(P))) / nrow(P); t <- sum(diag(S)); if (t > 1e-18) (3 * sum(S * S) - t * t) / (2 * t * t) else NaN }
nav_hull_cache <- new.env()
# Surface and volume of a hull over their expectations for n isotropic Gaussian steps of variance s2 per axis.
nav_hull_ratios <- function(h, s2, n) {
  key <- as.character(n)
  if (is.null(nav_hull_cache[[key]])) { q <- (1:n)^-0.5; c2 <- numeric(n); if (n > 1) for (m in 2:n) c2[m] <- sum(q[1:(m - 1)] * q[(m - 1):1])      # sums of (i j)^-1/2 over i + j = m
    Q <- cumsum(q); assign(key, c(sum(c2), if (n > 2) sum(c2[2:(n - 1)] * Q[(n - 2):1]) else 0), envir = nav_hull_cache) }
  a <- nav_hull_cache[[key]]
  c(if (a[1] > 0) h$area / (2 * s2 * a[1]) else NaN, if (a[2] > 0) h$volume / (s2^1.5 * 2 * sqrt(2 / pi) / 6 * a[2]) else NaN)
}
# Turns of the radius vectors R[i, ] to R[i + 1, ], i in idx, about the axis of their mean angular momentum; missing without an axis.
nav_winding <- function(R, idx) {
  A <- R[idx, , drop = FALSE]; B <- R[idx + 1L, , drop = FALSE]; M <- colSums(nav_cross(A, B)); l <- nav_norm3(M); if (l <= 1e-9) return(NaN)
  w <- M / l; A <- A - outer(as.numeric(A %*% w), w); B <- B - outer(as.numeric(B %*% w), w); k <- nav_norm3(A) > 1e-9 & nav_norm3(B) > 1e-9
  sum(atan2(as.numeric(nav_cross(A, B) %*% w), nav_dot3(A, B))[k]) / (2 * pi)
}
# Right-handed and left-handed triples of successive radius vectors, by the sign of r[i] . (r[i+1] x r[i+2]).
nav_chirality <- function(R, idx) {
  i <- idx[(idx + 1L) %in% idx]; if (!length(i)) return(c(0, 0))
  a <- R[i, , drop = FALSE]; b <- R[i + 1L, , drop = FALSE]; c_ <- R[i + 2L, , drop = FALSE]; v <- nav_dot3(a, nav_cross(b, c_)); s <- 1e-9 * nav_norm3(a) * nav_norm3(b) * nav_norm3(c_); c(sum(v > s), sum(v < -s))
}
# x of A x = b for a symmetric 3 x 3 matrix by cofactors; NULL when its determinant is below 1e-9 of the product of its diagonal.
nav_solve3 <- function(A, b) {
  c0 <- nav_cross(A[2, ], A[3, ]); d <- nav_dot3(A[1, ], c0); if (!(min(diag(A)) > 1e-18 && d > 1e-9 * prod(diag(A)))) return(NULL)
  as.numeric(c0 * b[1] + nav_cross(A[3, ], A[1, ]) * b[2] + nav_cross(A[1, ], A[2, ]) * b[3]) / d
}
