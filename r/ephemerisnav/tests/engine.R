# The engine against expected values that were derived without it (inst/extdata/fixtures), and a few promises of the interface.
library(ephemerisnav)
fixtures <- system.file("extdata", "fixtures", package = "ephemerisnav"); n <- 0L
near <- function(a, b) (is.na(a) && is.na(b)) || isTRUE(abs(a - b) <= 1e-9 * max(1, abs(b)))
for (f in list.files(fixtures)) {
  path <- file.path(fixtures, f); all <- nav_run(path); m <- all$track_metrics_long
  k <- paste(m$track_id, m$epoch, ifelse(is.na(m$reference), "", m$reference), m$metric, sep = "\r"); stopifnot(!anyDuplicated(k))
  for (e in jsonlite::fromJSON(file.path(path, "expected.json"), simplifyVector = FALSE)) {
    if (is.null(e$track_id) || is.null(e$metric) || !is.null(e$column) || !is.null(e$curve) || !is.null(e$landscape)) next
    got <- m$value[match(paste(e$track_id, e$epoch, e$reference, e$metric, sep = "\r"), k)]
    want <- if (is.null(e$value)) NaN else e$value
    if (!near(got, want)) stop(f, ": ", e$track_id, " ", e$metric, " is ", format(got, digits = 17), ", expected ", format(want, digits = 17))
    n <- n + 1L
  }
}
stopifnot(n > 200L)

path <- file.path(fixtures, "groups"); out <- file.path(tempdir(), "with a space"); all <- nav_run(path, out)
stopifnot(file.exists(file.path(out, "track_metrics_long.csv")), nrow(all$contrasts) > 0)
again <- nav_twin(nav_read(path), list(sigma = 0.1)); stopifnot(identical(again$obs$x, nav_twin(nav_read(path), list(sigma = 0.1))$obs$x))
q <- nav_run(path, noise = 2); stopifnot(all(q$noise$recoverable %in% c("yes", "no", "unknown")), "recoverable" %in% names(q$track_metrics_long))
stopifnot(inherits(try(nav_run(path, noise = 1), silent = TRUE), "try-error"))
cat(n, "expected values met\n")
