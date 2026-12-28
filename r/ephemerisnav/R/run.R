# A whole run in one call. The constants and the emulator of rung 7 travel with the package in inst/extdata, as copies kept equal by tools/check_spec.py.
nav_data <- function() system.file("extdata", package = "ephemerisnav")

# The tables of the metric engine and every model reading of a data set read by nav_read.
nav_readings <- function(ds, res, data = nav_data())
  c(res, nav_landscape(ds, res), nav_mechanics(ds, res), nav_signalling(ds, res), nav_pool(ds, res), nav_tissue(ds, res),
    nav_filaments(ds, res, file.path(data, "rung7_emulator.json")), nav_ensemble(ds, res), nav_physical(ds, res, file.path(data, "physics.json")),
    nav_declared(ds, res), nav_fits(ds, res), nav_systems(ds, res))

nav_run <- function(dataset, out = NULL, noise = 0L, parquet = FALSE, data = nav_data()) {
  old <- nav_collate(); on.exit(Sys.setlocale("LC_COLLATE", old))
  if (noise != 0 && noise < 2) stop("noise needs 2 replicates or more, or 0 for none")
  if (parquet) nav_need_parquet()
  ds <- nav_read(dataset); res <- nav_compute(ds); all <- nav_readings(ds, res, data)
  if (noise > 0) all <- nav_attach_noise(all, nav_noise(ds, res, as.integer(noise)))
  if (!is.null(out)) { nav_write(all, out); if (parquet) nav_write_parquet_tables(all, out) }
  invisible(all)
}
