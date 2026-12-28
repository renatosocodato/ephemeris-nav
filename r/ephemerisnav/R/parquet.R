# Parquet tables in R, through the nanoparquet package (no other dependency). A missing value is a null in the file, as in the
# tables Python writes; CSV stays beside Parquet, so R works without the package wherever only CSV is read.
nav_has_parquet <- function() requireNamespace("nanoparquet", quietly = TRUE)
nav_need_parquet <- function() if (!nav_has_parquet()) stop("Parquet in R needs the nanoparquet package: install.packages(\"nanoparquet\")")
nav_read_parquet <- function(path) { nav_need_parquet(); as.data.frame(nanoparquet::read_parquet(path)) }
nav_write_parquet <- function(d, path) {
  nav_need_parquet()
  for (cn in names(d)) if (is.double(d[[cn]])) d[[cn]][is.nan(d[[cn]])] <- NA_real_
  nanoparquet::write_parquet(d, path); invisible(path)
}
# A table of a bundle by its path without extension: Parquet when the file and the package are there, else CSV.
nav_read_table <- function(stem) {
  if (file.exists(paste0(stem, ".parquet")) && nav_has_parquet()) return(nav_read_parquet(paste0(stem, ".parquet")))
  utils::read.csv(paste0(stem, ".csv"), stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN", "nan"), check.names = FALSE)
}
# Every table of a result as Parquet; an empty table (no columns to type) leaves no file.
nav_write_parquet_tables <- function(res, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (k in names(res)) if (nrow(res[[k]])) nav_write_parquet(res[[k]], file.path(out, paste0(k, ".parquet")))
}
