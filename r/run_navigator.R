#!/usr/bin/env Rscript
# Usage: Rscript r/run_navigator.R <dataset directory> <output directory> [<dataset directory> <output directory> ...] [--parquet] [--noise [replicates]]
# Several pairs run in one start of R. A data set that fails leaves error.txt in its output directory, the others still run, and
# the exit status is 1. With --parquet each table is also written as Parquet beside its CSV (package nanoparquet).
# With --noise every value gets its noise floor and the flag recoverable (20 replicates of each family unless a number follows), and a table noise.csv.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
for (f in c("space", "core", "cards", "signalling", "pool", "tissue", "filaments", "ensemble", "physical", "declared", "fits", "systems", "noise", "parquet", "run")) source(file.path(here, "ephemerisnav", "R", paste0(f, ".R")))
if (any(c("-h", "--help") %in% commandArgs(trailingOnly = TRUE))) { cat("usage: Rscript r/run_navigator.R <dataset directory> <output directory> [...]\n"); quit(status = 0) }
a <- commandArgs(trailingOnly = TRUE); pq <- "--parquet" %in% a; a <- a[a != "--parquet"]; reps <- 0L; h <- which(a == "--noise")
if (length(h)) { given <- length(a) > h && grepl("^[0-9]+$", a[h + 1]); reps <- if (given) as.integer(a[h + 1]) else 20L; a <- a[-c(h, if (given) h + 1)]; if (reps < 2) stop("--noise needs 2 replicates or more") }
if (pq) nav_need_parquet()
if (length(a) < 2 || length(a) %% 2) stop("usage: Rscript r/run_navigator.R <dataset directory> <output directory> [...]")
data <- file.path(here, "ephemerisnav", "inst", "extdata"); bad <- 0
for (i in seq(1, length(a), 2)) tryCatch({
  nav_run(a[i], a[i + 1], noise = reps, parquet = pq, data = data)
  unlink(file.path(a[i + 1], "error.txt"))                    # of an earlier run
}, error = function(e) { bad <<- bad + 1; message(a[i], ": ", conditionMessage(e)); dir.create(a[i + 1], recursive = TRUE, showWarnings = FALSE)
  writeLines(conditionMessage(e), file.path(a[i + 1], "error.txt")) })
if (bad) quit(status = 1)
