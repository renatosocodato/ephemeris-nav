#!/usr/bin/env Rscript
# Usage: Rscript r/run_twin.R <dataset directory> <output directory> <params.json> [<dataset> <output> <params.json> ...]
# Several triples run in one start of R; a case that fails leaves error.txt in its output directory and the exit status is 1.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
source(file.path(here, "ephemerisnav", "R", "space.R")); source(file.path(here, "ephemerisnav", "R", "core.R"))
if (any(c("-h", "--help") %in% commandArgs(trailingOnly = TRUE))) { cat("usage: Rscript r/run_twin.R <dataset directory> <output directory> <params.json> [...]\n"); quit(status = 0) }
a <- commandArgs(trailingOnly = TRUE); bad <- 0
if (length(a) < 3 || length(a) %% 3) stop("usage: Rscript r/run_twin.R <dataset directory> <output directory> <params.json> [...]")
for (i in seq(1, length(a), 3)) tryCatch({ if (!file.exists(a[i + 2])) stop("no such file: ", a[i + 2])
    nav_twin_write(nav_twin(nav_read(a[i]), jsonlite::fromJSON(a[i + 2])), a[i + 1]); unlink(file.path(a[i + 1], "error.txt")) },
  error = function(e) { bad <<- bad + 1; message(a[i], ": ", conditionMessage(e)); dir.create(a[i + 1], recursive = TRUE, showWarnings = FALSE)
    writeLines(conditionMessage(e), file.path(a[i + 1], "error.txt")) })
if (bad) quit(status = 1)
