#!/usr/bin/env Rscript
# Usage: Rscript r/run_invariants.R <bundle directory> <output csv>
# Reads the bundle's tables and tables/models/invariants_constants.json (written by the bundle); writes the invariants table.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]), fixed = TRUE)))
source(file.path(here, "ephemerisnav", "R", "space.R")); source(file.path(here, "ephemerisnav", "R", "core.R")); source(file.path(here, "ephemerisnav", "R", "invariants.R"))
if (any(c("-h", "--help") %in% commandArgs(trailingOnly = TRUE))) { cat("usage: Rscript r/run_invariants.R <bundle directory> <output csv>\n"); quit(status = 0) }
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: Rscript r/run_invariants.R <bundle directory> <output csv>")
nav_csv_write(nav_invariants(a[1]), a[2])
