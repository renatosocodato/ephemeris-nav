# Per-track values of celltrackR for a table of positions (track, t, x, y).
# Rscript celltrackr.R <positions.csv> <out.csv> [<directory with celltrackR>]
a <- commandArgs(TRUE); if (length(a) > 2 && nzchar(a[3])) .libPaths(c(a[3], .libPaths()))
suppressPackageStartupMessages(library(celltrackR))
d <- read.csv(a[1], stringsAsFactors = FALSE)
X <- as.tracks(d, id.column = "track", time.column = "t", pos.columns = c("x", "y"))
v <- function(f, ...) unname(vapply(X, function(m) as.numeric(f(m, ...))[1], 0))
r <- data.frame(track = names(X), trackLength = v(trackLength), displacement = v(displacement), speed = v(speed), straightness = v(straightness), maxDisplacement = v(maxDisplacement),
                asphericity = v(asphericity), meanTurningAngle = v(meanTurningAngle), msd1 = v(function(m) mean(rowSums(diff(m[, -1, drop = FALSE])^2))),
                cos_to_x = v(function(m) if (displacement(m) > 0) cos(angleToDir(m, dvec = c(1, 0), degrees = FALSE)) else NaN))
r <- r[order(r$track, method = "radix"), ]
con <- file(a[2], "wb"); write.table(format(r, digits = 17, trim = TRUE, scientific = NA), con, sep = ",", row.names = FALSE, quote = FALSE, eol = "\n"); close(con)
cat(as.character(packageVersion("celltrackR")), "\n")
