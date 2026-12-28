# What the figures and the engine in R need: Rscript r/check_packages.R <package> ...   (called by `ephemeris-nav doctor`)
# One line: @ version | packages that are absent | TRUE when the font Arial is there | TRUE when PDF can be written through cairo
p <- commandArgs(trailingOnly = TRUE); a <- p[!vapply(p, requireNamespace, TRUE, quietly = TRUE)]
arial <- requireNamespace("systemfonts", quietly = TRUE) && any(systemfonts::system_fonts()$family == "Arial")
f <- tempfile(fileext = ".pdf"); cairo <- isTRUE(suppressWarnings(tryCatch({ grDevices::cairo_pdf(f); grDevices::dev.off(); file.exists(f) }, error = function(e) FALSE)))
cat("@", as.character(getRversion()), "|", a, "|", arial, "|", cairo, "\n")
