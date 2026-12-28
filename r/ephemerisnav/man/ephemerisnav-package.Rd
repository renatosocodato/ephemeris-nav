\name{ephemerisnav-package}
\alias{ephemerisnav-package}
\alias{ephemerisnav}
\docType{package}
\title{Physics and statistics of tracked trajectories}
\description{
The metric engine of NAVIGATOR-Ephemeris in R. It reads a data set of canonical tables and computes the metrics of each track, unit and field, the contrasts between groups with 90\% intervals, the readings through models, and the noise floor of every value. The engines in Python and Julia give the same tables to 1e-9.
}
\details{
\code{\link{nav_run}} does everything in one call. A data set is a directory with \code{observations.csv}, \code{tracks.csv}, \code{subjects.csv}, \code{events.csv} and \code{acquisition.json}. The command line of the Python package \code{ephemeris-nav} writes one from long tables, workbooks and ImageJ files, and makes figures and reports; the layout, the definitions of the metrics and their units are documented at \url{https://github.com/renatosocodato/ephemeris-nav}.
}
\author{Renato Socodato}
\keyword{package}
