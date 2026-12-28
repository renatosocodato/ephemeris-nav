\name{nav_run}
\alias{nav_run}
\alias{nav_read}
\alias{nav_compute}
\alias{nav_readings}
\alias{nav_write}
\alias{nav_write_parquet_tables}
\title{Compute every table of a data set}
\description{
\code{nav_run} reads a data set, computes the metrics and the model readings and, if asked, writes them. The other functions are its steps.
}
\usage{
nav_run(dataset, out = NULL, noise = 0L, parquet = FALSE, data = nav_data())
nav_read(path)
nav_compute(ds, eps = NAV_EPS_ZERO, summaries = TRUE)
nav_readings(ds, res, data = nav_data())
nav_write(res, out)
nav_write_parquet_tables(res, out)
}
\arguments{
  \item{dataset, path}{directory of a data set of canonical tables.}
  \item{out}{directory where one CSV file per table is written; \code{NULL} writes nothing.}
  \item{noise}{number of replicates of each family of the noise pass, 2 or more (20 is usual); 0 leaves the pass out.}
  \item{parquet}{also write each table as Parquet; needs the package \pkg{nanoparquet}.}
  \item{data}{directory of the constants and of the emulator of the filament model; the copies in the package by default.}
  \item{ds}{a data set as \code{nav_read} returns it.}
  \item{eps}{numerical zero, in data units.}
  \item{summaries}{\code{FALSE} leaves out the summaries and the contrasts between groups.}
  \item{res}{a list of tables, as \code{nav_compute} returns it.}
}
\value{
\code{nav_read} returns a list with \code{obs}, \code{tracks}, \code{subjects}, \code{events} and \code{acq} (the metadata). \code{nav_compute}, \code{nav_readings} and, invisibly, \code{nav_run} return a named list of data frames. The main one is \code{track_metrics_long}: one row per track, epoch, reference and metric.
}
\examples{
path <- system.file("extdata", "fixtures", "groups", package = "ephemerisnav")
res <- nav_run(path)
m <- res$track_metrics_long
m[m$metric == "n3.mean_speed", c("track_id", "epoch", "value", "unit")]
res$contrasts[res$contrasts$metric == "n3.mean_speed", c("contrast", "difference")]
}
