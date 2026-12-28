\name{nav_models}
\alias{nav_landscape}
\alias{nav_mechanics}
\alias{nav_signalling}
\alias{nav_pool}
\alias{nav_tissue}
\alias{nav_filaments}
\alias{nav_ensemble}
\alias{nav_physical}
\alias{nav_declared}
\alias{nav_fits}
\alias{nav_systems}
\title{Readings through models}
\description{
What could move the points, read from the tables of the metric engine. Each reading holds under the model it names in its column \code{causal_use}. \code{\link{nav_run}} calls all of them.
}
\usage{
nav_landscape(ds, res)
nav_mechanics(ds, res)
nav_signalling(ds, res)
nav_pool(ds, res)
nav_tissue(ds, res = NULL)
nav_filaments(ds, res, emulator_path, sigma = 0)
nav_ensemble(ds, res)
nav_physical(ds, res, constants)
nav_declared(ds, res)
nav_fits(ds, res)
nav_systems(ds, res)
}
\arguments{
  \item{ds}{a data set as \code{\link{nav_read}} returns it.}
  \item{res}{the tables of \code{\link{nav_compute}}.}
  \item{emulator_path}{the file \code{rung7_emulator.json}, in \code{system.file("extdata", package = "ephemerisnav")}.}
  \item{sigma}{marking error, in data units, used to choose the design of the emulator.}
  \item{constants}{the file \code{physics.json}, in the same directory.}
}
\value{A named list of data frames.}
\examples{
ds <- nav_read(system.file("extdata", "fixtures", "groups", package = "ephemerisnav"))
names(nav_landscape(ds, nav_compute(ds)))
}
