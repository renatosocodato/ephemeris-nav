\name{nav_twin}
\alias{nav_twin}
\alias{nav_twin_write}
\alias{nav_noise}
\alias{nav_attach_noise}
\title{The instrument twin and the noise floor}
\description{
\code{nav_twin} records a data set again as an instrument would, with a longer frame interval, an error on every mark, rounding or gaps. \code{nav_noise} uses it to say which values marking error alone could have produced, or would change too much.
}
\usage{
nav_twin(ds, params = list())
nav_twin_write(tw, out)
nav_noise(ds, res, replicates = 20L, seed = NAV_RNG_SEED)
nav_attach_noise(res, N)
}
\arguments{
  \item{ds}{a data set as \code{\link{nav_read}} returns it.}
  \item{params}{a list that may hold \code{frame_step}, \code{sigma}, \code{sigma_reference}, \code{quantum}, \code{p_gap}, \code{seed} and \code{replicate}; what is left out changes nothing.}
  \item{tw}{a data set, as \code{nav_twin} returns it.}
  \item{out}{directory where the canonical tables are written.}
  \item{res}{the tables of \code{\link{nav_compute}}.}
  \item{replicates}{replicates of each of the two families, still points and the data themselves.}
  \item{seed}{seed of the generator, which is the package's own; the state of R's generator is not touched.}
  \item{N}{the table that \code{nav_noise} returns.}
}
\value{
\code{nav_twin}: a data set. \code{nav_noise}: one row per value, with its floor, its spread and the flag \code{recoverable} (\code{yes}, \code{no} or \code{unknown}). \code{nav_attach_noise}: \code{res} with the columns \code{noise_floor} and \code{recoverable} and the table \code{noise}.
}
\examples{
ds <- nav_read(system.file("extdata", "fixtures", "groups", package = "ephemerisnav"))
coarse <- nav_twin(ds, list(frame_step = 2, sigma = 0.1))
nrow(ds$obs); nrow(coarse$obs)
}
