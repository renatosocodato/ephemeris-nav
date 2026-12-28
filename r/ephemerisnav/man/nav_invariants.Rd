\name{nav_invariants}
\alias{nav_invariants}
\title{The eight checks of a bundle}
\description{Checks that tie the levels of metrics together by physics, from the tables of a finished bundle.}
\usage{nav_invariants(bundle)}
\arguments{\item{bundle}{directory of a bundle written by the command \code{ephemeris-nav run}.}}
\value{A data frame with one row per check, group, epoch and reference: both sides, a margin and a status.}
\examples{\dontrun{nav_invariants("my_bundle")}}
