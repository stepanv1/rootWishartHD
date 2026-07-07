
\name{singleWishart_log}
\alias{singleWishart_log}
\title{Single-Wishart log-CDF and log-survival}
\usage{
singleWishart_log(x, n_min, n_max,
  type = c("double", "arbitrary", "fixed"), tail = c("lower", "upper"),
  verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, adaptive = FALSE, start_digits10 = 300L,
  max_digits10 = 20000L, tol = 1e-12)
}
\arguments{
  \item{x}{Numeric vector of nonnegative evaluation points on the eigenvalue scale.}
  \item{n_min,n_max}{Positive integer single-Wishart dimensions with \code{n_max >= n_min}.}
  \item{tail}{\code{"lower"} returns log-CDF; \code{"upper"} returns log-survival.}
  \item{type,verbose,force_multiprecision,force_mpfr}{See \code{doubleWishart}.}
  \item{adaptive,start_digits10,max_digits10,tol}{Adaptive multiprecision controls.}
}
\description{Returns log-scale probabilities for the single-Wishart largest eigenvalue.}
\details{
Runtime adaptive precision (\code{adaptive=TRUE}) requires an MPFR/GMP build. With the default \code{DW_USE_MPFR=0} build, adaptive requests are downgraded to fixed Boost \code{cpp_dec_float} precision with a warning.
}
\value{Numeric vector of log probabilities.}
\examples{
singleWishart_log(c(20, 30), n_min = 5, n_max = 10,
                  tail = "upper", verbose = FALSE)
}
