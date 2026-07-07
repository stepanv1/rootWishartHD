
\name{singleWishart_cdf}
\alias{singleWishart_cdf}
\title{Single-Wishart largest-eigenvalue CDF}
\usage{
singleWishart_cdf(x, n_min, n_max,
  type = c("double", "arbitrary", "fixed"), verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, adaptive = FALSE, start_digits10 = 200L,
  max_digits10 = 5000L, tol = 1e-12)
}
\arguments{
  \item{x}{Numeric vector of nonnegative evaluation points on the eigenvalue scale.}
  \item{n_min,n_max}{Positive integer single-Wishart dimensions with \code{n_max >= n_min}.}
  \item{type,verbose,force_multiprecision,force_mpfr}{See \code{doubleWishart}.}
  \item{adaptive,start_digits10,max_digits10,tol}{Adaptive multiprecision controls.}
}
\description{Computes the CDF of the largest eigenvalue of a real single-Wishart matrix.}
\details{
Runtime adaptive precision (\code{adaptive=TRUE}) requires an MPFR/GMP build. With the default \code{DW_USE_MPFR=0} build, adaptive requests are downgraded to fixed Boost \code{cpp_dec_float} precision with a warning.
}
\value{Numeric vector of CDF values.}
\examples{
singleWishart_cdf(c(10, 20), n_min = 5, n_max = 10, verbose = FALSE)
}
