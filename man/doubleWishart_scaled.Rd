
\name{doubleWishart_scaled}
\alias{doubleWishart_scaled}
\title{Scaled double-Wishart CDF backend}
\usage{
doubleWishart_scaled(x, s = NULL, m, n,
  type = c("double", "arbitrary", "fixed"), verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, direct_b = FALSE, scale_iter = 5L,
  pf_method = c("auto", "gauss", "svd", "schur", "lu"),
  adaptive = FALSE, start_digits10 = 200L, max_digits10 = 5000L,
  tol = 1e-30, use_arb = FALSE, p = NULL)
}
\arguments{
  \item{x}{Numeric vector on the Jacobi \eqn{\theta\in[0,1]} scale.}
  \item{s,p,m,n,type,verbose,force_multiprecision,force_mpfr}{See \code{doubleWishart}.}
  \item{direct_b}{Use the non-recursive construction for intermediate incomplete-beta terms.}
  \item{scale_iter}{Number of symmetric equilibration iterations before Pfaffian evaluation.}
  \item{pf_method}{Pfaffian backend. \code{"auto"} tries robust choices.}
  \item{adaptive,start_digits10,max_digits10,tol}{Adaptive multiprecision controls.}
  \item{use_arb}{Reserved for ARB-enabled local builds.}
}
\description{
Computes a double-valued CDF using the scaled Pfaffian backend. This is the backend used by \code{doubleWishart()} for multiprecision or large \code{s} cases.
}
\details{
Runtime adaptive precision (\code{adaptive=TRUE}) requires an MPFR/GMP build. With the default \code{DW_USE_MPFR=0} build, adaptive requests are downgraded to fixed Boost \code{cpp_dec_float} precision with a warning.

For extreme upper tails, prefer \code{doubleWishart_log(tail="upper")}; any double-valued CDF may saturate to 1.
}
\value{Numeric vector of CDF values.}
\examples{
doubleWishart_scaled(c(0.5, 0.8), s = 5, m = 10, n = 10, verbose = FALSE)
}
