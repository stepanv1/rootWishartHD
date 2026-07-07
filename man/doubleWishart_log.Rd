
\name{doubleWishart_log}
\alias{doubleWishart_log}
\title{Double-Wishart log-CDF and log-survival}
\usage{
doubleWishart_log(x, s = NULL, m, n,
  type = c("double", "arbitrary", "fixed"), tail = c("lower", "upper"),
  verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, direct_b = FALSE, scale_iter = 5L,
  pf_method = c("auto", "gauss", "svd", "schur", "lu"),
  adaptive = FALSE, start_digits10 = 300L, max_digits10 = 20000L,
  tol = 1e-30, use_arb = FALSE, p = NULL)
}
\arguments{
  \item{x}{Numeric vector on the Jacobi \eqn{\theta\in[0,1]} scale.}
  \item{s,p,m,n,type,verbose,force_multiprecision,force_mpfr}{See \code{doubleWishart}.}
  \item{tail}{\code{"lower"} returns \eqn{\log F(\theta)}; \code{"upper"} returns \eqn{\log(1-F(\theta))}.}
  \item{direct_b,scale_iter,pf_method,adaptive,start_digits10,max_digits10,tol,use_arb}{Numerical controls; see \code{doubleWishart_scaled}.}
}
\description{
Returns log-scale probabilities for the double-Wishart largest root, avoiding 0/1 saturation in extreme tails.
}
\details{
Runtime adaptive precision (\code{adaptive=TRUE}) requires an MPFR/GMP build. With the default \code{DW_USE_MPFR=0} build, adaptive requests are downgraded to fixed Boost \code{cpp_dec_float} precision with a warning.

When \code{type="arbitrary"}, rootWishartHD uses Boost \code{cpp_dec_float} by default. MPFR/GMP is optional and requires building with \code{DW_USE_MPFR=1}; \code{rootWishartHD_mpfr_enabled()} reports which backend was compiled.
}
\value{Numeric vector of log probabilities in the same order as \code{x}.}
\examples{
doubleWishart_log(c(0.8, 0.9), s = 5, m = 10, n = 10,
                  tail = "upper", verbose = FALSE)
}
