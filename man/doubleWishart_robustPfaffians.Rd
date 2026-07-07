
\name{doubleWishart_robustPfaffians}
\alias{doubleWishart_robustPfaffians}
\title{Robust double-Wishart log-tail dispatcher}
\usage{
doubleWishart_robustPfaffians(x, s = NULL, m, n,
  type = c("double", "arbitrary", "fixed"), tail = c("lower", "upper"),
  verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, direct_b = FALSE, scale_iter = 8L,
  adaptive = rootWishartHD_mpfr_enabled(), start_digits10 = 300L, max_digits10 = 20000L,
  tol = 1e-30, use_arb = FALSE, p = NULL)
}
\arguments{
  \item{x}{Numeric vector on the Jacobi \eqn{\theta\in[0,1]} scale.}
  \item{s,p,m,n,type,verbose,force_multiprecision,force_mpfr}{See \code{doubleWishart}.}
  \item{tail}{\code{"lower"} for log-CDF or \code{"upper"} for log-survival.}
  \item{direct_b,scale_iter,adaptive,start_digits10,max_digits10,tol,use_arb}{Numerical controls; see \code{doubleWishart_log}.}
}
\description{
A robust log-scale dispatcher for large or difficult double-Wishart cases. It uses conservative Pfaffian settings and adaptive multiprecision by default.
}
\value{Numeric vector of log probabilities.}
