
\name{singleWishart_qalpha}
\alias{singleWishart_qalpha}
\title{Single-Wishart critical values}
\usage{
singleWishart_qalpha(alpha, n_min, n_max, return = c("x"),
  backend = c("logexp"), adaptive = rootWishartHD_mpfr_enabled(), start_digits10 = 300L,
  max_digits10 = 20000L, tol = 1e-12, pass1_max_digits10 = 3000L,
  fast_try_double = TRUE, verbose = FALSE, max_iter = 120L,
  max_expand = 200L)
}
\arguments{
  \item{alpha}{Upper-tail probability in \eqn{(0,1)}.}
  \item{n_min,n_max}{Positive integer single-Wishart dimensions.}
  \item{return}{Only \code{"x"}; returns the single-Wishart eigenvalue scale.}
  \item{backend,adaptive,start_digits10,max_digits10,tol,pass1_max_digits10,fast_try_double,verbose}{See \code{singleWishart_pvalue}.}
  \item{max_iter,max_expand}{Bisection and bracket-expansion controls.}
}
\description{Finds \eqn{x} such that \eqn{P(X\ge x)=\alpha}.}
\value{Numeric scalar with \code{status} and \code{method} attributes.}
