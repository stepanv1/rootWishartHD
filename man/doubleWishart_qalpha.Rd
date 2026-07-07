
\name{doubleWishart_qalpha}
\alias{doubleWishart_qalpha}
\title{Double-Wishart critical values}
\usage{
doubleWishart_qalpha(alpha, s, m, n,
  return = c("theta", "lambda"), backend = c("logexp", "robust"),
  type = "arbitrary", adaptive = rootWishartHD_mpfr_enabled(), start_digits10 = 300L,
  max_digits10 = 20000L, tol = 1e-12, pass1_max_digits10 = 3000L,
  fast_try_double = TRUE, fast_backend = c("scaled", "base"),
  verbose = FALSE, max_iter = 120L)
}
\arguments{
  \item{alpha}{Upper-tail probability in \eqn{(0,1)}.}
  \item{s,m,n}{Jacobi parameters in Chiani's parameterization.}
  \item{return}{Return \code{"theta"} or beta type II \code{"lambda"}.}
  \item{backend,type,adaptive,start_digits10,max_digits10,tol,pass1_max_digits10,fast_try_double,fast_backend,verbose}{See \code{doubleWishart_pvalue}.}
  \item{max_iter}{Maximum number of bisection iterations.}
}
\description{Finds the largest-root critical value with \eqn{P(\Theta\ge\theta)=\alpha}.}
\value{Numeric scalar with \code{status} and \code{method} attributes.}
