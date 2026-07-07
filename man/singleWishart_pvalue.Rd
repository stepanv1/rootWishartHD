
\name{singleWishart_pvalue}
\alias{singleWishart_pvalue}
\title{Single-Wishart upper-tail p-values}
\usage{
singleWishart_pvalue(x, n_min, n_max,
  scale = c("p", "logp", "log10p"), backend = c("logexp"),
  adaptive = rootWishartHD_mpfr_enabled(), start_digits10 = 300L, max_digits10 = 20000L,
  tol = 1e-12, pass1_max_digits10 = 3000L,
  fast_try_double = TRUE, verbose = FALSE, sanity_check = TRUE,
  sanity_ratio = 1e6, sanity_min_cdf = 1e-12)
}
\arguments{
  \item{x}{Observed largest eigenvalue values on the single-Wishart scale.}
  \item{n_min,n_max}{Positive integer single-Wishart dimensions.}
  \item{scale}{Return ordinary p-values, natural log p-values, or \eqn{-\log_{10}} p-values.}
  \item{backend}{Currently \code{"logexp"}, using \code{singleWishart_log}.}
  \item{adaptive,start_digits10,max_digits10,tol,pass1_max_digits10}{Precision controls.}
  \item{fast_try_double}{Try \code{singleWishart_cdf} first before exact log-tail evaluation.}
  \item{verbose,sanity_check,sanity_ratio,sanity_min_cdf}{Diagnostic and fast-path sanity controls.}
}
\description{Computes \eqn{P(X\ge x)} for the single-Wishart largest eigenvalue.}
\value{Numeric vector with \code{status} and \code{method} attributes.}
