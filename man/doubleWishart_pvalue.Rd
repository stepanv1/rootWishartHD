
\name{doubleWishart_pvalue}
\alias{doubleWishart_pvalue}
\title{Double-Wishart upper-tail p-values}
\usage{
doubleWishart_pvalue(lambda_or_theta, s, m, n,
  input = c("auto", "theta", "lambda"),
  scale = c("p", "logp", "log10p"),
  backend = c("logexp", "robust"), type = "arbitrary",
  adaptive = rootWishartHD_mpfr_enabled(), start_digits10 = 300L, max_digits10 = 20000L,
  tol = 1e-12, pass1_max_digits10 = 3000L,
  fast_try_double = TRUE, fast_backend = c("scaled", "base"),
  verbose = FALSE)
}
\arguments{
  \item{lambda_or_theta}{Observed largest-root values.}
  \item{s,m,n}{Jacobi parameters in Chiani's parameterization.}
  \item{input}{\code{"theta"}, \code{"lambda"}, or \code{"auto"}.}
  \item{scale}{Return ordinary p-values, natural log p-values, or \eqn{-\log_{10}} p-values.}
  \item{backend}{\code{"logexp"} uses \code{doubleWishart_log}; \code{"robust"} uses \code{doubleWishart_robustPfaffians}.}
  \item{type,adaptive,start_digits10,max_digits10,tol}{Precision controls.}
  \item{pass1_max_digits10}{Digit cap for the first exact pass. Only unresolved points are refined.}
  \item{fast_try_double}{Try a fast double-precision CDF pass before exact log-tail evaluation.}
  \item{fast_backend}{\code{"scaled"} uses \code{doubleWishart_scaled}; \code{"base"} uses \code{doubleWishart}.}
  \item{verbose}{Logical.}
}
\description{Computes upper-tail probabilities \eqn{P(\Theta\ge\theta)} using log-survival when needed.}
\value{Numeric vector with \code{status} and \code{method} attributes.}
