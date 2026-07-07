
\name{doubleWishart}
\alias{doubleWishart}
\title{Double-Wishart largest-root CDF}
\usage{
doubleWishart(x, s = NULL, m, n,
  type = c("double", "arbitrary", "fixed"), verbose = TRUE,
  force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
  force_mpfr = NULL, p = NULL)
}
\arguments{
  \item{x}{Numeric vector of evaluation points on the Jacobi scale \eqn{\theta\in[0,1]}. For beta type II roots \eqn{\lambda}, use \eqn{\theta=\lambda/(1+\lambda)}.}
  \item{s}{Integer matrix dimension in Chiani's parameterization.}
  \item{p}{Optional alias for \code{s}, retained for older scripts.}
  \item{m,n}{Shape/ensemble parameters in Chiani's Pfaffian formulation.}
  \item{type}{\code{"double"} for fast double precision or \code{"arbitrary"} for multiprecision. \code{"fixed"} is a legacy alias for \code{"double"}.}
  \item{verbose}{Logical; if \code{TRUE}, prints backend messages.}
  \item{force_multiprecision}{Logical; if \code{TRUE}, uses the arbitrary-precision backend even when \code{type="double"}. Can also be set globally with \code{options(rootWishartHD.force_multiprecision = TRUE)}.}
  \item{force_mpfr}{Deprecated alias for \code{force_multiprecision}. If MPFR is explicitly requested but the package was built with \code{DW_USE_MPFR=0}, a warning is issued and Boost \code{cpp_dec_float} is used instead.}
}
\description{
Computes the CDF \eqn{F(\theta)} for Roy's largest root in the real double-Wishart/Jacobi ensemble.
}
\details{
The CRAN-safe default multiprecision backend is Boost's header-only \code{cpp_dec_float} from \pkg{BH} (compiled with \code{DW_USE_MPFR=0}). Local source builds can opt in to MPFR/GMP by installing those libraries and using \code{DW_USE_MPFR=1 R CMD INSTALL rootWishartHD_*.tar.gz}. See \code{rootWishartHD_mpfr_enabled()} and the README.
}
\value{Numeric vector of CDF values in the same order as \code{x}.}
\examples{
x <- seq(0.1, 0.9, length.out = 5)
doubleWishart(x, s = 2, m = 6, n = 9, type = "double", verbose = FALSE)
}
\keyword{distribution}
\keyword{multivariate}
