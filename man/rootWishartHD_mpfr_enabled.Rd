
\name{rootWishartHD_mpfr_enabled}
\alias{rootWishartHD_mpfr_enabled}
\title{Check whether MPFR/GMP support was compiled}
\usage{
rootWishartHD_mpfr_enabled()
}
\description{
Reports whether the package was built with the optional MPFR/GMP backend.
}
\details{
The default CRAN-safe build uses \code{DW_USE_MPFR=0}, which selects Boost's header-only \code{cpp_dec_float} backend from \pkg{BH}. To enable MPFR/GMP in a local source build, install MPFR and GMP and run, for example, \code{DW_USE_MPFR=1 R CMD INSTALL rootWishartHD_*.tar.gz}. This is optional; arbitrary precision still works with \code{cpp_dec_float}.
}
\value{Logical scalar.}
\examples{
rootWishartHD_mpfr_enabled()
}
