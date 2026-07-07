#include <Rcpp.h>

// [[Rcpp::export]]
bool rootWishartHD_compiled_with_mpfr_raw() {
#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
  return true;
#else
  return false;
#endif
}
