#' @useDynLib rootWishartHD, .registration = TRUE
#' @import Rcpp
NULL

.onUnload <- function(libpath) {
  library.dynam.unload("rootWishartHD", libpath)
}
