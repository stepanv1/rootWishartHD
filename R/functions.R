# Multiprecision backend helpers -------------------------------------------------
#
# By default, CRAN builds use Boost's header-only cpp_dec_float backend from BH
# (DW_USE_MPFR=0).  Local source builds may opt in to MPFR/GMP with
# DW_USE_MPFR=1.  The R API calls the high-precision path "arbitrary" or
# "multiprecision" so that the default remains portable.

.rootWishartHD_compiled_with_mpfr <- function() {
  tryCatch(isTRUE(rootWishartHD_compiled_with_mpfr_raw()),
           error = function(e) FALSE)
}

#' Query whether rootWishartHD was compiled with MPFR/GMP support
#'
#' @return Logical scalar. TRUE means the package was built with DW_USE_MPFR=1.
#'   FALSE means the arbitrary-precision path uses Boost's header-only
#'   cpp_dec_float backend from BH.
#' @export
rootWishartHD_mpfr_enabled <- function() {
  .rootWishartHD_compiled_with_mpfr()
}

.warn_mpfr_not_compiled <- local({
  warned <- FALSE
  function() {
    if (!warned) {
      warning(
        "MPFR/GMP was requested, but rootWishartHD was built with DW_USE_MPFR=0. ",
        "Using Boost cpp_dec_float from BH instead. See README section ",
        "'Multiprecision backend' or ?rootWishartHD_mpfr_enabled for enabling DW_USE_MPFR=1.",
        call. = FALSE
      )
      warned <<- TRUE
    }
    invisible(NULL)
  }
})

.resolve_force_multiprecision <- function(force_multiprecision = FALSE,
                                          force_mpfr = NULL,
                                          verbose = TRUE) {
  requested_mpfr <- FALSE

  oldopt <- getOption("rootWishart.force_mpfr", NULL)
  if (!is.null(oldopt)) {
    warning("Option 'rootWishart.force_mpfr' is deprecated; use ",
            "options(rootWishartHD.force_multiprecision = TRUE) instead.",
            call. = FALSE)
    force_multiprecision <- isTRUE(force_multiprecision) || isTRUE(oldopt)
    requested_mpfr <- requested_mpfr || isTRUE(oldopt)
  }

  if (!is.null(force_mpfr)) {
    warning("Argument 'force_mpfr' is deprecated; use ",
            "force_multiprecision = TRUE instead.", call. = FALSE)
    force_multiprecision <- isTRUE(force_multiprecision) || isTRUE(force_mpfr)
    requested_mpfr <- requested_mpfr || isTRUE(force_mpfr)
  }

  if (requested_mpfr && !.rootWishartHD_compiled_with_mpfr()) {
    .warn_mpfr_not_compiled()
  }

  isTRUE(force_multiprecision)
}

.apply_multiprecision_request <- function(mprec,
                                          force_multiprecision = FALSE,
                                          force_mpfr = NULL,
                                          verbose = TRUE) {
  force <- .resolve_force_multiprecision(force_multiprecision, force_mpfr, verbose)
  if (force) {
    if (verbose) {
      message("Forcing arbitrary-precision backend via ",
              "options(rootWishartHD.force_multiprecision=TRUE) or force_multiprecision=TRUE")
    }
    return(TRUE)
  }
  mprec
}


.warn_adaptive_without_mpfr <- local({
  warned <- FALSE
  function() {
    if (!warned) {
      warning(
        "adaptive=TRUE requires an MPFR/GMP build (DW_USE_MPFR=1). ",
        "Using fixed Boost cpp_dec_float precision instead. For more fixed digits, ",
        "reinstall with environment variable DW_MP_DIGITS=<digits>; for runtime adaptive ",
        "precision, also set DW_USE_MPFR=1.",
        call. = FALSE
      )
      warned <<- TRUE
    }
    invisible(NULL)
  }
})

.sanitize_adaptive <- function(adaptive) {
  if (isTRUE(adaptive) && !.rootWishartHD_compiled_with_mpfr()) {
    .warn_adaptive_without_mpfr()
    return(FALSE)
  }
  isTRUE(adaptive)
}

.validate_theta_input <- function(x, arg = "x") {
  x <- as.numeric(x)
  if (length(x) == 0L) return(x)
  if (any(!is.finite(x))) {
    stop(arg, " must contain finite numeric values.", call. = FALSE)
  }
  bad <- !(x >= 0 & x <= 1)
  if (any(bad)) {
    stop(arg, " must be on the theta-scale and lie in [0,1]. ",
         "For a beta type II / generalized-root value lambda, convert by ",
         "theta = lambda/(1 + lambda); e.g. lambda = 5000 gives theta = ",
         signif(5000/5001, 8), ".", call. = FALSE)
  }
  x
}

.validate_nonnegative_input <- function(x, arg = "x") {
  x <- as.numeric(x)
  if (length(x) == 0L) return(x)
  if (any(!is.finite(x))) {
    stop(arg, " must contain finite numeric values.", call. = FALSE)
  }
  if (any(x < 0)) {
    stop(arg, " must be nonnegative on the single-Wishart argument scale.", call. = FALSE)
  }
  x
}

.resolve_s <- function(s = NULL, p = NULL) {
  if (is.null(s) && is.null(p)) {
    stop("s must be supplied; p is accepted only as an alias for s.", call. = FALSE)
  }
  if (!is.null(s) && !is.null(p) && !identical(as.numeric(s), as.numeric(p))) {
    stop("Both s and p were supplied but they differ. Use only s, or set p equal to s.", call. = FALSE)
  }
  if (is.null(s)) s <- p
  s
}

.validate_double_params <- function(s, m, n) {
  if (length(s) != 1L || !is.finite(s) ||
      abs(s - round(s)) > sqrt(.Machine$double.eps) || s < 1) {
    stop("s must be a positive integer dimension.", call. = FALSE)
  }
  if (length(m) != 1L || length(n) != 1L || !is.finite(m) || !is.finite(n)) {
    stop("m and n must be finite scalar parameters.", call. = FALSE)
  }
  if (m <= -1 || n <= -1) {
    stop("m and n must be greater than -1 in the beta/Jacobi parameterization.", call. = FALSE)
  }
  invisible(TRUE)
}

.validate_single_params <- function(n_min, n_max) {
  if (length(n_min) != 1L || length(n_max) != 1L ||
      !is.finite(n_min) || !is.finite(n_max) ||
      abs(n_min - round(n_min)) > sqrt(.Machine$double.eps) ||
      abs(n_max - round(n_max)) > sqrt(.Machine$double.eps) ||
      n_min < 1 || n_max < n_min) {
    stop("n_min and n_max must be positive integers with n_max >= n_min.", call. = FALSE)
  }
  invisible(TRUE)
}

.restore_original_order <- function(y_sorted, ord) {
  y <- y_sorted
  y[ord] <- y_sorted
  y
}

log_clamp <- function(x) {
  x <- pmin(0, pmax(-750, x)) # avoid exp underflow/overflow in base double path
  x
}


# Returns TRUE if we should use the arbitrary-precision backend.
precDoubleWishart_bool <- function(type, verbose = TRUE) {
  # Backward compat: old scripts sometimes used type = "fixed" to mean "use the fast fixed-precision path".
  if (length(type) == 1 && identical(type, "fixed")) type <- "double"
  
  type <- match.arg(type, c("double", "arbitrary"))
  
  if (type == "double") {
    if (verbose) message("Using double precision")
    FALSE
  } else {
    if (verbose) message("Using arbitrary precision")
    TRUE
  }
}

#' Double Wishart (Roy's largest root / multivariate beta) CDF
#'
#' Notes:
#' - Historical scripts may call with `p=` instead of `s=`; we accept both.
#' - `type="double"` stays on the fast path even if options(rootWishartHD.force_multiprecision=TRUE).
#' - `type="arbitrary"` uses Boost cpp_dec_float by default; local builds may opt in to MPFR/GMP.
#'
#' @param x Numeric vector in (0,1): theta = lambda/(1+lambda)
#' @param s Dimension (a.k.a. p in some scripts)
#' @param m,n Ensemble parameters (as used by the package's C++ backend)
#' @param p Alias for `s`
#'
#' @export


doubleWishart <- function (x, s = NULL, m, n, type = c("double", "arbitrary", "fixed"), verbose = TRUE,
                           force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL, p = NULL)
{
  s <- .resolve_s(s, p)
  .validate_double_params(s, m, n)
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  x <- .validate_theta_input(x, "x")
  ord <- order(x)
  xo <- x[ord]

  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)

  # The original unscaled Pfaffian path is fast for small dimensions, but for
  # moderate/high dimensions it can falsely collapse to zero because the
  # Pfaffian matrix is numerically ill-conditioned.  Use the scaled backend in
  # those regimes, while keeping the historical fast path for small double runs.
  use_scaled <- isTRUE(mprec) || as.integer(s) >= 50L
  if (use_scaled && exists("doubleWishart_scaled", mode = "function")) {
    if (verbose) message("Using scaled Pfaffian backend")
    y <- doubleWishart_scaled(
      xo, s = s, m = m, n = n,
      type = if (mprec) "arbitrary" else "double",
      verbose = FALSE,
      direct_b = FALSE,
      force_multiprecision = FALSE,
      adaptive = isTRUE(mprec) && rootWishartHD_mpfr_enabled(),
      start_digits10 = 300L,
      max_digits10 = 20000L,
      tol = 1e-12
    )
  } else {
    y <- .Call("_rootWishartHD_doubleWishart_raw", xo, s, m, n, mprec)
  }

  .restore_original_order(y, ord)
}


#' Double Wishart log-CDF / log-survival (log-scale, avoids saturation)
#'
#' For large (p,m,q) regimes, the true CDF is often extremely close to 0 or 1.
#' Returning a double-valued CDF then saturates (all 0 or all 1). This function
#' returns the result on the log scale.
#'
#' @param tail "lower" returns log(CDF). "upper" returns log(1-CDF).
#'   For the upper tail, the result can be `-Inf` when `1-CDF` underflows to 0 at
#'   the requested precision; `NaN` indicates numerical failure.
#' @param direct_b Use the non-recursive (Option C) construction for b(j).
#' @param scale_iter Number of symmetric equilibration iterations (Option D).
#' @param pf_method Pfaffian backend: "auto", "gauss", "svd", "schur", "lu".
#'   In arbitrary-precision mode, `pf_method="auto"` tries multiple backends (Gauss + LU)
#'   and takes a conservative value to reduce `CDF > 1` overshoot artifacts that
#'   can collapse the upper tail.
#' @param adaptive If TRUE, use runtime adaptive multiprecision (Option E).
#' @param start_digits10 Starting decimal digits for adaptive precision.
#' @param max_digits10 Maximum decimal digits for adaptive precision.
#' @param tol Convergence tolerance in absolute log-space.
#' @param use_arb If TRUE, request ARB backend (requires compilation with ROOTWISHART_USE_ARB).
#'
#' @inheritParams doubleWishart
#' @export
doubleWishart_log <- function(
    x, s = NULL, m, n,
    type = c("double", "arbitrary", "fixed"),
    tail = c("lower", "upper"),
    verbose = TRUE,
    force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL,
    direct_b = FALSE,
    scale_iter = 5L,
    pf_method = c("auto", "gauss", "svd", "schur", "lu"),
    adaptive = FALSE,
    start_digits10 = 300L,
    max_digits10 = 20000L,
    tol = 1e-30,
    use_arb = FALSE,
    p = NULL) {
  
  s <- .resolve_s(s, p)
  .validate_double_params(s, m, n)
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  x <- .validate_theta_input(x, "x")
  ord <- order(x)
  xo <- x[ord]
  tail <- match.arg(tail)
  pf_method <- match.arg(pf_method)
  pf_code <- switch(pf_method,
                    auto  = 0L,
                    gauss = 1L,
                    svd   = 2L,
                    schur = 3L,
                    lu    = 4L
  )
  tail_code <- if (tail == "lower") 0L else 1L
  
  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)
  
  # Upper tail is much harder numerically when F(x) ~ 1.
  # If the user is forcing multiprecision and didn't request adaptive precision explicitly,
  # enable adaptive precision by default for tail='upper'.
  if (tail == "upper" && isTRUE(mprec) && !isTRUE(adaptive) && .rootWishartHD_compiled_with_mpfr()) {
    adaptive <- TRUE
    if (verbose) message("tail='upper': enabling adaptive precision to resolve 1-F accurately")
  }
  adaptive <- .sanitize_adaptive(adaptive)
  
  .restore_original_order(.Call(
    "_rootWishartHD_doubleWishart_raw_log_experimental",
    xo, s, m, n,
    mprec,
    tail_code,
    isTRUE(direct_b),
    as.integer(scale_iter),
    as.integer(pf_code),
    isTRUE(adaptive),
    as.integer(start_digits10),
    as.integer(max_digits10),
    as.numeric(tol),
    isTRUE(use_arb)
  ), ord)
}


#' Double Wishart CDF (scaled: scaling + direct-b + adaptive MP)
#'
#' This computes the CDF but (like any double-valued CDF) may still saturate to 0/1
#' in extreme tails. Use doubleWishart_log(tail="upper") when you
#' need accurate tail probabilities.
#'
#' @inheritParams doubleWishart_log
#' @inheritParams doubleWishart
#' @export
doubleWishart_scaled <- function(
    x, s = NULL, m, n,
    type = c("double", "arbitrary", "fixed"),
    verbose = TRUE,
    force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL,
    direct_b = FALSE,
    scale_iter = 5L,
    pf_method = c("auto", "gauss", "svd", "schur", "lu"),
    adaptive = FALSE,
    start_digits10 = 200L,
    max_digits10 = 5000L,
    tol = 1e-30,
    use_arb = FALSE,
    p = NULL) {
  
  s <- .resolve_s(s, p)
  .validate_double_params(s, m, n)
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  x <- .validate_theta_input(x, "x")
  ord <- order(x)
  xo <- x[ord]
  pf_method <- match.arg(pf_method)
  pf_code <- switch(pf_method,
                    auto  = 0L,
                    gauss = 1L,
                    svd   = 2L,
                    schur = 3L,
                    lu    = 4L
  )
  
  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)
  adaptive <- .sanitize_adaptive(adaptive)
  
  .restore_original_order(.Call(
    "_rootWishartHD_doubleWishart_raw_experimental2",
    xo, s, m, n,
    mprec,
    isTRUE(direct_b),
    as.integer(scale_iter),
    as.integer(pf_code),
    isTRUE(adaptive),
    as.integer(start_digits10),
    as.integer(max_digits10),
    as.numeric(tol),
    isTRUE(use_arb)
  ), ord)
}


#' Double Wishart (robust Pfaffian dispatcher)
#'
#' This entry point forces pf_method="auto" and returns on the log scale
#' (either log-CDF or log-survival). It is intended as a stress-test tool for
#' large s regimes where any single Pfaffian backend can fail.
#'
#' @inheritParams doubleWishart_log
#' @inheritParams doubleWishart
#' @export
doubleWishart_robustPfaffians <- function(
    x, s = NULL, m, n,
    type = c("double", "arbitrary", "fixed"),
    tail = c("lower", "upper"),
    verbose = TRUE,
    force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL,
    direct_b = FALSE,
    scale_iter = 8L,
    adaptive = rootWishartHD_mpfr_enabled(),
    start_digits10 = 300L,
    max_digits10 = 20000L,
    tol = 1e-30,
    use_arb = FALSE,
    p = NULL) {
  
  s <- .resolve_s(s, p)
  .validate_double_params(s, m, n)
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  x <- .validate_theta_input(x, "x")
  ord <- order(x)
  xo <- x[ord]
  tail <- match.arg(tail)
  tail_code <- if (tail == "lower") 0L else 1L
  
  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)
  adaptive <- .sanitize_adaptive(adaptive)
  
  .restore_original_order(.Call(
    "_rootWishartHD_doubleWishart_raw_robustPfaffians",
    xo, s, m, n,
    mprec,
    tail_code,
    isTRUE(direct_b),
    as.integer(scale_iter),
    isTRUE(adaptive),
    as.integer(start_digits10),
    as.integer(max_digits10),
    as.numeric(tol),
    isTRUE(use_arb)
  ), ord)
}


#' Single Wishart log-CDF / log-survival (log-scale, avoids saturation)
#'
#' This is the single-Wishart analogue of doubleWishart_log().
#' It returns log(CDF) or log(1-CDF) to avoid 0/1 saturation in extreme tails.
#'
#' @param x Numeric vector (x >= 0) on the single-Wishart CDF argument scale.
#' @param n_min,n_max Integer parameters used by the C++ backend.
#' @param type "double" uses double precision. "arbitrary" uses multiprecision backend.
#' @param tail "lower" returns log(CDF). "upper" returns log(1-CDF).
#'   For the upper tail, the result can be `-Inf` when `1-CDF` underflows to 0 at
#'   the requested precision; `NaN` indicates numerical failure.
#' @param adaptive If TRUE, use runtime adaptive multiprecision (slow but robust).
#' @param start_digits10 Starting decimal digits for adaptive precision.
#' @param max_digits10 Maximum decimal digits for adaptive precision.
#' @param tol Convergence tolerance in absolute log-space.
#' @param force_multiprecision Force the arbitrary-precision backend even if type="double".
#' @param force_mpfr Deprecated alias for force_multiprecision; kept only for older scripts.
#' @export
singleWishart_log <- function(
    x, n_min, n_max,
    type = c("double", "arbitrary", "fixed"),
    tail = c("lower", "upper"),
    verbose = TRUE,
    force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL,
    adaptive = FALSE,
    start_digits10 = 300L,
    max_digits10 = 20000L,
    tol = 1e-12) {
  
  .validate_single_params(n_min, n_max)
  x <- .validate_nonnegative_input(x, "x")
  o <- order(x)
  xo <- x[o]
  
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  tail <- match.arg(tail)
  tail_code <- if (tail == "lower") 0L else 1L
  
  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)
  
  # Upper tail needs adaptive by default if MP is requested
  if (tail == "upper" && isTRUE(mprec) && !isTRUE(adaptive) && .rootWishartHD_compiled_with_mpfr()) {
    adaptive <- TRUE
    if (verbose) message("tail='upper': enabling adaptive precision to resolve 1-F accurately")
  }
  adaptive <- .sanitize_adaptive(adaptive)
  
  out <- .Call(
    "_rootWishartHD_singleWishart_raw_log_experimental",
    xo,
    as.integer(n_min),
    as.integer(n_max),
    isTRUE(mprec),
    as.integer(tail_code),
    isTRUE(adaptive),
    as.integer(start_digits10),
    as.integer(max_digits10),
    as.numeric(tol)
  )
  
  out2 <- out
  out2[o] <- out
  out2
}

#' Single Wishart CDF (scaled)
#'
#' Returns a double-valued CDF in [0,1]. For deep tails, prefer
#' singleWishart_log(tail="upper").
#'
#' @inheritParams singleWishart_log
#' @export
singleWishart_cdf <- function(
    x, n_min, n_max,
    type = c("double", "arbitrary", "fixed"),
    verbose = TRUE,
    force_multiprecision = getOption("rootWishartHD.force_multiprecision", FALSE),
    force_mpfr = NULL,
    adaptive = FALSE,
    start_digits10 = 200L,
    max_digits10 = 5000L,
    tol = 1e-12) {
  
  .validate_single_params(n_min, n_max)
  x <- .validate_nonnegative_input(x, "x")
  o <- order(x)
  xo <- x[o]
  
  type <- match.arg(type)
  if (identical(type, "fixed")) type <- "double"
  mprec <- precDoubleWishart_bool(type, verbose = verbose)
  mprec <- .apply_multiprecision_request(mprec, force_multiprecision, force_mpfr, verbose)
  adaptive <- .sanitize_adaptive(adaptive)
  
  out <- .Call(
    "_rootWishartHD_singleWishart_raw_experimental2",
    xo,
    as.integer(n_min),
    as.integer(n_max),
    isTRUE(mprec),
    isTRUE(adaptive),
    as.integer(start_digits10),
    as.integer(max_digits10),
    as.numeric(tol)
  )
  
  out2 <- out
  out2[o] <- out
  out2
}
