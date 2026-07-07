#' Roy's largest root p-value (upper tail)
#'
#' Computes p-values for Roy's largest root using log-survival when available.
#'
#' @param lambda_or_theta Numeric vector of observed values.
#' @param s,m,n Jacobi parameters (Chiani parameterization).
#' @param input "auto", "theta", or "lambda".
#' @param scale Return scale: "p", "logp", or "log10p".
#' @param backend "logexp" (recommended) or "robust".
#' @param type Passed to underlying CDF implementation, e.g. "arbitrary".
#' @param adaptive Logical; enables adaptive precision for tail evaluation.
#' @param start_digits10,max_digits10,tol Precision controls for tail evaluation.
#' @param pass1_max_digits10 Digits cap for the initial (cheap) exact pass. Only unresolved points are refined.
#' @param fast_try_double Logical; if TRUE (default) compute a fast double-precision approximation first and only fall back to slow exact tail evaluation when needed.
#' @param fast_backend Fast backend for the initial pass: "scaled" uses doubleWishart_scaled() when available; "base" uses doubleWishart().
#' @param verbose Logical.
#' @return Numeric vector. Adds attributes: "status" ("ok" or "unresolved_tail") and "method" ("fast_double" or "exact").
#' @export
doubleWishart_pvalue <- function(lambda_or_theta, s, m, n,
                                 input = c("auto","theta","lambda"),
                                 scale = c("p","logp","log10p"),
                                 backend = c("logexp","robust"),
                                 type = "arbitrary",
                                 adaptive = rootWishartHD_mpfr_enabled(),
                                 start_digits10 = 300L,
                                 max_digits10 = 20000L,
                                 tol = 1e-12,
                                 pass1_max_digits10 = 3000L,
                                 fast_try_double = TRUE,
                                 fast_backend = c("scaled","base"),
                                 verbose = FALSE) {
  input <- match.arg(input)
  scale <- match.arg(scale)
  backend <- match.arg(backend)
  fast_backend <- match.arg(fast_backend)
  
  .validate_double_params(s, m, n)
  x <- as.numeric(lambda_or_theta)
  if (length(x) == 0L) return(x)
  if (any(!is.finite(x))) stop("lambda_or_theta must contain finite numeric values.", call. = FALSE)
  if (input == "auto") {
    if (any(x > 1, na.rm = TRUE)) {
      if (any(x >= 0 & x <= 1, na.rm = TRUE)) {
        warning("input='auto' is interpreting all values as beta type II lambda because at least one value is > 1. Use input='theta' or input='lambda' explicitly for mixed or ambiguous vectors.", call. = FALSE)
      }
      input <- "lambda"
    } else {
      input <- "theta"
    }
  }
  if (input == "lambda" && any(x < 0)) stop("lambda values must be nonnegative.", call. = FALSE)
  theta <- if (input == "lambda") x/(1 + x) else x
  theta <- .validate_theta_input(theta, "theta")
  safe_fast_try_double <- isTRUE(fast_try_double) &&
    as.integer(s) < 50L && min(m, n) > 0
  if (isTRUE(fast_try_double) && !safe_fast_try_double && verbose) {
    message("Bypassing fast double pass to avoid false 0/1 CDF saturation",
            if (as.integer(s) >= 50L) " (s >= 50)" else "",
            if (min(m, n) <= 0) " (boundary Jacobi parameters)" else "")
  }
  
  # --- Exact log-survival provider (may be slow) ---
  logsf_fun <- switch(
    backend,
    logexp = function(z, ...) doubleWishart_log(z, s = s, m = m, n = n,
                                                             type = type, tail = "upper", ...),
    robust = function(z, ...) doubleWishart_robustPfaffians(z, s = s, m = m, n = n,
                                                            type = type, tail = "upper", ...)
  )
  
  status <- rep("ok", length(theta))
  method <- rep(if (safe_fast_try_double) "fast_double" else "exact", length(theta))
  logsf <- rep(NA_real_, length(theta))
  
  # --- Fast pass in double (only works when CDF isn't saturated to 1) ---
  need <- rep(TRUE, length(theta))
  if (safe_fast_try_double) {
    cdf_fast <- tryCatch({
      if (fast_backend == "scaled" && exists("doubleWishart_scaled")) {
        doubleWishart_scaled(theta, s = s, m = m, n = n,
                                    type = "double", verbose = FALSE,
                                    direct_b = FALSE,
                                    force_multiprecision = FALSE, adaptive = FALSE)
      } else {
        doubleWishart(theta, s = s, m = m, n = n,
                      type = "double", verbose = FALSE,
                      force_multiprecision = FALSE)
      }
    }, error = function(e) rep(NA_real_, length(theta)))
    
    cdf_fast <- pmin(pmax(cdf_fast, 0), 1)
    
    ok_fast <- is.finite(cdf_fast) & !is.na(cdf_fast) & (cdf_fast < 1)
    logsf_fast <- rep(NA_real_, length(theta))
    logsf_fast[ok_fast] <- log1p(-cdf_fast[ok_fast])
    
    ok_fast2 <- ok_fast & is.finite(logsf_fast) & !is.na(logsf_fast)
    logsf[ok_fast2] <- logsf_fast[ok_fast2]
    need <- !ok_fast2
  }
  
  # --- Exact pass only where needed ---
  if (any(need)) {
    method[need] <- "exact"
    
    pass1_cap <- as.integer(min(as.integer(pass1_max_digits10), as.integer(max_digits10)))
    
    # Two-pass strategy implemented here (never forwarded to underlying functions):
    # (1) cheap exact pass capped at pass1_max_digits10
    # (2) refine only unresolved points up to max_digits10
    logsf1 <- logsf_fun(theta[need],
                        adaptive = adaptive,
                        start_digits10 = as.integer(start_digits10),
                        max_digits10 = pass1_cap,
                        tol = tol,
                        verbose = verbose)
    
    need2 <- !is.finite(logsf1) | is.na(logsf1)
    logsf_exact <- logsf1
    
    if (any(need2)) {
      logsf_exact[need2] <- logsf_fun(theta[need][need2],
                                      adaptive = adaptive,
                                      start_digits10 = as.integer(start_digits10),
                                      max_digits10 = as.integer(max_digits10),
                                      tol = tol,
                                      verbose = verbose)
      need3 <- !is.finite(logsf_exact) | is.na(logsf_exact)
      # status is a vector; we need to map back to original indices
      idx_need <- which(need)
      status[idx_need[need3]] <- "unresolved_tail"
    }
    
    logsf[need] <- logsf_exact
  }
  
  out <- switch(
    scale,
    logp   = logsf,
    log10p = -logsf / log(10),
    p      = exp(logsf)
  )
  
  attr(out, "status") <- if (all(status == "ok")) "ok" else status
  attr(out, "method") <- if (all(method == method[1])) method[1] else method
  out
}


#' Roy's largest root critical value
#'
#' Finds theta (or lambda) such that P(Theta >= theta) = alpha using log-survival.
#'
#' @param alpha Tail probability in (0,1).
#' @param s,m,n Jacobi parameters (Chiani parameterization).
#' @param return "theta" or "lambda".
#' @param backend "logexp" (recommended) or "robust".
#' @param type Passed to underlying implementation.
#' @param adaptive Logical; enables adaptive precision for tail evaluation.
#' @param start_digits10,max_digits10,tol Precision controls for tail evaluation.
#' @param pass1_max_digits10 Digits cap for the initial (cheap) exact pass. Only unresolved evaluations are refined.
#' @param fast_try_double Logical; if TRUE (default) use fast double evaluation first and fall back to exact only if needed.
#' @param fast_backend Fast backend for the initial pass: "scaled" uses doubleWishart_scaled() when available; "base" uses doubleWishart().
#' @param verbose Logical.
#' @param max_iter Maximum bisection iterations.
#' @export
doubleWishart_qalpha <- function(alpha, s, m, n,
                                 return = c("theta","lambda"),
                                 backend = c("logexp","robust"),
                                 type = "arbitrary",
                                 adaptive = rootWishartHD_mpfr_enabled(),
                                 start_digits10 = 300L,
                                 max_digits10 = 20000L,
                                 tol = 1e-12,
                                 pass1_max_digits10 = 3000L,
                                 fast_try_double = TRUE,
                                 fast_backend = c("scaled","base"),
                                 verbose = FALSE,
                                 max_iter = 120L) {
  return <- match.arg(return)
  backend <- match.arg(backend)
  fast_backend <- match.arg(fast_backend)
  .validate_double_params(s, m, n)
  a <- as.numeric(alpha)
  if (length(a) != 1L) stop("alpha must be a single number.", call. = FALSE)
  if (any(!is.finite(a)) || any(!(a > 0 & a < 1))) stop("alpha must be in (0,1).", call. = FALSE)
  safe_fast_try_double <- isTRUE(fast_try_double) &&
    as.integer(s) < 50L && min(m, n) > 0
  if (isTRUE(fast_try_double) && !safe_fast_try_double && verbose) {
    message("Bypassing fast double bracketing to avoid false 0/1 CDF saturation",
            if (as.integer(s) >= 50L) " (s >= 50)" else "",
            if (min(m, n) <= 0) " (boundary Jacobi parameters)" else "")
  }
  log_target <- log(a)
  
  logsf_exact_fun <- switch(
    backend,
    logexp = function(z, ...) doubleWishart_log(z, s = s, m = m, n = n,
                                                             type = type, tail = "upper", ...),
    robust = function(z, ...) doubleWishart_robustPfaffians(z, s = s, m = m, n = n,
                                                            type = type, tail = "upper", ...)
  )
  
  logsf_fast_one <- function(th) {
    cdf <- tryCatch({
      if (fast_backend == "scaled" && exists("doubleWishart_scaled")) {
        doubleWishart_scaled(th, s = s, m = m, n = n,
                                    type = "double", verbose = FALSE,
                                    direct_b = FALSE,
                                    force_multiprecision = FALSE, adaptive = FALSE)
      } else {
        doubleWishart(th, s = s, m = m, n = n,
                      type = "double", verbose = FALSE,
                      force_multiprecision = FALSE)
      }
    }, error = function(e) NA_real_)
    
    if (!is.finite(cdf) || is.na(cdf)) return(NA_real_)
    cdf <- min(max(cdf, 0), 1)
    if (cdf >= 1) return(-Inf)   # SF=0 exactly
    log1p(-cdf)
  }
  
  fast_cdf_vec <- function(th_vec) {
    th_vec <- as.numeric(th_vec)
    out <- rep(NA_real_, length(th_vec))
    
    # Prefer vectorized calls (much faster than sapply one-by-one)
    out <- tryCatch({
      if (fast_backend == "scaled" && exists("doubleWishart_scaled")) {
        doubleWishart_scaled(th_vec, s = s, m = m, n = n,
                                    type = "double", verbose = FALSE,
                                    direct_b = FALSE,
                                    force_multiprecision = FALSE, adaptive = FALSE)
      } else {
        doubleWishart(th_vec, s = s, m = m, n = n,
                      type = "double", verbose = FALSE,
                      force_multiprecision = FALSE)
      }
    }, error = function(e) out)
    
    # Clamp into [0,1] where finite
    ok <- is.finite(out) & !is.na(out)
    out[ok] <- pmin(pmax(out[ok], 0), 1)
    out
  }
  
  logsf_eval <- function(th, use_fast = TRUE) {
    # Exact support endpoints.  Do not pass x=0 or x=1 to the Pfaffian
    # backend: in boundary Jacobi cases (e.g. m=n=0) the matrix formula is
    # numerically singular at the endpoint and can return the wrong sign for
    # the bracketing test.
    th <- as.numeric(th)
    if (th <= 0) return(0)        # log P(Theta >= 0) = log(1)
    if (th >= 1) return(-Inf)     # log P(Theta >= 1) = log(0)

    if (isTRUE(use_fast) && safe_fast_try_double) {
      lf <- logsf_fast_one(th)
      if (is.finite(lf) && !is.na(lf)) return(lf)
    }
    
    # Two-pass strategy implemented here (never forwarded to underlying functions):
    # (1) cheap exact pass capped at pass1_max_digits10
    # (2) refine only if unresolved up to max_digits10
    pass1_cap <- as.integer(min(as.integer(pass1_max_digits10), as.integer(max_digits10)))
    lf1 <- logsf_exact_fun(th,
                           adaptive = adaptive,
                           start_digits10 = as.integer(start_digits10),
                           max_digits10 = pass1_cap,
                           tol = tol,
                           verbose = verbose)
    if (is.finite(lf1) && !is.na(lf1)) return(lf1)
    
    logsf_exact_fun(th,
                    adaptive = adaptive,
                    start_digits10 = as.integer(start_digits10),
                    max_digits10 = as.integer(max_digits10),
                    tol = tol,
                    verbose = verbose)
  }
  
  had_unresolved <- FALSE
  
  # --- Bracket using exact support endpoints and, when safe, a fast SF grid near 1 ---
  lo <- 0
  hi <- 1
  
  grid <- sort(unique(c(seq(0.5, 1 - 1e-6, length.out=400),
                        1 - 10^(-seq(1, 16, by=1)))))
  grid <- pmin(pmax(grid, lo), 1 - 1e-12)
  
  # Optional fast double CDF grid for bracketing.  For large s this grid can be
  # misleading because the CDF may falsely saturate to 0/1, so it is disabled.
  if (safe_fast_try_double) {
    cdfg <- fast_cdf_vec(grid)
    cdfg <- pmin(pmax(cdfg, 0), 1)
    sf <- 1 - cdfg
    
    # enforce monotone non-increasing SF (grid increasing)
    sf_m <- sf
    for (k in 2:length(sf_m)) sf_m[k] <- min(sf_m[k-1], sf_m[k])
    
    # pick first index where SF <= alpha
    j <- which(is.finite(sf_m) & (sf_m <= a))[1]
    if (!is.na(j)) {
      hi <- grid[j]
      lo <- if (j == 1) lo else grid[j-1]
    }
  }
  
  flo <- logsf_eval(lo, use_fast = safe_fast_try_double) - log_target
  fhi <- logsf_eval(hi, use_fast = safe_fast_try_double) - log_target
  
  if (!is.finite(flo) || is.na(flo)) stop("Failed to evaluate logSF at lower bracket.")
  if (!is.finite(fhi) || is.na(fhi)) fhi <- -Inf

  # If the fast CDF grid produced a misleading bracket, discard it and
  # retry on the full support using exact/log-scale evaluations only.
  used_fast_bracket <- safe_fast_try_double
  if (!(flo > 0 && fhi < 0) && safe_fast_try_double) {
    if (verbose) message("doubleWishart_qalpha: fast bracketing failed; retrying with exact-only bracketing")
    lo <- 0; hi <- 1
    flo <- logsf_eval(lo, use_fast = FALSE) - log_target
    fhi <- logsf_eval(hi, use_fast = FALSE) - log_target
    if (!is.finite(fhi) || is.na(fhi)) fhi <- -Inf
    used_fast_bracket <- FALSE
  }
  
  if (!(flo > 0 && fhi < 0)) {
    warning("Bracket sign condition failed after search; returning NA.")
    out <- NA_real_
    attr(out, "status") <- "unresolved_tail"
    attr(out, "method") <- if (used_fast_bracket) "fast_then_exact" else "exact"
    return(out)
  }
  
  use_fast_bisect <- safe_fast_try_double && used_fast_bracket

  for (iter in seq_len(max_iter)) {
    mid <- (lo + hi) / 2
    fmid <- logsf_eval(mid, use_fast = use_fast_bisect) - log_target
    
    if (!is.finite(fmid) || is.na(fmid)) {
      if (use_fast_bisect) {
        use_fast_bisect <- FALSE
        had_unresolved <- TRUE
        next
      }
      hi <- mid
      had_unresolved <- TRUE
      next
    }
    if (abs(fmid) < 1e-10) break
    if (fmid > 0) lo <- mid else hi <- mid
  }
  
  theta <- (lo + hi) / 2
  out <- if (return == "theta") theta else theta / (1 - theta)
  attr(out, "status") <- if (had_unresolved) "unresolved_tail" else "ok"
  attr(out, "method") <- if (used_fast_bracket) "fast_then_exact" else "exact"
  out
}

#' Single Wishart upper-tail p-value
#'
#' Computes p = P(X >= x) using log-survival when needed.
#' Fast path: double CDF via singleWishart_cdf(), then log1p(-F).
#' Fallback: logSF via singleWishart_log(tail="upper").
#'
#' @param x Numeric vector (x >= 0) on the single-Wishart CDF argument scale.
#' @param n_min,n_max Integer parameters used by the C++ backend.
#' @param scale Return scale: "p", "logp", or "log10p".
#' @param backend "logexp" uses singleWishart_log() for exact tail.
#' @param adaptive,start_digits10,max_digits10,tol Precision controls for exact tail.
#' @param pass1_max_digits10 Cheap exact pass cap (two-pass refinement inside wrapper).
#' @param fast_try_double If TRUE, try a fast double pass first.
#' @param verbose If TRUE, message on fallback.
#' @export
singleWishart_pvalue <- function(x, n_min, n_max,
                                 scale = c("p","logp","log10p"),
                                 backend = c("logexp"),
                                 adaptive = rootWishartHD_mpfr_enabled(),
                                 start_digits10 = 300L,
                                 max_digits10 = 20000L,
                                 tol = 1e-12,
                                 pass1_max_digits10 = 3000L,
                                 fast_try_double = TRUE,
                                 verbose = FALSE,
                                 sanity_check = TRUE,
                                 sanity_ratio = 1e6,
                                 sanity_min_cdf = 1e-12) {
  scale <- match.arg(scale)
  backend <- match.arg(backend)
  .validate_single_params(n_min, n_max)
  x <- .validate_nonnegative_input(x, "x")
  safe_fast_try_double <- isTRUE(fast_try_double) && !precSingleWishart_bool(as.integer(n_min), as.integer(n_max))
  if (isTRUE(fast_try_double) && !safe_fast_try_double && verbose) {
    message("large single-Wishart dimensions: bypassing fast double pass to avoid false tail saturation")
  }
  
  # Fast double logSF from CDF
  logsf_fast <- function(z) {
    z <- as.numeric(z)
    
    Fz <- tryCatch(
      singleWishart_cdf(z, n_min=n_min, n_max=n_max,
                                  type="double", force_multiprecision=FALSE, adaptive=FALSE, verbose=FALSE),
      error = function(e) rep(NA_real_, length(z))
    )
    
    ok <- is.finite(Fz) & !is.na(Fz)
    Fz <- pmin(pmax(Fz, 0), 1)
    
    # ---- Tiny sanity check: if fast double CDF is wildly wrong, invalidate fast path ----
    if (isTRUE(sanity_check) && any(ok)) {
      idx <- which.max(z)         # check at largest z (most informative)
      cdf_fast_chk <- Fz[idx]
      
      # Cheap multiprecision logSF at this single point (fixed precision, no adaptive)
      logsf_mp_chk <- tryCatch({
        .Call("_rootWishartHD_singleWishart_raw_log_experimental",
              as.numeric(z[idx]),
              as.integer(n_min),
              as.integer(n_max),
              TRUE,     # mp=TRUE
              1L,       # tail_code=upper => logSF
              FALSE,    # adaptive=FALSE (cheap)
              0L, 0L,
              0.0)
      }, error = function(e) NA_real_)
      
      if (is.finite(logsf_mp_chk) && !is.na(logsf_mp_chk)) {
        cdf_mp_chk <- -expm1(logsf_mp_chk)   # stable: 1-exp(logSF)
        if (is.finite(cdf_mp_chk) && !is.na(cdf_mp_chk) && cdf_mp_chk > sanity_min_cdf) {
          denom <- max(cdf_fast_chk, 1e-300)
          ratio <- cdf_mp_chk / denom
          
          if (ratio > sanity_ratio || ratio < 1/sanity_ratio) {
            if (verbose) warning(sprintf(
              "singleWishart_pvalue: fast-double CDF failed sanity check at x=%.6g (F_fast=%.3e, F_mp~=%.3e). Falling back to exact.",
              z[idx], cdf_fast_chk, cdf_mp_chk
            ))
            return(rep(NA_real_, length(z)))  # <-- KEY: force exact fallback
          }
        }
      }
    }
    # ---- end sanity check ----
    
    out <- rep(NA_real_, length(z))
    out[ok] <- ifelse(Fz[ok] >= 1, -Inf, log1p(-Fz[ok]))  # logSF
    out
  }
  
  # Exact logSF
  logsf_exact_fun <- function(z, maxd) {
    singleWishart_log(z, n_min=n_min, n_max=n_max,
                                   type="arbitrary", tail="upper",
                                   adaptive=adaptive,
                                   start_digits10=as.integer(start_digits10),
                                   max_digits10=as.integer(maxd),
                                   tol=tol,
                                   verbose=verbose)
  }
  
  # Two-pass exact: cheap pass then refine unresolved
  pass1_cap <- as.integer(min(as.integer(pass1_max_digits10), as.integer(max_digits10)))
  
  logsf <- rep(NA_real_, length(x))
  method <- rep("exact", length(x))
  status <- rep("ok", length(x))
  
  if (safe_fast_try_double) {
    lf <- logsf_fast(x)
    take_fast <- is.finite(lf) & !is.na(lf)
    logsf[take_fast] <- lf[take_fast]
    method[take_fast] <- "fast_double"
  }
  
  need <- is.na(logsf)
  if (any(need)) {
    if (verbose) message("singleWishart_pvalue: falling back to exact logSF for unresolved points")
    idx_need <- which(need)
    lf_exact <- logsf_exact_fun(x[idx_need], pass1_cap)
    need2 <- is.na(lf_exact) | is.nan(lf_exact)
    if (any(need2)) {
      lf_exact[need2] <- logsf_exact_fun(x[idx_need][need2], as.integer(max_digits10))
    }
    logsf[idx_need] <- lf_exact
    method[idx_need] <- "exact"
  }
  
  bad <- is.na(logsf) | is.nan(logsf)
  if (any(bad)) status[bad] <- "unresolved_tail"
  
  out <- switch(scale,
                p     = exp(logsf),
                logp  = logsf,
                log10p = -logsf / log(10))
  
  attr(out, "status") <- if (length(unique(status)) == 1) unique(status) else status
  attr(out, "method") <- if (length(unique(method)) == 1) unique(method) else method
  out
}

#' Single Wishart critical value for upper-tail level alpha
#'
#' Solves logSF(x) = log(alpha) via bisection, using fast-then-exact logSF evaluation.
#'
#' @param alpha Upper-tail probability in (0,1).
#' @param n_min,n_max Integer parameters.
#' @param return "x" returns the CDF argument x (single-Wishart scale).
#' @inheritParams singleWishart_pvalue
#' @param max_iter Max bisection iterations.
#' @export
singleWishart_qalpha <- function(alpha, n_min, n_max,
                                 return = c("x"),
                                 backend = c("logexp"),
                                 adaptive = rootWishartHD_mpfr_enabled(),
                                 start_digits10 = 300L,
                                 max_digits10 = 20000L,
                                 tol = 1e-12,
                                 pass1_max_digits10 = 3000L,
                                 fast_try_double = TRUE,
                                 verbose = FALSE,
                                 max_iter = 120L,
                                 max_expand = 200L) {
  return <- match.arg(return)
  backend <- match.arg(backend)
  .validate_single_params(n_min, n_max)
  a <- as.numeric(alpha)
  if (length(a) != 1L) stop("alpha must be a single number.", call. = FALSE)
  if (!is.finite(a) || !(a > 0 && a < 1)) stop("alpha must be in (0,1).", call. = FALSE)
  safe_fast_try_double <- isTRUE(fast_try_double) && !precSingleWishart_bool(as.integer(n_min), as.integer(n_max))
  if (isTRUE(fast_try_double) && !safe_fast_try_double && verbose) {
    message("large single-Wishart dimensions: bypassing fast double bracketing to avoid false tail saturation")
  }
  log_target <- log(a)
  
  # Exact logSF (tail upper) with two-pass cap
  logsf_exact <- function(z, maxd) {
    singleWishart_log(z, n_min=n_min, n_max=n_max,
                                   type="arbitrary", tail="upper",
                                   adaptive=adaptive,
                                   start_digits10=as.integer(start_digits10),
                                   max_digits10=as.integer(maxd),
                                   tol=tol,
                                   verbose=verbose)
  }
  
  pass1_cap <- as.integer(min(as.integer(pass1_max_digits10), as.integer(max_digits10)))
  
  # Fast logSF from double CDF (may be unreliable for singleWishart)
  logsf_fast_one <- function(z) {
    Fz <- tryCatch(
      singleWishart_cdf(z, n_min=n_min, n_max=n_max,
                                  type="double", force_multiprecision=FALSE, adaptive=FALSE, verbose=FALSE),
      error=function(e) NA_real_
    )
    if (!is.finite(Fz) || is.na(Fz)) return(NA_real_)
    Fz <- min(max(Fz, 0), 1)
    if (Fz >= 1) return(-Inf)       # SF = 0
    log1p(-Fz)                      # logSF
  }
  
  # Combined evaluator: try fast, then exact two-pass
  logsf_eval <- function(z, use_fast=TRUE) {
    if (use_fast) {
      lf <- logsf_fast_one(z)
      if (is.finite(lf) && !is.na(lf)) return(lf)
    }
    lf1 <- logsf_exact(z, pass1_cap)
    if (is.finite(lf1) && !is.na(lf1) && !is.nan(lf1)) return(lf1)
    logsf_exact(z, as.integer(max_digits10))
  }
  
  # Attempt to bracket logSF(z) = log(alpha)
  bracket_once <- function(use_fast=TRUE) {
    lo <- 0
    hi <- 1
    
    flo <- logsf_eval(lo, use_fast=use_fast) - log_target
    # At x=0, SF ~ 1 => logSF ~ 0
    if (!is.finite(flo) || is.na(flo) || is.nan(flo)) flo <- 0 - log_target
    
    fhi <- logsf_eval(hi, use_fast=use_fast) - log_target
    expand <- 0L
    while (is.finite(fhi) && !is.na(fhi) && !is.nan(fhi) && fhi > 0 && expand < max_expand) {
      hi <- hi * 2
      if (!is.finite(hi)) break
      fhi <- logsf_eval(hi, use_fast=use_fast) - log_target
      expand <- expand + 1L
    }
    
    list(lo=lo, hi=hi, flo=flo, fhi=fhi)
  }
  
  # 1) try bracketing with fast path
  br <- bracket_once(use_fast = safe_fast_try_double)
  used_fast_bracket <- safe_fast_try_double
  
  # 2) If it failed and we used fast, retry with exact-only bracketing (key fix)
  if (!(is.finite(br$flo) && is.finite(br$fhi) && br$flo > 0 && br$fhi < 0) && safe_fast_try_double) {
    if (verbose) message("singleWishart_qalpha: fast bracketing failed; retrying with exact-only bracketing")
    br <- bracket_once(use_fast = FALSE)
    used_fast_bracket <- FALSE
  }
  
  if (!(is.finite(br$flo) && is.finite(br$fhi) && br$flo > 0 && br$fhi < 0)) {
    warning("Bracket sign condition failed; returning NA.")
    out <- NA_real_
    attr(out, "status") <- "unresolved_tail"
    attr(out, "method") <- if (safe_fast_try_double) "fast_then_exact" else "exact"
    return(out)
  }
  
  lo <- br$lo; hi <- br$hi
  had_unresolved <- FALSE
  use_fast_bisect <- safe_fast_try_double && used_fast_bracket  # keep fast only when safe
  
  for (iter in seq_len(max_iter)) {
    mid <- (lo + hi) / 2
    fmid <- logsf_eval(mid, use_fast=use_fast_bisect) - log_target
    
    if (!is.finite(fmid) || is.na(fmid) || is.nan(fmid)) {
      # If fast path is unstable, drop it and continue exact
      if (use_fast_bisect) {
        use_fast_bisect <- FALSE
        had_unresolved <- TRUE
        next
      }
      hi <- mid
      had_unresolved <- TRUE
      next
    }
    
    if (abs(fmid) < 1e-10) break
    if (fmid > 0) lo <- mid else hi <- mid
  }
  
  out <- (lo + hi) / 2
  attr(out, "status") <- if (had_unresolved) "unresolved_tail" else "ok"
  attr(out, "method") <- if (safe_fast_try_double) "fast_then_exact" else "exact"
  out
}