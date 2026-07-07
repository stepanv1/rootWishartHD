#include "rootwishart_portable.h"

#include <Rcpp.h>
#include <RcppEigen.h>
// [[Rcpp::depends(BH, RcppEigen)]]

#include <Eigen/Dense>
#include <Eigen/SVD>
#include <Eigen/LU>

#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/gamma.hpp>

#include <cmath>
#include <limits>

using namespace Rcpp;
using namespace Eigen;

using mp_float = rootWishart::mp_float;

// ------------------------ generic helpers ------------------------

template <class T, class U>
inline T pow_generic(const T& base, const U& exponent) {
  using std::exp;
  using std::log;
  return exp(T(exponent) * log(base));
}

// log1mexp(a) for a <= 0: returns log(1 - exp(a)) stably.
// If a > 0 due to numerical overshoot, we clamp to 0 to avoid NaN.
template <class T>
inline T log1mexp(T a) {
  using std::log;
  using std::exp;
  using std::log1p;
  using std::expm1;

  if (a > T(0)) a = T(0);
  // threshold at -log(2)
  const T t = -log(T(2));
  if (a > t) {
    // log( -expm1(a) ) is stable when exp(a) close to 1
    return log(-expm1(a));
  }
  return log1p(-exp(a));
}

// multivariate gamma function (log or plain)
template <class T>
T mgamma_C(const T& x, int m, bool logar) {
  using std::log;
  using std::exp;
  using boost::math::constants::pi;

  if (logar) {
    T res = T(0.25) * T(m) * T(m - 1) * log(pi<T>());
    for (int i = 0; i < m; i++) {
      res += boost::math::lgamma(x - T(0.5 * i));
    }
    return res;
  } else {
    T res = pow_generic(pi<T>(), T(0.25) * T(m) * T(m - 1));
    for (int i = 0; i < m; i++) {
      res *= boost::math::tgamma(x - T(0.5 * i));
    }
    return res;
  }
}

// log constant factor for single Wishart CDF
// mirrors singleWishart_constDP/MP but computed in log-domain for stability.
template <class T>
T log_singleWishart_const(int n_min, int n_max) {
  using std::log;
  using boost::math::constants::pi;

  const int n_mat = n_min + (n_min % 2);
  const T alpha = T(0.5) * T(n_max - n_min - 1);

  // log K1
  T logK1 = T(0.5) * T(n_min) * T(n_min) * log(pi<T>());
  logK1 -= T(0.5) * T(n_min) * T(n_max) * log(T(2));
  logK1 -= mgamma_C(T(0.5) * T(n_max), n_min, true);
  logK1 -= mgamma_C(T(0.5) * T(n_min), n_min, true);

  // log K2
  T logK2 = (alpha * T(n_mat) + T(0.5) * T(n_mat) * T(n_mat + 1)) * log(T(2));
  for (int k = 0; k < n_mat; k++) {
    logK2 += boost::math::lgamma(alpha + T(k) + T(1));
  }

  return logK1 + logK2;
}

// Build the skew-symmetric matrix A for the Pfaffian representation.
// Returns false if numerical issues are detected.
template <class T>
bool build_A(const T& xx, int n_min, int n_max, Eigen::Matrix<T, Dynamic, Dynamic>& A) {
  typedef Eigen::Matrix<T, Dynamic, 1> Vec;

  const int n_mat = n_min + (n_min % 2);
  const T alpha = T(0.5) * T(n_max - n_min - 1);

  A.resize(n_mat, n_mat);
  A.setZero();

  // Pre-compute arrays
  Vec p(n_min);
  Vec g(n_min);
  Vec q(2 * n_min - 2);

  // Extra column if n_min odd
  if (n_min != n_mat) {
    Vec alpha_vec(n_min);
    const T alpha_last = T(0.5) * T(n_max + n_min + 1);
    for (int i = 0; i < n_min; i++) {
      alpha_vec(i) = alpha + T(i) + T(1);
      // gamma_p(a, x) is regularized lower incomplete gamma P(a, x)
      T v = pow_generic(T(2), -alpha_last) *
        boost::math::gamma_p(alpha_vec(i), T(0.5) * xx) /
        boost::math::tgamma(alpha_last);
      if (!rootWishart::is_finite(v)) return false;
      A(i, n_min) = v;
      A(n_min, i) = -v;
    }
  }

  for (int i = 0; i < n_min; i++) {
    p(i) = boost::math::gamma_p(alpha + T(i) + T(1), T(0.5) * xx);
    g(i) = boost::math::tgamma(alpha + T(i) + T(1));
    if (!rootWishart::is_finite(p(i)) || !rootWishart::is_finite(g(i))) return false;
  }

  for (int i = 0; i < (2 * n_min - 2); i++) {
    const T e = T(2) * alpha + T(i) + T(2);
    T v = pow_generic(T(0.5), e) *
      boost::math::tgamma(e) *
      boost::math::gamma_p(e, xx);
    if (!rootWishart::is_finite(v)) return false;
    q(i) = v;
  }

  for (int i = 0; i < n_min; i++) {
    T b = T(0.5) * p(i) * p(i);
    for (int j = i; j < (n_min - 1); j++) {
      const T denom = g(i) * g(j + 1);
      if (denom == T(0)) return false;
      b -= q(i + j) / denom;
      T aij = p(i) * p(j + 1) - T(2) * b;
      if (!rootWishart::is_finite(aij)) return false;
      A(i, j + 1) = aij;
      A(j + 1, i) = -aij;
    }
    Rcpp::checkUserInterrupt();
  }

  return true;
}

// log|Pf(A)| = 0.5 * log|det(A)|.
// double path: SVD for stability.
inline bool log_pfaffian_double(const Eigen::MatrixXd& A, double& logpf) {
  JacobiSVD<Eigen::MatrixXd> svd(A, ComputeThinU | ComputeThinV);
  const auto& s = svd.singularValues();
  double sum = 0.0;
  for (int i = 0; i < s.size(); ++i) {
    const double si = s(i);
    if (!(si > 0.0) || !std::isfinite(si)) {
      logpf = -std::numeric_limits<double>::infinity();
      return true; // det=0 -> pf=0
    }
    sum += std::log(si);
  }
  // det(A) absolute = prod singular values.
  logpf = 0.5 * sum;
  return std::isfinite(logpf);
}

// multiprecision path: compute determinant then log.
template <class T>
inline bool log_pfaffian_mp(const Eigen::Matrix<T, Dynamic, Dynamic>& A, T& logpf) {
  T det = A.fullPivLu().determinant();
  if (!rootWishart::is_finite(det)) return false;
  det = rootWishart::t_abs(det);
  if (det == T(0)) {
    logpf = -std::numeric_limits<double>::infinity();
    return true;
  }
  logpf = T(0.5) * rootWishart::t_log(det);
  return rootWishart::is_finite(logpf);
}

// ------------------------ runtime adaptive mpfr (mp_dyn) ------------------------
#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
using mp_dyn = boost::multiprecision::number<
  boost::multiprecision::mpfr_float_backend<0>,
  boost::multiprecision::et_off
>;

inline unsigned digits10_to_bits(int digits10) {
  // bits = ceil(digits10 * log2(10))
  const double bits = std::ceil(double(digits10) * 3.32192809488736234787);
  return static_cast<unsigned>(bits < 64.0 ? 64.0 : bits);
}

inline unsigned get_default_prec_bits() {
  return mp_dyn::default_precision();
}
inline void set_default_prec_bits(unsigned bits) {
  mp_dyn::default_precision(bits);
}

// Compute logcdf (tail=lower) or logsf (tail=upper) at current mp_dyn precision.
inline bool log_value_dyn(const double x, int n_min, int n_max, int tail_code,
                          mp_dyn& out) {
  const mp_dyn xx(x);
  Eigen::Matrix<mp_dyn, Dynamic, Dynamic> A;
  if (!build_A<mp_dyn>(xx, n_min, n_max, A)) return false;

  const mp_dyn logC = log_singleWishart_const<mp_dyn>(n_min, n_max);
  mp_dyn logpf;
  if (!log_pfaffian_mp<mp_dyn>(A, logpf)) return false;

  mp_dyn logcdf = logC + logpf;
  if (logcdf > mp_dyn(0)) logcdf = mp_dyn(0);

  if (tail_code == 0) {
    out = logcdf;
    return true;
  }

  out = log1mexp<mp_dyn>(logcdf);
  return rootWishart::is_finite(out) || out == -std::numeric_limits<double>::infinity();
}

// Adaptive on logSF for upper tail; on logCDF for lower tail.
inline bool log_value_adaptive(const double x, int n_min, int n_max, int tail_code,
                               int start_digits10, int max_digits10, double tol,
                               mp_dyn& best) {
  const unsigned old_bits = get_default_prec_bits();

  int d = std::max(50, start_digits10);
  mp_dyn prev;
  bool have_prev = false;

  for (; d <= max_digits10; ) {
    set_default_prec_bits(digits10_to_bits(d));
    mp_dyn cur;
    if (!log_value_dyn(x, n_min, n_max, tail_code, cur)) {
      // try higher precision
      d = int(std::ceil(double(d) * 1.7)) + 10;
      continue;
    }

    if (!have_prev) {
      prev = cur;
      have_prev = true;
    } else {
      mp_dyn diff = rootWishart::t_abs(cur - prev);
      if (rootWishart::to_double(diff) <= tol) {
        best = cur;
        set_default_prec_bits(old_bits);
        return true;
      }
      prev = cur;
    }

    // If upper tail and cur is -Inf, we still might need more digits to resolve.
    if (tail_code == 1 && cur == -std::numeric_limits<double>::infinity()) {
      d = int(std::ceil(double(d) * 1.7)) + 10;
      continue;
    }

    // Otherwise increase modestly or stop if already stable.
    d = int(std::ceil(double(d) * 1.4)) + 10;
  }

  // If we never converged, return last computed (best-effort)
  best = prev;
  set_default_prec_bits(old_bits);
  // If tail upper unresolved (-Inf), treat as failure at max digits.
  if (tail_code == 1 && best == -std::numeric_limits<double>::infinity()) return false;
  return true;
}
#endif

// ------------------------ exported APIs ------------------------

// [[Rcpp::export]]
Rcpp::NumericVector singleWishart_raw_log_experimental(Rcpp::NumericVector x,
                                                       int n_min, int n_max,
                                                       bool mp,
                                                       int tail_code,
                                                       bool adaptive,
                                                       int start_digits10,
                                                       int max_digits10,
                                                       double tol) {
  const int n = x.size();
  NumericVector out(n);

  // tail_code: 0=lower(logCDF), 1=upper(logSF)
  if (tail_code != 0 && tail_code != 1) stop("tail_code must be 0 (lower) or 1 (upper)");

  if (!mp) {
    // double path: compute logcdf via logC + logpf (SVD)
    const double logC = rootWishart::to_double(log_singleWishart_const<double>(n_min, n_max));
    for (int i = 0; i < n; ++i) {
      const double xx = x[i];
      if (!std::isfinite(xx) || xx < 0) {
        out[i] = NA_REAL;
        continue;
      }
      Eigen::MatrixXd A;
      if (!build_A<double>(xx, n_min, n_max, A)) {
        out[i] = NA_REAL;
        continue;
      }
      double logpf;
      if (!log_pfaffian_double(A, logpf)) {
        out[i] = NA_REAL;
        continue;
      }
      double logcdf = logC + logpf;
      if (logcdf > 0.0) logcdf = 0.0;
      if (tail_code == 0) {
        out[i] = logcdf;
      } else {
        out[i] = rootWishart::to_double(log1mexp<double>(logcdf));
      }
      Rcpp::checkUserInterrupt();
    }
    return out;
  }

  // multiprecision fixed or adaptive
#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
  for (int i = 0; i < n; ++i) {
    const double xx = x[i];
    if (!std::isfinite(xx) || xx < 0) {
      out[i] = NA_REAL;
      continue;
    }

    if (adaptive) {
      mp_dyn best;
      const bool ok = log_value_adaptive(xx, n_min, n_max, tail_code,
                                         start_digits10, max_digits10, tol, best);
      if (!ok) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
      } else {
        out[i] = rootWishart::to_double(best);
      }
    } else {
      // fixed mp_float
      Eigen::Matrix<mp_float, Dynamic, Dynamic> A;
      if (!build_A<mp_float>(mp_float(xx), n_min, n_max, A)) {
        out[i] = NA_REAL;
        continue;
      }
      const mp_float logC = log_singleWishart_const<mp_float>(n_min, n_max);
      mp_float logpf;
      if (!log_pfaffian_mp<mp_float>(A, logpf)) {
        out[i] = NA_REAL;
        continue;
      }
      mp_float logcdf = logC + logpf;
      if (logcdf > mp_float(0)) logcdf = mp_float(0);
      if (tail_code == 0) {
        out[i] = rootWishart::to_double(logcdf);
      } else {
        mp_float logsf = log1mexp<mp_float>(logcdf);
        out[i] = rootWishart::to_double(logsf);
      }
    }

    Rcpp::checkUserInterrupt();
  }
  return out;
#else
  // MPFR not available; fall back to double.
  return singleWishart_raw_log_experimental(x, n_min, n_max, false, tail_code,
                                            false, start_digits10, max_digits10, tol);
#endif
}

// [[Rcpp::export]]
Rcpp::NumericVector singleWishart_raw_experimental2(Rcpp::NumericVector x,
                                                    int n_min, int n_max,
                                                    bool mp,
                                                    bool adaptive,
                                                    int start_digits10,
                                                    int max_digits10,
                                                    double tol) {
  // Return CDF on [0,1] by exponentiating logCDF; unresolved tail -> NaN.
  NumericVector logcdf = singleWishart_raw_log_experimental(x, n_min, n_max, mp,
                                                            0, adaptive,
                                                            start_digits10, max_digits10, tol);
  const int n = logcdf.size();
  NumericVector out(n);
  for (int i = 0; i < n; ++i) {
    const double lc = logcdf[i];
    if (Rcpp::NumericVector::is_na(lc)) {
      out[i] = NA_REAL;
      continue;
    }
    if (std::isnan(lc)) {
      out[i] = std::numeric_limits<double>::quiet_NaN();
      continue;
    }
    double v = std::exp(std::min(0.0, lc));
    if (v < 0.0) v = 0.0;
    if (v > 1.0) v = 1.0;
    out[i] = v;
  }
  return out;
}
