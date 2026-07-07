#include "rootwishart_portable.h"

#include <RcppEigen.h>
// [[Rcpp::depends(BH, RcppEigen)]]

#include <boost/math/special_functions/beta.hpp>    // beta(a,b), ibeta(a,b,x)
#include <boost/math/special_functions/gamma.hpp>   // lgamma
#include <boost/math/policies/policy.hpp>
#include <boost/math/constants/constants.hpp>

#include <Eigen/LU>

#include <limits>
#include <cmath>

namespace {

// ---------------------- numeric helpers ----------------------

// Robust lgamma wrapper for both double and MPFR (Boost's mpfr.hpp defines
// multiple 1-arg lgamma overloads in some versions, which can make an
// unqualified lgamma(arg) call ambiguous under clang/libc++).
inline double rw_lgamma(double z) { return std::lgamma(z); }
  inline long double rw_lgamma(long double z) { return std::lgamma(z); }
  inline rootWishart::mp_float rw_lgamma(const rootWishart::mp_float& z) {
    using boost::math::policies::policy;
    // For mpfr_float_backend, boost::multiprecision::lgamma only provides a
    // single-argument overload. The (sign/policy) overloads are in Boost.Math.
    // Use Boost.Math explicitly to avoid ambiguity with std::lgamma.
    return boost::math::lgamma(z, policy<>());
  }
  template <class T> inline T rw_lgamma(const T& z) { return boost::math::lgamma(z); }
  
  template <class T> inline T t_abs(const T& x) { return rootWishart::t_abs(x); }
  template <class T> inline T t_log(const T& x) { return rootWishart::t_log(x); }
  template <class T> inline T t_exp(const T& x) { return rootWishart::t_exp(x); }
  
  // "tiny" threshold used to treat LU pivots as zero.
  // Needs to be much smaller than machine eps for the type, but not underflow.
  template <class T> inline T tiny_eps();
  template <> inline double tiny_eps<double>() { return 1e-300; }
  template <> inline rootWishart::mp_float tiny_eps<rootWishart::mp_float>() {
    return rootWishart::mp_float("1e-200");
  }
  
  template <class T>
  inline T clamp01(const T& x) {
    const T lo = T(std::numeric_limits<double>::epsilon());
    const T hi = T(1) - lo;
    return x < lo ? lo : (x > hi ? hi : x);
  }
  
  // Unregularized incomplete beta: B_x(a,b) = I_x(a,b)*Beta(a,b)
  // We use ibeta * beta (available for both double and multiprecision).
  template <class T>
  inline T beta_unreg(const T& a, const T& b, const T& x) {
    using boost::math::ibeta;
    using boost::math::beta;
    return ibeta(a, b, x) * beta(a, b);
  }
  
  // ------------------------------------------------------------------
  // Normalizing constant in *log* space
  //   log C = 0.5*s*log(pi) + sum_{i=1}^s [
  //     lgamma(0.5*(i + 2m + 2n + s + 2))
  //     - lgamma(0.5*i)
  //     - lgamma(0.5*(i + 2m + 1))
  //     - lgamma(0.5*(i + 2n + 1))
  //   ]
  // ------------------------------------------------------------------
  template <class T>
  T log_doubleWishart_const(int s, const T& m, const T& n) {
    
    T acc = T(0);
    for (int i = 1; i <= s; ++i) {
      acc += rw_lgamma(T(0.5) * (T(i) + T(2) * m + T(2) * n + T(s) + T(2)))
      - rw_lgamma(T(0.5) * T(i))
      - rw_lgamma(T(0.5) * (T(i) + T(2) * m + T(1)))
      - rw_lgamma(T(0.5) * (T(i) + T(2) * n + T(1)));
      Rcpp::checkUserInterrupt();
    }
    
    using boost::math::constants::pi;
    return T(0.5) * T(s) * t_log(T(pi<T>())) + acc;
  }
  
  // ------------------------------------------------------------------
  // Build the skew-symmetric matrix A(x; s, m, n) and compute
  // log|Pf(A)| via log|det(A)| = 2*log|Pf(A)|.
  //
  // Returns false if A is (numerically) singular.
  // ------------------------------------------------------------------
  template <class T>
  bool log_pfaffian_elim(const T& x_raw, int s, const T& m, const T& n, T& logpf_out) {
    using Eigen::Dynamic;
    using Eigen::Matrix;
    
    const int d = s + (s % 2); // make even
    Matrix<T, Dynamic, Dynamic> A(d, d);
    A.setZero();
    
    const T x = clamp01(x_raw);
    
    // tmp(i) = B_x(m + i + 1, n + 1)
    Matrix<T, Dynamic, 1> tmp(s);
    for (int i = 0; i < s; ++i) {
      tmp(i) = beta_unreg(m + T(i) + T(1), n + T(1), x);
    }
    
    // If s is odd, append the extra row/col
    if (s != d) {
      for (int i = 0; i < s; ++i) {
        A(i, s) = tmp(i);
        A(s, i) = -A(i, s);
      }
    }
    
    if (s != 1) {
      // a_ij = B_x(2m + i + j + 2, 2n + 2) depends ONLY on (i+j); precompute the
      // distinct values once (k = i+j) to avoid O(s^2) redundant incomplete-beta
      // evaluations. Numerically identical to recomputing per (i,j).
      const int kmax = 2 * s - 4; // max i+j for i,j in [0, s-2]
      Matrix<T, Dynamic, 1> ab(kmax >= 0 ? (kmax + 1) : 0);
      for (int k = 0; k <= kmax; ++k) {
        ab(k) = beta_unreg(T(2) * m + T(k) + T(2), T(2) * n + T(2), x);
        Rcpp::checkUserInterrupt();
      }

      Matrix<T, Dynamic, 1> b(s);
      for (int i = 0; i < s; ++i) {
        b(i) = T(0.5) * tmp(i) * tmp(i);
        for (int j = i; j < (s - 1); ++j) {
          const T a_ij = ab(i + j);
          b(j + 1) = ((m + T(j) + T(1)) * b(j) - a_ij) / (m + T(j) + n + T(2));
          A(i, j + 1) = tmp(i) * tmp(j + 1) - T(2) * b(j + 1);
          A(j + 1, i) = -A(i, j + 1);
        }
        Rcpp::checkUserInterrupt();
      }
    }
    
    const T tiny = tiny_eps<T>();
    
    Eigen::FullPivLU< Matrix<T, Dynamic, Dynamic> > lu(A);
    auto LU = lu.matrixLU();
    auto U  = LU.template triangularView<Eigen::Upper>();
    
    T logabsdet = T(0);
    for (int i = 0; i < d; ++i) {
      const T diag = U(i, i);
      const T ad   = t_abs(diag);
      if (ad <= tiny) return false;
      logabsdet += t_log(ad);
    }
    
    logpf_out = T(0.5) * logabsdet;
    return true;
  }
  
  // ------------------------------------------------------------------
  // One CDF evaluation (templated)
  // ------------------------------------------------------------------
  template <class T>
  inline double doubleWishart_one_T(double x, int s, double m, double n) {
    const T mm(m), nn(n);
    
    const T logC = log_doubleWishart_const<T>(s, mm, nn);
    T logpf;
    const bool ok = log_pfaffian_elim<T>(T(x), s, mm, nn, logpf);
    
    if (!ok) return 0.0;
    
    const T logV = logC + logpf;
    const T V = t_exp(logV);
    
    // Clamp and convert
    const T Vc = clamp01(V);
    double out = rootWishart::to_double(Vc);
    if (!std::isfinite(out)) out = (out < 0.0 ? 0.0 : 1.0);
    if (out < 0.0) out = 0.0;
    if (out > 1.0) out = 1.0;
    return out;
  }
  
} // anonymous namespace

// [[Rcpp::export]]
Rcpp::NumericVector doubleWishart_raw(Rcpp::NumericVector x, int s,
                                      double m, double n, bool mp) {
  const int N = x.size();
  Rcpp::NumericVector out(N);
  
  if (mp) {
    for (int i = 0; i < N; ++i) {
      out[i] = doubleWishart_one_T<rootWishart::mp_float>(x[i], s, m, n);
      Rcpp::checkUserInterrupt();
    }
  } else {
    for (int i = 0; i < N; ++i) {
      out[i] = doubleWishart_one_T<double>(x[i], s, m, n);
      Rcpp::checkUserInterrupt();
    }
  }
  
  // Post-hoc monotonicity enforcement (only makes sense if x is sorted).
  double prev = 0.0;
  for (int i = 0; i < N; ++i) {
    double v = out[i];
    if (v < prev) v = prev;
    if (v > 1.0) v = 1.0;
    out[i] = v;
    prev = v;
  }
  
  return out;
}
