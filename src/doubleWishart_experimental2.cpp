#include "rootwishart_portable.h"

#include <RcppEigen.h>
// [[Rcpp::depends(BH, RcppEigen)]]

#include <boost/math/special_functions/beta.hpp>    // beta(a,b), ibeta(a,b,x)
#include <boost/math/special_functions/gamma.hpp>   // lgamma
#include <boost/math/special_functions/expm1.hpp>   // expm1
#include <boost/math/special_functions/log1p.hpp>   // log1p
#include <boost/math/policies/policy.hpp>
#include <boost/math/constants/constants.hpp>

#include <Eigen/LU>
#include <Eigen/SVD>
#include <Eigen/Eigenvalues> // RealSchur

#include <limits>
#include <cmath>
#include <vector>
#include <algorithm>
#include <type_traits>

// -----------------------------------------------------------------------------
// Experimental backends (v2) for doubleWishart
//
// Implements requested "precision-first" options:
//   A) Return log-CDF / log-survival to avoid double saturation.
//   B) Closed forms when n=0 (incomplete beta with b=1 or b=2).
//   C) Alternative (non-recursive) construction for the b(j) sequence.
//   D) Iterative symmetric row/col equilibration before Pfaffian evaluation.
//   E) Adaptive MPFR precision (runtime) using mpfr_float_backend<0>.
//   F) Robust Pfaffian strategies (gauss elimination, SVD, Schur, LU) via
//      doubleWishart_robustPfaffians.
//   G) ARB/ball arithmetic hook (compile-time optional; stub if unavailable).
//
// IMPORTANT:
//   - Does NOT modify the existing API / symbols.
//   - Adds new exported symbols:
//       * doubleWishart_raw_experimental2
//       * doubleWishart_raw_log_experimental
//       * doubleWishart_raw_robustPfaffians
// -----------------------------------------------------------------------------

namespace {

// ---------------------- numeric helpers ----------------------

inline double rw_lgamma(double z) { return std::lgamma(z); }
inline long double rw_lgamma(long double z) { return std::lgamma(z); }
inline rootWishart::mp_float rw_lgamma(const rootWishart::mp_float& z) {
  using boost::math::policies::policy;
  return boost::math::lgamma(z, policy<>());
}
template <class T>
inline T rw_lgamma(const T& z) {
  return boost::math::lgamma(z);
}

template <class T>
inline T t_abs(const T& x) { return rootWishart::t_abs(x); }
template <class T>
inline T t_log(const T& x) { return rootWishart::t_log(x); }
template <class T>
inline T t_exp(const T& x) { return rootWishart::t_exp(x); }
template <class T>
inline T t_sqrt(const T& x) {
  using std::sqrt;
  return sqrt(x);
}

template <class T>
inline T tiny_eps() {
  return std::numeric_limits<T>::min();
}

template <class T>
inline T clamp01(const T& x) {
  const T eps = T(std::numeric_limits<double>::epsilon());
  const T lo  = eps;
  const T hi  = T(1) - eps;
  return x < lo ? lo : (x > hi ? hi : x);
}

// exp(a*log(x)) helper (works for multiprecision too)
template <class T>
inline T pow_xa(const T& x, const T& a) {
  // x in (0,1), a>0
  return t_exp(a * t_log(x));
}

// Numerically stable log(1-exp(logp)) for logp<=0
template <class T>
inline T log1mexp(const T& logp) {
  // For logp close to 0, use log(-expm1(logp))
  // For logp far from 0, use log1p(-exp(logp))
  const T cutoff = t_log(T(0.5));
  if (logp < cutoff) {
    return boost::math::log1p(-t_exp(logp));
  }
  // expm1(logp) is negative here
  return t_log(-boost::math::expm1(logp));
}

// ------------------- (Optional) ARB hook -------------------
// We only add a *hook* so users can wire ARB in their own builds.
// If ROOTWISHART_USE_ARB is not defined, requesting ARB will error.

inline void require_arb_if_requested(bool use_arb) {
  if (!use_arb) return;
#if !defined(ROOTWISHART_USE_ARB)
  Rcpp::stop("ARB backend requested (use_arb=TRUE) but rootWishart was not compiled with ROOTWISHART_USE_ARB.");
#endif
}

// ------------------- incomplete beta -------------------

// Unregularized incomplete beta: B_x(a,b) = I_x(a,b)*Beta(a,b)
// Includes:
//   - closed forms for b=1 and b=2 (covers n=0 case: b=n+1=1 and 2n+2=2)
//   - complement switch for x>0.5 to reduce loss near x~1
template <class T>
inline T beta_unreg_stable(const T& a, const T& b, const T& x_raw) {
  using boost::math::beta;
  using boost::math::ibeta;

  const T x = clamp01(x_raw);

  // Closed forms for integer b (critical when n==0)
  if (b == T(1)) {
    // B_x(a,1) = x^a / a
    return pow_xa(x, a) / a;
  }
  if (b == T(2)) {
    // B_x(a,2) = x^a/a - x^{a+1}/(a+1)
    // Stable form: x^a * ((a+1) - a*x) / (a*(a+1))
    const T xa = pow_xa(x, a);
    return xa * ((a + T(1)) - a * x) / (a * (a + T(1)));
  }

  const T B = beta(a, b);
  if (x <= T(0.5)) {
    return ibeta(a, b, x) * B;
  }
  // Complement identity: B_x(a,b) = B(a,b) - B_{1-x}(b,a)
  const T tail = ibeta(b, a, T(1) - x) * B;
  return B - tail;
}

// ------------------- Chiani normalizing constant (log space) -------------------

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

// ------------------- Matrix construction: A(x; s,m,n) -------------------

// Option C: direct/closed-form evaluation of the b(j) sequence.
//
// Original recurrence:
//   b(i) = 0.5 * tmp(i)^2
//   b(j+1) = ((m+j+1) b(j) - a_ij) / (m+j+n+2)
//
// Equivalent non-recursive form (still O(s^2) overall):
//   Let alpha_j = (m+j+1)/(m+j+n+2)
//       beta_j  = 1/(m+j+n+2)
//       P_j = Pi_{t=i}^j alpha_t
//       S_j = Sigma_{k=i}^j beta_k a_{i,k}/P_k
//   Then b(j+1) = (b(i) - S_j) * P_j.
//
template <class T>
Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>
build_A_matrix(const T& x_raw, int s, const T& m, const T& n,
               bool direct_b) {
  using Eigen::Dynamic;
  using Eigen::Matrix;

  const int d = s + (s % 2);
  Matrix<T, Dynamic, Dynamic> A(d, d);
  A.setZero();

  const T x = clamp01(x_raw);

  // tmp(i) = B_x(m + i + 1, n + 1)
  Matrix<T, Dynamic, 1> tmp(s);
  for (int i = 0; i < s; ++i) {
    tmp(i) = beta_unreg_stable(m + T(i) + T(1), n + T(1), x);
  }

  if (s != d) {
    for (int i = 0; i < s; ++i) {
      A(i, s) = tmp(i);
      A(s, i) = -A(i, s);
    }
  }

  if (s != 1) {
    // a_ij = B_x(2m + i + j + 2, 2n + 2) depends ONLY on (i+j). Precompute the
    // distinct values once (indexed by k = i+j, k in [0, 2s-4]) to avoid the
    // O(s^2) redundant high-precision incomplete-beta evaluations that dominate
    // the runtime. This is numerically identical to recomputing per (i,j).
    const int kmax = 2 * s - 4; // max value of i+j for i,j in [0, s-2]
    Matrix<T, Dynamic, 1> ab(kmax >= 0 ? (kmax + 1) : 0);
    for (int k = 0; k <= kmax; ++k) {
      ab(k) = beta_unreg_stable(T(2) * m + T(k) + T(2), T(2) * n + T(2), x);
      Rcpp::checkUserInterrupt();
    }

    if (!direct_b) {
      // Original recurrence (fast, but can be cancellation-prone)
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
    } else {
      // Direct-b mode (Option C)
      for (int i = 0; i < s; ++i) {
        const T b_i = T(0.5) * tmp(i) * tmp(i);

        T P = T(1);          // P_j
        T S = T(0);          // S_j
        T c = T(0);          // Kahan compensation (works for double; harmless for MP)

        for (int j = i; j < (s - 1); ++j) {
          const T denom = (m + T(j) + n + T(2));
          const T alpha = (m + T(j) + T(1)) / denom;
          P *= alpha; // P_j

          const T a_ij = ab(i + j);
          const T term = (a_ij / denom) / P; // beta_j * a_ij / P_j

          // Kahan-like compensated sum: S += term
          const T y = term - c;
          const T t = S + y;
          c = (t - S) - y;
          S = t;

          const T b_j1 = (b_i - S) * P; // b(j+1)
          A(i, j + 1) = tmp(i) * tmp(j + 1) - T(2) * b_j1;
          A(j + 1, i) = -A(i, j + 1);
        }
        Rcpp::checkUserInterrupt();
      }
    }
  }

  // enforce exact skew-symmetry and zeros on diagonal
  for (int i = 0; i < d; ++i) {
    A(i, i) = T(0);
    for (int j = i + 1; j < d; ++j) {
      A(j, i) = -A(i, j);
    }
  }

  return A;
}

// ------------------- Symmetric equilibration (Option D) -------------------

template <class T>
bool symmetric_scale_skew_once(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& A,
                               T& log_detD_add) {
  using Eigen::Dynamic;
  using Eigen::Matrix;

  const int d = A.rows();
  const T tiny = tiny_eps<T>();

  Matrix<T, Dynamic, 1> scale(d);
  log_detD_add = T(0);

  for (int i = 0; i < d; ++i) {
    T mx = T(0);
    for (int j = 0; j < d; ++j) {
      const T aij = t_abs(A(i, j));
      if (aij > mx) mx = aij;
    }
    if (mx <= tiny) return false;
    scale(i) = t_sqrt(mx);
    log_detD_add += t_log(scale(i));
  }

  for (int i = 0; i < d; ++i) {
    for (int j = i + 1; j < d; ++j) {
      A(i, j) = A(i, j) / (scale(i) * scale(j));
      A(j, i) = -A(i, j);
    }
    A(i, i) = T(0);
  }

  return true;
}

template <class T>
bool symmetric_scale_skew_iter(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& A,
                               T& log_detD, int iters) {
  log_detD = T(0);
  iters = std::max(1, iters);
  for (int k = 0; k < iters; ++k) {
    T add;
    if (!symmetric_scale_skew_once<T>(A, add)) return false;
    log_detD += add;
  }
  return true;
}

// ------------------- Pfaffian algorithms -------------------

template <class T>
inline void swap_index(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& A, int i, int j) {
  if (i == j) return;
  A.row(i).swap(A.row(j));
  A.col(i).swap(A.col(j));
}

// Pfaffian elimination with complete pivoting
template <class T>
bool log_pfaffian_gauss(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> A, T& logpf_out) {
  const int n = A.rows();
  if (n % 2 != 0) return false;
  const T tiny = tiny_eps<T>();
  T logpf = T(0);

  for (int k = 0; k < n - 1; k += 2) {
    int p = -1, q = -1;
    T best = T(0);
    for (int i = k; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        const T aij = t_abs(A(i, j));
        if (aij > best) {
          best = aij;
          p = i;
          q = j;
        }
      }
    }
    if (p < 0 || q < 0 || best <= tiny) return false;

    if (p != k) {
      swap_index(A, k, p);
      if (q == k) q = p;
    }
    if (q != k + 1) {
      swap_index(A, k + 1, q);
    }

    const T a = A(k, k + 1);
    const T aa = t_abs(a);
    if (aa <= tiny) return false;
    logpf += t_log(aa);

    for (int i = k + 2; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        const T upd = (A(k, i) * A(k + 1, j) - A(k, j) * A(k + 1, i)) / a;
        A(i, j) = A(i, j) - upd;
        A(j, i) = -A(i, j);
      }
    }

    Rcpp::checkUserInterrupt();
  }

  logpf_out = logpf;
  return true;
}

// Double-only: log|Pf(A)| via SVD (0.5 log|det(A)|)
inline bool log_pfaffian_svd(Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A,
                             double& logpf_out) {
  const int n = A.rows();
  if (n % 2 != 0) return false;
  const double tiny = std::numeric_limits<double>::min();

  Eigen::JacobiSVD< Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> >
    svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);
  const auto svals = svd.singularValues();

  double logabsdet = 0.0;
  for (int i = 0; i < svals.size(); ++i) {
    const double sv = svals(i);
    if (!(sv > tiny) || !std::isfinite(sv)) return false;
    logabsdet += std::log(sv);
  }
  logpf_out = 0.5 * logabsdet;
  return std::isfinite(logpf_out);
}

// Double-only: log|Pf(A)| via RealSchur (0.5 log|det(A)|)
inline bool log_pfaffian_schur(Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A,
                               double& logpf_out) {
  const int n = A.rows();
  if (n % 2 != 0) return false;
  const double tiny = std::numeric_limits<double>::min();

  Eigen::RealSchur< Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> > schur;
  schur.compute(A, /* computeU = */ false);
  const auto Tm = schur.matrixT();

  double logabsdet = 0.0;
  for (int i = 0; i < n; ) {
    if (i + 1 < n && std::abs(Tm(i + 1, i)) > 10 * std::numeric_limits<double>::epsilon()) {
      // 2x2 block
      const double a = Tm(i, i);
      const double b = Tm(i, i + 1);
      const double c = Tm(i + 1, i);
      const double d = Tm(i + 1, i + 1);
      const double det2 = a * d - b * c;
      const double ad = std::abs(det2);
      if (!(ad > tiny) || !std::isfinite(ad)) return false;
      logabsdet += std::log(ad);
      i += 2;
    } else {
      const double ad = std::abs(Tm(i, i));
      if (!(ad > tiny) || !std::isfinite(ad)) return false;
      logabsdet += std::log(ad);
      i += 1;
    }
  }

  logpf_out = 0.5 * logabsdet;
  return std::isfinite(logpf_out);
}

// Generic LU logdet (as a fallback / diagnostic)
template <class T>
bool log_pfaffian_lu(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> A, T& logpf_out) {
  using Eigen::Dynamic;
  using Eigen::Matrix;

  const int n = A.rows();
  if (n % 2 != 0) return false;
  const T tiny = tiny_eps<T>();

  Eigen::FullPivLU< Matrix<T, Dynamic, Dynamic> > lu(A);
  auto LU = lu.matrixLU();
  auto U  = LU.template triangularView<Eigen::Upper>();

  T logabsdet = T(0);
  for (int i = 0; i < n; ++i) {
    const T diag = U(i, i);
    const T ad   = t_abs(diag);
    if (!(ad > tiny)) return false;
    logabsdet += t_log(ad);
  }
  logpf_out = T(0.5) * logabsdet;
  return rootWishart::t_isfinite(logpf_out);
}

enum class PfMethod : int {
  Auto  = 0,
  Gauss = 1,
  SVD   = 2,
  Schur = 3,
  LU    = 4
};

// Compute log|Pf(A(x))| with scaling + chosen pfaffian backend.
template <class T>
bool log_pfaffian_scaled(const T& x, int s, const T& m, const T& n,
                         bool direct_b, int scale_iter,
                         PfMethod method,
                         T& logpf_out) {
  auto A = build_A_matrix<T>(x, s, m, n, direct_b);
  T log_detD;
  if (!symmetric_scale_skew_iter<T>(A, log_detD, scale_iter)) return false;

  T logpf_scaled;
  bool ok = false;

  // Note: for non-double T, only Gauss and LU are available.
  if constexpr (std::is_same<T, double>::value) {
    double v = 0.0;
    switch (method) {
      case PfMethod::SVD:
        ok = log_pfaffian_svd(A, v);
        break;
      case PfMethod::Schur:
        ok = log_pfaffian_schur(A, v);
        break;
      case PfMethod::LU:
        ok = log_pfaffian_lu<double>(A, v);
        break;
      case PfMethod::Gauss:
        ok = log_pfaffian_gauss<double>(A, v);
        break;
      case PfMethod::Auto:
      default: {
        // Robust "auto": try multiple, take median of successful values.
        std::vector<double> vals;
        double tmp;
        if (log_pfaffian_svd(A, tmp))   vals.push_back(tmp);
        if (log_pfaffian_schur(A, tmp)) vals.push_back(tmp);
        if (log_pfaffian_gauss(A, tmp)) vals.push_back(tmp);
        if (log_pfaffian_lu(A, tmp))    vals.push_back(tmp);
        if (vals.empty()) { ok = false; break; }
        std::sort(vals.begin(), vals.end());
        v = vals[vals.size() / 2];
        ok = std::isfinite(v);
        break;
      }
    }
    logpf_scaled = T(v);
  } else {
    switch (method) {
      case PfMethod::LU:
        ok = log_pfaffian_lu<T>(A, logpf_scaled);
        break;
      case PfMethod::Gauss:
        ok = log_pfaffian_gauss<T>(A, logpf_scaled);
        break;
      case PfMethod::Auto:
      default: {
        // MPFR/MP path: "Auto" should not commit to a single Pfaffian backend.
        // In some regimes (notably when F(x) ~ 1), one method can produce a tiny
        // positive overshoot in logCDF which collapses the upper tail.
        //
        // We therefore try both Gauss elimination and LU(det) and take a
        // conservative choice to avoid CDF > 1 artifacts.
        T lg = T(0), ll = T(0);
        const bool okg = log_pfaffian_gauss<T>(A, lg);
        const bool okl = log_pfaffian_lu<T>(A, ll);

        if (!okg && !okl) {
          ok = false;
          break;
        }
        if (okg && okl) {
          // Conservative: choose the smaller log|Pf| (more negative logCDF).
          logpf_scaled = (lg < ll) ? lg : ll;
        } else {
          logpf_scaled = okg ? lg : ll;
        }
        ok = true;
        break;
      }
    }
  }

  if (!ok) return false;
  logpf_out = logpf_scaled + log_detD;
  return true;
}

// ------------------- One-shot logCDF evaluator -------------------

template <class T>
bool logcdf_one(const T& x, int s, const T& m, const T& n,
                const T& logC,
                bool direct_b, int scale_iter, PfMethod method,
                T& logcdf_out) {
  T logpf;
  if (!log_pfaffian_scaled<T>(x, s, m, n, direct_b, scale_iter, method, logpf)) {
    return false;
  }
  logcdf_out = logC + logpf;
  return rootWishart::t_isfinite(logcdf_out);
}

// ------------------- Adaptive precision (Option E) -------------------

#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
using mp_dyn = boost::multiprecision::number<
  boost::multiprecision::mpfr_float_backend<0>,
  boost::multiprecision::et_off
>;

// Safe getter/setter for default precision (in bits) for mp_dyn.
inline unsigned mp_default_prec_bits() {
  return mp_dyn::default_precision();
}
inline void mp_set_default_prec_bits(unsigned bits) {
  mp_dyn::default_precision(bits);
}

// Convert decimal digits to bits conservatively: bits ~= digits * log2(10) + margin
inline unsigned digits10_to_bits(unsigned digits10) {
  const double bits = 3.3219280948873626 * static_cast<double>(digits10) + 64.0;
  return static_cast<unsigned>(std::ceil(bits));
}

// Evaluate logcdf with runtime precision. Returns false if it can't evaluate.
inline bool logcdf_one_dynamic(double x, int s, double m, double n,
                               bool direct_b, int scale_iter, PfMethod method,
                               unsigned digits10,
                               mp_dyn& logcdf_out) {
  const unsigned old_bits = mp_default_prec_bits();
  mp_set_default_prec_bits(digits10_to_bits(digits10));
  try {
    const mp_dyn mm(m), nn(n);
    const mp_dyn logC = log_doubleWishart_const<mp_dyn>(s, mm, nn);
    mp_dyn lcdf;
    const bool ok = logcdf_one<mp_dyn>(mp_dyn(x), s, mm, nn, logC,
                                       direct_b, scale_iter, method, lcdf);
    logcdf_out = lcdf;
    mp_set_default_prec_bits(old_bits);
    return ok;
  } catch (...) {
    mp_set_default_prec_bits(old_bits);
    return false;
  }
}

// Evaluate logSF with runtime precision (tail-aware). Returns false if it can't evaluate.
inline bool logsf_one_dynamic(double x, int s, double m, double n,
                              bool direct_b, int scale_iter, PfMethod method,
                              unsigned digits10,
                              mp_dyn& logsf_out) {
  mp_dyn lcdf;
  if (!logcdf_one_dynamic(x, s, m, n, direct_b, scale_iter, method, digits10, lcdf)) {
    return false;
  }

  // Fix A: MPFR + upper-tail robustness for pf_method=AUTO.
  //
  // In hard regimes, complete-pivot Gauss Pfaffian elimination can yield a tiny
  // positive overshoot of logCDF (i.e. CDF > 1).  If that happens, clamping to
  // 0 forces logSF = log(1-exp(0)) = -Inf even when the true upper tail is
  // still resolvable.  When AUTO overshoots, we retry with a more stable
  // configuration and keep the best value (closest to 0 but <= 0).
  if (method == PfMethod::Auto && lcdf > mp_dyn(0)) {
    mp_dyn best_neg;
    bool have_neg = false;

    auto consider = [&](const mp_dyn& v) {
      if (!rootWishart::t_isfinite(v)) return;
      if (v <= mp_dyn(0)) {
        if (!have_neg || v > best_neg) {
          best_neg = v;
          have_neg = true;
        }
      }
    };

    // 1) LU Pfaffian with the user-requested direct_b.
    {
      mp_dyn v;
      if (logcdf_one_dynamic(x, s, m, n, direct_b, scale_iter, PfMethod::LU, digits10, v)) {
        consider(v);
      }
    }

    // 2) If still no usable candidate, flip direct_b and try Gauss + LU.
    //    (Some (s,m,n) regimes are more stable with direct_b=FALSE.)
    if (!have_neg) {
      mp_dyn v;
      if (logcdf_one_dynamic(x, s, m, n, !direct_b, scale_iter, PfMethod::Gauss, digits10, v)) {
        consider(v);
      }
      if (logcdf_one_dynamic(x, s, m, n, !direct_b, scale_iter, PfMethod::LU, digits10, v)) {
        consider(v);
      }
    }

    if (have_neg) {
      lcdf = best_neg;
    }
  }
  // Guard against tiny positive overshoots of logcdf
  if (lcdf > mp_dyn(0)) lcdf = mp_dyn(0);
  logsf_out = log1mexp<mp_dyn>(lcdf);

  // Accept -Inf as a legitimate value (SF underflowed to 0).
  // Reject NaN or +Inf.
  if (!rootWishart::t_isfinite(logsf_out)) {
    if (logsf_out != logsf_out) return false; // NaN
    return (logsf_out < mp_dyn(0));           // -Inf ok, +Inf not ok
  }
  return true;
}

// Adaptive driver: increase digits until |Deltalogcdf| < tol.
inline bool logcdf_one_adaptive(double x, int s, double m, double n,
                                bool direct_b, int scale_iter, PfMethod method,
                                unsigned start_digits10,
                                unsigned max_digits10,
                                double tol,
                                mp_dyn& best) {
  unsigned d = std::max(50u, start_digits10);
  mp_dyn prev;
  bool have_prev = false;

  while (d <= max_digits10) {
    mp_dyn cur;
    if (!logcdf_one_dynamic(x, s, m, n, direct_b, scale_iter, method, d, cur)) {
      // If failed, increase precision and try again.
      d = std::max(d + 50u, static_cast<unsigned>(std::ceil(d * 1.5)));
      continue;
    }

    if (have_prev) {
      const mp_dyn diff = t_abs(cur - prev);
      const double dd = rootWishart::to_double(diff);
      if (std::isfinite(dd) && dd < tol) {
        best = cur;
        return true;
      }
    }

    prev = cur;
    have_prev = true;
    best = cur;
    d = std::max(d + 50u, static_cast<unsigned>(std::ceil(d * 1.6)));
    Rcpp::checkUserInterrupt();
  }

  return have_prev;
}

// Adaptive driver for the upper tail: increase digits until |DeltalogSF| < tol.
// This is crucial when F(x) ~ 1, because logCDF hits ~0 long before SF is resolvable.
inline bool logsf_one_adaptive(double x, int s, double m, double n,
                               bool direct_b, int scale_iter, PfMethod method,
                               unsigned start_digits10,
                               unsigned max_digits10,
                               double tol,
                               mp_dyn& bestsf) {
  unsigned d = std::max(50u, start_digits10);
  mp_dyn prev;
  bool have_prev = false;

  while (d <= max_digits10) {
    mp_dyn cur;
    if (!logsf_one_dynamic(x, s, m, n, direct_b, scale_iter, method, d, cur)) {
      d = std::max(d + 50u, static_cast<unsigned>(std::ceil(d * 1.5)));
      continue;
    }

    if (have_prev) {
      const mp_dyn diff = t_abs(cur - prev);
      const double dd = rootWishart::to_double(diff);
      if (std::isfinite(dd) && dd < tol) {
        bestsf = cur;
        return true;
      }
    }

    prev = cur;
    have_prev = true;
    bestsf = cur;
    d = std::max(d + 50u, static_cast<unsigned>(std::ceil(d * 1.6)));
    Rcpp::checkUserInterrupt();
  }

  return have_prev;
}

#endif // DW_USE_MPFR

// ------------------- Public-facing evaluators -------------------

// Return logcdf (or logsf) as double.
inline double eval_log_value(double x, int s, double m, double n,
                             bool mp,
                             bool direct_b, int scale_iter,
                             PfMethod method,
                             bool adaptive, unsigned start_digits10,
                             unsigned max_digits10, double tol,
                             int tail /*0=logcdf, 1=logsf*/,
                             bool use_arb) {
  require_arb_if_requested(use_arb);

  if (!mp) {
    const double logC = log_doubleWishart_const<double>(s, m, n);
    double logcdf;
    if (!logcdf_one<double>(x, s, m, n, logC, direct_b, scale_iter, method, logcdf)) {
      return (tail == 0) ? -std::numeric_limits<double>::infinity()
                         : std::numeric_limits<double>::quiet_NaN();
    }
    if (tail == 0) return logcdf;
    // logsf
    if (logcdf > 0.0) logcdf = 0.0; // guard against tiny overshoots
    return rootWishart::to_double(log1mexp<double>(logcdf));
  }

  // MP path
  if (!adaptive) {
    const rootWishart::mp_float mm(m), nn(n);
    const rootWishart::mp_float logC = log_doubleWishart_const<rootWishart::mp_float>(s, mm, nn);
    rootWishart::mp_float logcdf;
    if (!logcdf_one<rootWishart::mp_float>(rootWishart::mp_float(x), s, mm, nn,
                                           logC, direct_b, scale_iter, method, logcdf)) {
      return (tail == 0) ? -std::numeric_limits<double>::infinity()
                         : std::numeric_limits<double>::quiet_NaN();
    }
    if (tail == 0) return rootWishart::to_double(logcdf);
    if (logcdf > rootWishart::mp_float(0)) logcdf = rootWishart::mp_float(0);
    return rootWishart::to_double(log1mexp<rootWishart::mp_float>(logcdf));
  }

#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
  if (tail == 0) {
    mp_dyn best;
    const bool ok = logcdf_one_adaptive(x, s, m, n, direct_b, scale_iter, method,
                                        start_digits10, max_digits10, tol, best);
    if (!ok) return -std::numeric_limits<double>::infinity();
    // enforce logcdf <= 0
    if (best > mp_dyn(0)) best = mp_dyn(0);
    return rootWishart::to_double(best);
  }
  // tail == 1: adapt on logSF directly
  mp_dyn bestsf;
  const bool ok = logsf_one_adaptive(x, s, m, n, direct_b, scale_iter, method,
                                     start_digits10, max_digits10, tol, bestsf);
  if (!ok) return std::numeric_limits<double>::quiet_NaN();
  return rootWishart::to_double(bestsf);
#else
  // Not MPFR build
  return Rcpp::stop("adaptive=TRUE requires MPFR build (DW_USE_MPFR=1)"), 0.0;
#endif
}

// Return CDF as double by exponentiating logcdf (will saturate to 0/1 in extreme tails).
inline double eval_cdf_value(double x, int s, double m, double n,
                             bool mp,
                             bool direct_b, int scale_iter,
                             PfMethod method,
                             bool adaptive, unsigned start_digits10,
                             unsigned max_digits10, double tol,
                             bool use_arb) {
  const double logcdf = eval_log_value(x, s, m, n, mp, direct_b, scale_iter, method,
                                       adaptive, start_digits10, max_digits10, tol,
                                       /*tail=*/0, use_arb);
  if (!std::isfinite(logcdf)) return 0.0;

  // exp(logcdf) in double may underflow; clamp for safety
  const double ll = std::min(0.0, std::max(-750.0, logcdf));
  const double cdf = std::exp(ll);
  if (!(cdf >= 0.0)) return 0.0;
  if (cdf > 1.0) return 1.0;
  return cdf;
}

} // anonymous namespace

// -----------------------------------------------------------------------------
// Exported symbols
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
Rcpp::NumericVector doubleWishart_raw_log_experimental(
    Rcpp::NumericVector x,
    int s,
    double m,
    double n,
    bool mp,
    int tail,                 // 0=logcdf, 1=logsf
    bool direct_b,
    int scale_iter,
    int pf_method,            // see PfMethod
    bool adaptive,
    int start_digits10,
    int max_digits10,
    double tol,
    bool use_arb) {

  const int N = x.size();
  Rcpp::NumericVector out(N);

  const PfMethod method = static_cast<PfMethod>(pf_method);
  const unsigned sd = static_cast<unsigned>(std::max(50, start_digits10));
  const unsigned md = static_cast<unsigned>(std::max(sd, static_cast<unsigned>(max_digits10)));

  for (int i = 0; i < N; ++i) {
    out[i] = eval_log_value(x[i], s, m, n, mp, direct_b, scale_iter, method,
                            adaptive, sd, md, tol, tail, use_arb);
    Rcpp::checkUserInterrupt();
  }

  // Monotonicity enforcement assuming x is sorted.
  if (tail == 0) {
    // logcdf is increasing and must satisfy logcdf <= 0
    double prev = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < N; ++i) {
      double v = out[i];
      if (std::isnan(v)) continue;
      if (v < prev) v = prev;
      if (v > 0.0) v = 0.0;
      out[i] = v;
      prev = v;
    }
  } else {
    // logsf is decreasing (more negative). Keep NaNs as explicit failures.
    int i0 = 0;
    while (i0 < N && std::isnan(out[i0])) ++i0;
    if (i0 < N) {
      double prev = out[i0];
      for (int i = i0 + 1; i < N; ++i) {
        double v = out[i];
        if (std::isnan(v)) continue;
        if (v > prev) v = prev;
        out[i] = v;
        prev = v;
      }
    }
  }

  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector doubleWishart_raw_experimental2(
    Rcpp::NumericVector x,
    int s,
    double m,
    double n,
    bool mp,
    bool direct_b,
    int scale_iter,
    int pf_method,
    bool adaptive,
    int start_digits10,
    int max_digits10,
    double tol,
    bool use_arb) {

  const int N = x.size();
  Rcpp::NumericVector out(N);

  const PfMethod method = static_cast<PfMethod>(pf_method);
  const unsigned sd = static_cast<unsigned>(std::max(50, start_digits10));
  const unsigned md = static_cast<unsigned>(std::max(sd, static_cast<unsigned>(max_digits10)));

  for (int i = 0; i < N; ++i) {
    out[i] = eval_cdf_value(x[i], s, m, n, mp, direct_b, scale_iter, method,
                            adaptive, sd, md, tol, use_arb);
    Rcpp::checkUserInterrupt();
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

// [[Rcpp::export]]
Rcpp::NumericVector doubleWishart_raw_robustPfaffians(
    Rcpp::NumericVector x,
    int s,
    double m,
    double n,
    bool mp,
    int tail,               // 0=logcdf, 1=logsf
    bool direct_b,
    int scale_iter,
    bool adaptive,
    int start_digits10,
    int max_digits10,
    double tol,
    bool use_arb) {

  // In this "robust" entry point we force pf_method=AUTO.
  const int pf_method = static_cast<int>(PfMethod::Auto);
  return doubleWishart_raw_log_experimental(
    x, s, m, n, mp, tail, direct_b, scale_iter, pf_method,
    adaptive, start_digits10, max_digits10, tol, use_arb
  );
}
