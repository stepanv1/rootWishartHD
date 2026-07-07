#ifndef ROOTWISHART_PORTABLE_H
#define ROOTWISHART_PORTABLE_H

// -----------------------------------------------------------------------------
// Portability / reproducibility knobs
// Keep these defines consistent across ALL translation units (set them in Makevars
// and include this header before any Eigen / Boost headers).
// -----------------------------------------------------------------------------

#ifndef EIGEN_MPL2_ONLY
#define EIGEN_MPL2_ONLY
#endif
#ifndef EIGEN_DONT_VECTORIZE
#define EIGEN_DONT_VECTORIZE
#endif
#ifndef EIGEN_DISABLE_UNALIGNED_ARRAY_ASSERT
#define EIGEN_DISABLE_UNALIGNED_ARRAY_ASSERT
#endif
#ifndef EIGEN_DONT_ALIGN_STATICALLY
#define EIGEN_DONT_ALIGN_STATICALLY
#endif
#ifndef EIGEN_MAX_ALIGN_BYTES
#define EIGEN_MAX_ALIGN_BYTES 0
#endif
#ifndef EIGEN_MAX_STATIC_ALIGN_BYTES
#define EIGEN_MAX_STATIC_ALIGN_BYTES 0
#endif

#ifndef BOOST_MATH_DISABLE_FLOAT128
#define BOOST_MATH_DISABLE_FLOAT128 1
#endif
#ifndef BOOST_CSTDFLOAT_NO_FLOAT128
#define BOOST_CSTDFLOAT_NO_FLOAT128 1
#endif
#ifndef BOOST_CSTDFLOAT_NO_LIBQUADMATH_SUPPORT
#define BOOST_CSTDFLOAT_NO_LIBQUADMATH_SUPPORT 1
#endif

// On macOS this reduces "mystery behavior" from long-double libm entry points.
#if defined(__APPLE__)
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
#define BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS 1
#endif
#endif

#include <cmath>
#include <limits>

#include <boost/multiprecision/number.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

// Use MPFR when DW_USE_MPFR=1; otherwise use Boost cpp_dec_float from BH
#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
#include <boost/multiprecision/mpfr.hpp>
#endif

#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/gamma.hpp>

#ifndef DW_MP_DIGITS
#define DW_MP_DIGITS 200
#endif

namespace rootWishart {

#if defined(DW_USE_MPFR) && (DW_USE_MPFR == 1)
using mp_float = boost::multiprecision::number<
  boost::multiprecision::mpfr_float_backend<DW_MP_DIGITS>,
  boost::multiprecision::et_off
>;
#else
// CRAN-safe default: header-only multiprecision from BH
using mp_float = boost::multiprecision::number<
  boost::multiprecision::cpp_dec_float<DW_MP_DIGITS>,
  boost::multiprecision::et_off
>;
#endif

// BH-safe conversion helper:
//  * avoids boost::multiprecision::number_cast (missing in some BH versions)
//  * pass-by-value allows convert_to() on expression templates too
template <typename T>
inline double to_double(T x) {
  // boost::multiprecision::number::convert_to is a dependent template
  // (clang requires the 'template' keyword here).
  return x.template convert_to<double>();
}
inline double to_double(double x) { return x; }
inline double to_double(long double x) { return static_cast<double>(x); }

// Finite checks (boost::math handles multiprecision types)
template <typename T>
inline bool is_finite(T x) {
  using boost::math::isfinite;
  return isfinite(x);
}
inline bool is_finite(double x) { return std::isfinite(x); }
inline bool is_finite(long double x) { return std::isfinite(x); }

// Back-compat shim: some experimental code used t_isfinite.
template <typename T>
inline bool t_isfinite(T x) { return is_finite(x); }
inline bool t_isfinite(double x) { return std::isfinite(x); }
inline bool t_isfinite(long double x) { return std::isfinite(x); }

// ADL-friendly abs/log/exp wrappers for multiprecision + builtins
template <typename T>
inline T t_abs(const T& x) {
  using std::abs;
  return abs(x);
}
template <typename T>
inline T t_log(const T& x) {
  using std::log;
  return log(x);
}
template <typename T>
inline T t_exp(const T& x) {
  using std::exp;
  return exp(x);
}

} // namespace rootWishart

#endif // ROOTWISHART_PORTABLE_H
