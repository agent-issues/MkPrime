#ifndef MKP_PRIOR_MATH_H
#define MKP_PRIOR_MATH_H

#include <cmath>

namespace mkp {

// log(1 - exp(x)) for x <= 0 (Maechler 2012, "Accurately computing
// log(1 - exp(-|a|))"). Neither one-branch form is safe across the range the
// truncation normalisers reach: log1p(-exp(x)) underflows to -Inf as x -> 0-
// (tiny p), and log(-expm1(x)) rounds to exactly 0 once exp(x) < eps (x far
// below 0), losing the whole value. The -log(2) switch keeps both accurate.
// Mirrored by .Log1mExp() in R/MkPrimeModel.R.
inline double log1m_exp(double x) {
  constexpr double kLn2 = 0.6931471805599453;
  return (x > -kLn2) ? std::log(-std::expm1(x)) : std::log1p(-std::exp(x));
}

// log(sum_{k=2}^{K} c^k / k) for tiny c, where c^k underflows; factored as
// 2 log c + log(sum c^(k - 2) / k), whose terms fall by 1e100 each.
inline double logseries_log_norm_tiny(double c, int K) {
  double s = 0.0;
  double ck = 1.0;
  for (int k = 2; k <= K && k <= 60; ++k) {
    s += ck / k;
    ck *= c;
  }
  return 2.0 * std::log(c) + std::log(s);
}

// log of the logseries normaliser over k' >= 2:
//   sum_{k>=2} c^k / k = -log(1 - c) - c.
// Below c = 0.25 the difference cancels, so sum the series directly; its terms
// fall by at least 4x each, so 60 terms reach well below double precision.
// Mirrored by .LogseriesLogNorm() in R/MkPrimeModel.R.
inline double logseries_log_norm(double c) {
  if (c < 1e-100) return logseries_log_norm_tiny(c, 60);
  double s;
  if (c < 0.25) {
    s = 0.0;
    double ck = c;
    for (int k = 2; k <= 60; ++k) {
      ck *= c;
      s += ck / k;
    }
  } else {
    s = -std::log1p(-c) - c;
  }
  return std::log(s);
}

// log of the logseries normaliser over the capped support 2 <= k' <= K:
//   sum_{k=2}^{K} c^k / k.
// Terms are positive and K <= 256, so the direct sum is exact to rounding.
// Mirrored by .LogseriesLogNorm(c, K) in R/MkPrimeModel.R.
inline double logseries_log_norm_capped(double c, int K) {
  if (c < 1e-100) return logseries_log_norm_tiny(c, K);
  double s = 0.0;
  double ck = c;
  for (int k = 2; k <= K; ++k) {
    ck *= c;
    s += ck / k;
  }
  return std::log(s);
}

}  // namespace mkp

#endif  // MKP_PRIOR_MATH_H
