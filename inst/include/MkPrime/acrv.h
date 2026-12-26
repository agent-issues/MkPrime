#ifndef MKPRIME_ACRV_H
#define MKPRIME_ACRV_H

// Among-character rate variation: discrete lognormal rate categories.

#include <cmath>
#include <limits>

namespace MkPrime {

// Rates for nCat equiprobable categories of a lognormal with log-scale
// standard deviation sd and mean 1: out[i] is proportional to
// exp(-sd^2 / 2 + sd * z[i]), rescaled so the mean of out is exactly 1.
// z[i] are standard-normal quantiles, z[i] = qnorm((i + 0.5) / nCat) in
// MkPrime (precompute once; R's qnorm() or R::qnorm()). sd <= 0 gives 1s.
inline void lognormal_rates(double sd, int nCat, const double* z, double* out) {
  if (sd <= 0.0) {
    for (int i = 0; i < nCat; ++i) out[i] = 1.0;
    return;
  }
  double mu = -sd * sd / 2.0;
  double total = 0.0;
  for (int i = 0; i < nCat; ++i) {
    out[i] = std::exp(mu + sd * z[i]);
    total += out[i];
  }
  // From an sd of about 37, every term nears underflow: scale by the largest.
  // Negated because `total` is NaN once sd * z overflows.
  if (!(total >= std::numeric_limits<double>::min() /
          std::numeric_limits<double>::epsilon())) {
    double zMax = z[0];
    for (int i = 1; i < nCat; ++i) {
      if (z[i] > zMax) zMax = z[i];
    }
    total = 0.0;
    for (int i = 0; i < nCat; ++i) {
      out[i] = std::exp(sd * (z[i] - zMax));
      total += out[i];
    }
  }
  for (int i = 0; i < nCat; ++i) out[i] *= nCat / total;
}

}  // namespace MkPrime

#endif  // MKPRIME_ACRV_H
