#ifndef MKP_HET_BINS_H
#define MKP_HET_BINS_H

// Equal-probability discretisation of Beta(alpha, (k - 1) alpha), the
// marginal of one state's frequency under qHeterogeneity's symmetric
// Dirichlet. One copy, shared by every likelihood path (#497).

#include <Rcpp.h>
#include <algorithm>
#include <cmath>

namespace mkp {

// Largest nBetaCat: callers keep the bins in fixed double[16] buffers.
constexpr int kMaxBetaCat = 16;

// Quantile of Beta(a, b). At small a, the lower quantiles lie below DBL_MIN,
// where R::qbeta warns and returns a point whose CDF is off by up to 0.7
// (#497). Below 1e-200 the tail I_x(a, b) = x^a / (a B(a, b)) (1 + O(b x))
// is exact to rounding, so invert it there; the upper tail likewise.
inline double beta_quantile(double p, double a, double b) {
  if (p <= 0.0) return 0.0;
  if (p >= 1.0) return 1.0;
  constexpr double kLogTiny = -460.5170185988091;  // log(1e-200)
  const double logAB = R::lbeta(a, b);
  const double logLo = (std::log(p) + std::log(a) + logAB) / a;
  if (logLo < kLogTiny) return std::exp(logLo);
  const double logHi = (std::log1p(-p) + std::log(b) + logAB) / b;
  if (logHi < kLogTiny) return 1.0 - std::exp(logHi);
  return R::qbeta(p, a, b, 1, 0);
}

// bins[i] = E[X | X in the i-th of nBins equal-probability intervals],
// X ~ Beta(alpha, (k - 1) alpha). bins must hold nBins doubles.
inline void het_beta_bins(double alpha, double k, int nBins, double* bins) {
  const double a = alpha;
  const double b = (k - 1.0) * alpha;
  for (int i = 0; i < nBins; ++i) {
    const double lo = beta_quantile((double)i / nBins, a, b);
    const double hi = beta_quantile((double)(i + 1) / nBins, a, b);
    // Degenerate bin at extreme alpha: its midpoint stands in.
    if (hi - lo < 1e-15) {
      bins[i] = 0.5 * (lo + hi);
      continue;
    }
    const double pLo = R::pbeta(lo, a + 1.0, b, 1, 0);
    const double pHi = R::pbeta(hi, a + 1.0, b, 1, 0);
    const double denom = R::pbeta(hi, a, b, 1, 0) - R::pbeta(lo, a, b, 1, 0);
    // A mean can round above 1, whose rate would overflow.
    bins[i] = denom < 1e-300
      ? 0.5 * (lo + hi)
      : std::min(1.0, (a / (a + b)) * (pHi - pLo) / denom);
  }
}

}  // namespace mkp

#endif  // MKP_HET_BINS_H
