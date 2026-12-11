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

// A quantile x of Beta(a, b) with I_x(a, b) and I_x(a + 1, b), the
// probability and mean-weighted mass below it.
struct BetaCut {
  double x, cdf, cdfNext;
};

// At small a, the lower quantiles lie below DBL_MIN, where R::qbeta warns
// and returns a point whose CDF is off by up to 0.7. Below 1e-200 the tail
// I_x(a, b) = x^a / (a B(a, b)) (1 + O(b x)) is exact to rounding, so it is
// inverted there, and the CDF taken as p rather than from an x that may have
// underflowed to 0; the upper tail likewise, where
// 1 - I_x(a + 1, b) = (1 - p) (a + b) / a.
inline BetaCut beta_cut(double p, double a, double b) {
  if (p <= 0.0) return {0.0, 0.0, 0.0};
  if (p >= 1.0) return {1.0, 1.0, 1.0};
  constexpr double kLogTiny = -460.5170185988091;  // log(1e-200)
  const double logAB = R::lbeta(a, b);
  const double logLo = (std::log(p) + std::log(a) + logAB) / a;
  if (logLo < kLogTiny) {
    const double x = std::exp(logLo);
    return {x, p, R::pbeta(x, a + 1.0, b, 1, 0)};
  }
  const double logHi = (std::log1p(-p) + std::log(b) + logAB) / b;
  if (logHi < kLogTiny) {
    return {1.0 - std::exp(logHi), p, 1.0 - (1.0 - p) * (a + b) / a};
  }
  const double x = R::qbeta(p, a, b, 1, 0);
  return {x, R::pbeta(x, a, b, 1, 0), R::pbeta(x, a + 1.0, b, 1, 0)};
}

// bins[i] = E[X | X in the i-th of nBins equal-probability intervals],
// X ~ Beta(alpha, (k - 1) alpha). bins must hold nBins doubles.
inline void het_beta_bins(double alpha, double k, int nBins, double* bins) {
  const double a = alpha;
  const double b = (k - 1.0) * alpha;
  for (int i = 0; i < nBins; ++i) {
    const BetaCut lo = beta_cut((double)i / nBins, a, b);
    const BetaCut hi = beta_cut((double)(i + 1) / nBins, a, b);
    // Degenerate bin at extreme alpha: its midpoint stands in.
    if (hi.x - lo.x < 1e-15) {
      bins[i] = 0.5 * (lo.x + hi.x);
      continue;
    }
    const double denom = hi.cdf - lo.cdf;
    // A mean can round above 1, whose rate would overflow.
    bins[i] = denom < 1e-300
      ? 0.5 * (lo.x + hi.x)
      : std::min(1.0, (a / (a + b)) * (hi.cdfNext - lo.cdfNext) / denom);
  }
}

}  // namespace mkp

#endif  // MKP_HET_BINS_H
