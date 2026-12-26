#ifndef MKP_HET_BINS_H
#define MKP_HET_BINS_H

// Equal-probability discretisation of Beta(alpha, (k - 1) alpha), the
// marginal of one state's frequency under qHeterogeneity's symmetric
// Dirichlet.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>

namespace mkp {

// Largest nBetaCat: callers keep the bins in fixed double[16] buffers.
constexpr int kMaxBetaCat = 16;

// A quantile x of Beta(a, b), with the probability and mean-weighted mass
// below it, I_x(a, b) and I_x(a + 1, b). Near 1, x cannot resolve 1 - x, so
// an `upper` cut carries y = 1 - x and the masses above it instead:
// sf = 1 - I_x(a, b) = I_y(b, a) and sfNext = 1 - I_x(a + 1, b) = I_y(b, a + 1).
struct BetaCut {
  double x, cdf, cdfNext;
  bool upper;
  double y, sf, sfNext;
};

// Where a quantile lies below 1e-200 from either end, its tail
// I_x(a, b) = x^a / (a B(a, b)) (1 + O(b x)) is inverted instead: R::qbeta
// warns there, and returns points whose CDF is off by up to 0.7. Such a cut
// takes its nominal probability p, as x may underflow to 0.
inline BetaCut beta_cut(double p, double a, double b) {
  if (p <= 0.0) return {0.0, 0.0, 0.0, false, 1.0, 1.0, 1.0};
  if (p >= 1.0) return {1.0, 1.0, 1.0, true, 0.0, 0.0, 0.0};
  constexpr double kLogTiny = -460.5170185988091;  // log(1e-200)
  constexpr double kLogUpper = -9.210340371976182;  // log(1e-4)
  const double logAB = R::lbeta(a, b);
  const double logLo = (std::log(p) + std::log(a) + logAB) / a;
  if (logLo < kLogTiny) {
    const double x = std::exp(logLo);
    return {x, p, R::pbeta(x, a + 1.0, b, 1, 0), false, 1.0, 1.0, 1.0};
  }
  const double logHi = (std::log1p(-p) + std::log(b) + logAB) / b;
  if (p > 0.5 && logHi < kLogUpper) {
    const double q = 1.0 - p;
    if (logHi < kLogTiny) {
      const double y = std::exp(logHi);
      return {1.0 - y, p, 1.0 - q * (a + b) / a, true, y, q, q * (a + b) / a};
    }
    const double y = R::qbeta(q, b, a, 1, 0);
    const double sf = R::pbeta(y, b, a, 1, 0);
    const double sfNext = R::pbeta(y, b, a + 1.0, 1, 0);
    return {1.0 - y, 1.0 - sf, 1.0 - sfNext, true, y, sf, sfNext};
  }
  const double x = R::qbeta(p, a, b, 1, 0);
  return {x, R::pbeta(x, a, b, 1, 0), R::pbeta(x, a + 1.0, b, 1, 0), false,
          1.0, 1.0, 1.0};
}

// bins[i] = E[X | X in the i-th of nBins equal-probability intervals],
// X ~ Beta(alpha, (k - 1) alpha). bins must hold nBins doubles. Below
// kMinBinAlpha a cut at a split between point masses (p = (k - 1) / k) cannot
// be placed in double precision; the bins there are already 0 or 1 to within
// alpha, so alpha is floored.
constexpr double kMinBinAlpha = 1e-6;
inline void het_beta_bins(double alpha, double k, int nBins, double* bins) {
  const double a = std::max(alpha, kMinBinAlpha);
  const double b = (k - 1.0) * alpha;
  for (int i = 0; i < nBins; ++i) {
    const BetaCut lo = beta_cut((double)i / nBins, a, b);
    const BetaCut hi = beta_cut((double)(i + 1) / nBins, a, b);
    // Within the upper tail, differences of survivals keep their precision.
    const bool both = lo.upper && hi.upper;
    const double width = both ? lo.y - hi.y : hi.x - lo.x;
    // Degenerate bin at extreme alpha: its midpoint stands in.
    if (width < 1e-15) {
      bins[i] = 0.5 * (lo.x + hi.x);
      continue;
    }
    const double denom = both ? lo.sf - hi.sf : hi.cdf - lo.cdf;
    const double mass = both ? lo.sfNext - hi.sfNext
                             : hi.cdfNext - lo.cdfNext;
    // A mean can round above 1, whose rate would overflow.
    bins[i] = denom < 1e-300
      ? 0.5 * (lo.x + hi.x)
      : std::min(1.0, (a / (a + b)) * mass / denom);
  }
}

}  // namespace mkp

#endif  // MKP_HET_BINS_H
