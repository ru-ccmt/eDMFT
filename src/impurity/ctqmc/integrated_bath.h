// Exponentially weighted integrals of the actual CTQMC bath splines.
#pragma once
#include <array>
#include <complex>
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace integrated_segment {
template <class T> inline T bounded(T x, T lo, T hi) { return std::max(lo, std::min(x, hi)); }
using Cubic = std::array<double, 4>;
using Complex = std::complex<double>;
inline Cubic translate(const Cubic &c, double x) {
  return {((c[3] * x + c[2]) * x + c[1]) * x + c[0], (3 * c[3] * x + 2 * c[2]) * x + c[1],
          c[2] + 3 * c[3] * x, c[3]};
}
// Integral of c(t) exp(a*t - max(0,a*h)), t in [0,h].
inline double moment(Cubic c, double h, double a) {
  double z = a * h;
  if (z > 0) {
    c = translate(c, h);
    c[1] = -c[1];
    c[3] = -c[3];
    z = -z;
  }
  c[1] *= h;
  c[2] *= h * h;
  c[3] *= h * h * h;
  double sum = 0.;
  if (std::abs(z) < 1) {
    // For j=0..3, integral_0^1 u^j exp(z*u) du has Taylor
    // coefficient 1/(k!*(k+j+1)). Evaluate the four moments together.
    // The omitted tail is below 1e-17 on each of the three intervals.
    static const auto coeff = [] {
      std::array<Cubic, 19> terms{};
      double factorial = 1.;
      for (int k = 0; k < int(terms.size()); ++k) {
        for (int j = 0; j < 4; ++j)
          terms[k][j] = 1. / (factorial * (k + j + 1));
        factorial *= k + 1;
      }
      return terms;
    }();
    int degree = z > -.03125 ? 9 : (z > -.25 ? 13 : 18);
    Cubic m = coeff[degree];
    for (int k = degree - 1; k >= 0; --k)
      for (int j = 0; j < 4; ++j)
        m[j] = coeff[k][j] + z * m[j];
    sum = c[0]*m[0] + c[1]*m[1] + c[2]*m[2] + c[3]*m[3];
  } else {
    const double ez = std::exp(z);
    double m = (ez - 1.) / z; // z <= -1 here
    sum = m * c[0];
    for (int k = 1; k < 4; ++k) {
      m = (ez - k * m) / z;
      sum += m * c[k];
    }
  }
  return h * sum;
}
inline double mass(double h, double a) { return a == 0 ? h : -std::expm1(-std::abs(a) * h) / std::abs(a); }
struct Spline {
  std::vector<double> x;
  std::vector<Cubic> c;
  struct CellPrimitive {
    double anchor, inverseWidth, d1, d2, d3, d4;
  };
  std::map<double, std::vector<CellPrimitive>> primitives;
  std::vector<int> firstCell;
  double binsPerTime = 0.;
  bool exactlyZero = false;

  // Split at any point where the native diagonal causality floor turns
  // on or off. Between stationary points a cubic is monotone.
  void append(double l, double h, const Cubic &p, bool diagonal, double floor) {
    std::vector<double> cuts{0., h};
    if (diagonal) {
      double a = 3 * p[3], b = 2 * p[2], d = p[1];
      auto add = [&](double r) {
        if (r > 0 && r < h)
          cuts.push_back(r);
      };
      if (a == 0) {
        if (b != 0)
          add(-d / b);
      } else if (b * b >= 4 * a * d) {
        double q = -.5 * (b + std::copysign(std::sqrt(b * b - 4 * a * d), b));
        if (q != 0) {
          add(q / a);
          add(d / q);
        }
      }
      std::sort(cuts.begin(), cuts.end());
      auto monotone = cuts;
      for (size_t i = 1; i < monotone.size(); ++i) {
        double lo = monotone[i - 1], hi = monotone[i], fl = translate(p, lo)[0] - floor,
               fh = translate(p, hi)[0] - floor;
        if ((fl < 0 && fh > 0) || (fl > 0 && fh < 0)) {
          for (int j = 0; j < 54; ++j) {
            double m = (lo + hi) * .5;
            if ((translate(p, m)[0] < floor) == (fl < 0))
              lo = m;
            else
              hi = m;
          }
          add((lo + hi) * .5);
        }
      }
      std::sort(cuts.begin(), cuts.end());
    }
    for (size_t i = 1; i < cuts.size(); ++i) {
      double start = cuts[i - 1], end = cuts[i];
      if (l + start >= l + end || (!x.empty() && l + start <= x.back()))
        continue;
      x.push_back(l + start);
      c.push_back(diagonal && translate(p, (start + end) * .5)[0] > floor ? Cubic{floor, 0, 0, 0}
                                                                          : translate(p, start));
    }
  }
  void finishMesh(double beta) {
    x.push_back(beta);
    exactlyZero = std::all_of(c.begin(), c.end(), [](const Cubic &q) { return q == Cubic{}; });
    firstCell.resize(2 * c.size());
    binsPerTime = firstCell.size() / beta;
    size_t cell = 0;
    for (size_t bin = 0; bin < firstCell.size(); ++bin) {
      while (cell + 1 < c.size() && x[cell + 1] <= bin / binsPerTime)
        ++cell;
      firstCell[bin] = cell;
    }
  }
  int index(double t) const {
    // The uniform bins locate the actual nonuniform spline knots, including
    // additional knots introduced by the diagonal causality floor.
    int bin = bounded(int(t * binsPerTime), 0, int(firstCell.size()) - 1);
    int cell = firstCell[bin];
    while (cell + 1 < int(c.size()) && x[cell + 1] <= t)
      ++cell;
    while (cell > 0 && x[cell] > t)
      --cell;
    return cell;
  }
  double value(double t) const {
    int i = index(t);
    return translate(c[i], t - x[i])[0];
  }
  // A normalized marginal row is an average of the bath. Bound that average
  // by enclosing the *entire* cubic on each intersected cell, including a
  // possible extremum between knots. The original integrals use c unchanged.
  struct Range {
    double low, high;
    Range(double l = std::numeric_limits<double>::infinity(),
          double h = -std::numeric_limits<double>::infinity())
        : low(l), high(h) {}
    void include(Range other) {
      low = std::min(low, other.low);
      high = std::max(high, other.high);
    }
    double magnitude() const { return std::max(std::abs(low), std::abs(high)); }
  };
  enum { rangeBins = 128 };
  std::vector<std::vector<Range>> envelopes;
  void prepareEnvelopes() {
    if (exactlyZero)
      return;
    std::vector<Range> cells(c.size());
    for (size_t i = 0; i < c.size(); ++i) {
      const Cubic &q = c[i];
      double h = x[i + 1] - x[i];
      // In the Bernstein basis, P(u*h), 0 <= u <= 1, is a convex
      // combination of these four coefficients. This also covers clipped
      // diagonal splines, since append() already split the clipped cells.
      double linear = h * q[1], quadratic = h * h * q[2], cubic = h * h * h * q[3];
      double controls[] = {q[0], q[0] + linear / 3., q[0] + (2. * linear + quadratic) / 3., translate(q, h)[0]};
      double pad = 16. * std::numeric_limits<double>::epsilon() *
                   (1. + std::abs(q[0]) + std::abs(linear) + std::abs(quadratic) + std::abs(cubic));
      for (double v : controls) {
        if (!std::isfinite(v) || !std::isfinite(pad)) {
          cells[i] = Range(-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity());
          break;
        }
        cells[i].include(Range(v - pad, v + pad));
      }
    }
    // Table level k encloses 2^k consecutive bins. Two overlapping ranges
    // of this length cover any requested interval in constant time.
    envelopes.assign(1, std::vector<Range>(rangeBins));
    for (int bin = 0; bin < rangeBins; ++bin) {
      double l = x.back() * bin / rangeBins, h = x.back() * (bin + 1) / rangeBins;
      int first = index(std::nextafter(l, 0.));
      int last = index(std::nextafter(h, x.back()));
      for (int i = first; i <= last; ++i)
        envelopes[0][bin].include(cells[i]);
    }
    for (int width = 2; width <= rangeBins; width *= 2) {
      const auto &half = envelopes.back();
      std::vector<Range> next(rangeBins - width + 1);
      for (size_t b = 0; b < next.size(); ++b) {
        next[b] = half[b];
        next[b].include(half[b + width / 2]);
      }
      envelopes.push_back(std::move(next));
    }
  }
  Range envelope(double l, double h) const {
    if (exactlyZero)
      return Range(0., 0.);
    int first = bounded(int(l * rangeBins / x.back()), 0, int(rangeBins) - 1);
    int last = bounded(int(h * rangeBins / x.back()), first, int(rangeBins) - 1);
    static const auto levels = [] {
      std::array<int, rangeBins + 1> table{};
      for (int i = 2; i <= rangeBins; ++i)
        table[i] = 1 + table[i / 2];
      return table;
    }();
    int level = levels[last - first + 1];
    Range result = envelopes[level][first];
    result.include(envelopes[level][last - (1 << level) + 1]);
    return result;
  }
  void prepare(double a) {
    if (exactlyZero)
      return;
    auto entry = primitives.emplace(a, std::vector<CellPrimitive>());
    if (!entry.second)
      return;
    auto &table = entry.first->second;
    table.resize(c.size());
    double anchor = 0.;
    for (int j = 0; j < int(c.size()); ++j) {
      // Integrate from the stable end of the mesh for this sign of the slope.
      int i = a >= 0 ? j : int(c.size()) - 1 - j;
      double h = x[i + 1] - x[i], z = -std::abs(a) * h;
      Cubic q = c[i];
      if (a < 0) {
        q = translate(q, h);
        q[1] = -q[1];
        q[3] = -q[3];
      }
      // In the normalized cell coordinate u, F'(u) = h*P(h*u) + z*F(u).
      // Store the first four Taylor coefficients; the cubic source fixes the rest.
      double d1 = q[0] * h + z * anchor;
      double d2 = (q[1] * h * h + z * d1) / 2.;
      double d3 = (q[2] * h * h * h + z * d2) / 3.;
      double d4 = (q[3] * h * h * h * h + z * d3) / 4.;
      double inverseWidth = 1. / h;
      table[i] = {anchor, std::isfinite(inverseWidth) && std::isfinite(d4) ? inverseWidth : 0., d1, d2, d3, d4};
      anchor = std::exp(z) * anchor + moment(c[i], h, a);
    }
  }
  double primitive(int i, double t, double a, const CellPrimitive &cell) const {
    double h = a >= 0 ? t - x[i] : x[i + 1] - t;
    double z = -std::abs(a) * h;
    if (z < -1. || cell.inverseWidth == 0.) {
      Cubic q = a >= 0 ? c[i] : translate(c[i], t - x[i]);
      return std::exp(z) * cell.anchor + moment(q, h, a);
    }
    // The remaining series multiplies the fourth-order term. For |z| <= 1
    // its first omitted term has magnitude at most 4!/21! < 5e-19.
    static const auto coeff = [] {
      std::array<double, 17> values{};
      values[0] = 1.;
      for (size_t k = 1; k < values.size(); ++k)
        values[k] = values[k - 1] / (4 + k);
      return values;
    }();
    double tail = coeff.back();
    for (int k = int(coeff.size()) - 2; k >= 0; --k)
      tail = coeff[k] + z * tail;
    double u = h * cell.inverseWidth;
    return cell.anchor + u * (cell.d1 + u * (cell.d2 + u * (cell.d3 + u * cell.d4 * tail)));
  }
  double acrossCells(int i, int j, double l, double r, double a, double decay) const {
    const auto &p = primitives.at(a);
    double pl = primitive(i, l, a, p[i]), pr = primitive(j, r, a, p[j]);
    return a >= 0 ? pr - decay * pl : pl - decay * pr;
  }
  double integrate(double l, double r, double a) const {
    l = bounded(l, 0., x.back());
    r = bounded(r, 0., x.back());
    if (r <= l || exactlyZero)
      return 0;
    int i = index(l), j = index(r);
    if (i == j)
      return moment(translate(c[i], l - x[i]), r - l, a);
    return acrossCells(i, j, l, r, a, std::exp(-std::abs(a) * (r - l)));
  }
};
struct Panel {
  double l, r, a, logleft;
  // Fixed by the panel width and slope. Shifting the annihilation time changes
  // the spline coefficients but leaves these four integrals and the decay unchanged.
  mutable Cubic fullMoments{{-1., 0., 0., 0.}};
  mutable double fullDecay = -1.;
  double fullPeak; // set once after normalizing the row
  Panel(double left, double right, double slope, double logAtLeft)
      : l(left), r(right), a(slope), logleft(logAtLeft), fullPeak(-1.) {}
  bool operator==(const Panel &b) const { return l == b.l && r == b.r && a == b.a && logleft == b.logleft; }
  double peak(double lo, double hi) const {
    double endpoint = a > 0 ? hi : lo;
    if (fullPeak >= 0. && endpoint == (a > 0 ? r : l))
      return fullPeak;
    return std::exp(logleft + a * (endpoint - l));
  }
  double fullIntegral(const Spline &sp, double lo, double hi) const {
    const double width = r - l;
    // Very close knots can coalesce after translating by beta. Use the
    // ordinary clipped-lag evaluation in that regime and at rounded edges.
    if (lo < 0. || hi > sp.x.back() || width < 1e-10 * sp.x.back())
      return sp.integrate(lo, hi, a);
    int first = sp.index(lo), last = sp.index(hi);
    if (first != last) {
      if (fullDecay < 0.)
        fullDecay = std::exp(-std::abs(a) * width);
      return sp.acrossCells(first, last, lo, hi, a, fullDecay);
    }
    // Integrate s^k exp(-|a| s) from 0 to width, measuring s from the
    // denser end. Reversing orientation for a positive slope changes the
    // signs of the odd polynomial coefficients.
    if (fullMoments[0] < 0.) {
      for (int k = 0; k < 4; ++k) {
        Cubic monomial{};
        monomial[k] = 1.;
        fullMoments[k] = moment(monomial, width, -std::abs(a));
      }
    }
    Cubic c = translate(sp.c[first], (a > 0. ? hi : lo) - sp.x[first]);
    if (a > 0.) {
      c[1] = -c[1];
      c[3] = -c[3];
    }
    return c[0]*fullMoments[0] + c[1]*fullMoments[1] + c[2]*fullMoments[2] + c[3]*fullMoments[3];
  }
  Complex phase(double omega) const {
    double h = r - l, dir = a > 0 ? -1. : 1., t = a > 0 ? r : l;
    Complex b(a, -omega), z = dir * h * b;
    // Complex expm1 evaluated without subtracting two nearby complex numbers.
    double sh = std::sin(.5 * z.imag());
    Complex em1(std::expm1(z.real()) * std::cos(z.imag()) - 2 * sh * sh,
                std::exp(z.real()) * std::sin(z.imag()));
    return peak(l, r) * std::polar(1., -omega * t) * dir * em1 / b;
  }
};
// Average a piecewise cubic of x=s-t when both endpoints are integrated.
// With u=s-p.l and v=qHi-t, x=origin+u+v. At fixed y=u+v the u-integral
// is an elementary exponential even when p.a+q.a vanishes. This reduces the
// rectangle to one lag integral shared by determinant and SVD measurement.
// Split at rectangle corners, the antiperiodic wrap and every spline knot.
// On each remaining piece, 8-point Gauss integration of the smooth density
// times a cubic is evaluated over at most one exponential decay length.
template <class Accumulate>
inline void lagIntegral(const Panel &p, double pLimit, const Panel &q, double qLimit,
                        const std::vector<double> &knots, Accumulate accumulate) {
  const double qHi = std::min(q.r, qLimit);
  double hp = std::min(p.r, pLimit) - p.l, hq = qHi - q.l;
  if (hp <= 0. || hq <= 0.)
    return;
  const double beta = knots.back(), origin = p.l - qHi;
  const double corners[] = {0., std::min(hp, hq), std::max(hp, hq), hp + hq};
  const double rates = std::abs(p.a) + std::abs(q.a);
  static const double node[] = {.019855071751231884, .10166676129318663, .2372337950418355, .4082826787521751,
                                .5917173212478249,   .7627662049581645,  .8983332387068134, .9801449282487681};
  static const double weight[] = {.05061426814518813, .11119051722668724, .15685332293894364,
                                  .181341891689181,   .181341891689181,   .15685332293894364,
                                  .11119051722668724, .05061426814518813};
  for (int branch = 0; branch < 2; ++branch) {
    double shift = branch ? 0. : beta;
    double base = origin + shift;
    for (int edge = 0; edge < 3; ++edge) {
      double lo = std::max(corners[edge], -base);
      double hi = std::min(corners[edge + 1], beta - base);
      if (lo >= hi)
        continue;
      int cell = bounded(int(std::upper_bound(knots.begin(), knots.end(), base + lo) - knots.begin()) - 1, 0,
                         int(knots.size()) - 2);
      for (; lo < hi && cell + 1 < int(knots.size()); ++cell) {
        double end = std::min(hi, knots[cell + 1] - base);
        if (end <= lo)
          continue;
        int parts = std::max(1, int(std::ceil((end - lo) * rates)));
        double step = (end - lo) / parts;
        for (int i = 0; i < parts; ++i) {
          for (int k = 0; k < 8; ++k) {
            double y = lo + (i + node[k]) * step;
            double left = std::max(0., y - hq), right = std::min(hp, y);
            double u = p.a + q.a > 0. ? right : left;
            double logPeak = p.logleft + p.a * u + q.logleft + q.a * (hq - (y - u));
            double rho = std::exp(logPeak) * mass(std::max(0., right - left), p.a + q.a);
            accumulate(cell, base + y, (branch ? step : -step) * weight[k] * rho);
          }
        }
        lo = end;
      }
    }
  }
}

struct Row {
  int flavor;
  double time;
  std::vector<Panel> panels; // normalized so that the atomic mass is one
  // Number of successive merge/split reconstructions in the cached row.
  // It describes the numerical cache and is excluded from physical equality.
  int reconstructionDepth;
  double logCorrection; // local weight of this normalized interval
  bool operator==(const Row &b) const {
    return flavor == b.flavor && panels == b.panels && (!panels.empty() || time == b.time);
  }
  double entry(const Spline &sp, double end, double limit) const {
    if (sp.exactlyZero)
      return 0.;
    double beta = sp.x.back();
    if (panels.empty())
      return time > end ? sp.value(time - end) : -sp.value(time - end + beta);
    double sum = 0.;
    for (const auto &p : panels) {
      const double h = std::min(p.r, limit);
      if (h <= p.l)
        break;
      if (h == p.r && end >= p.r) {
        sum -= p.peak(p.l, p.r) * p.fullIntegral(sp, p.l - end + beta, p.r - end + beta);
        continue;
      }
      if (h == p.r && end <= p.l) {
        sum += p.peak(p.l, p.r) * p.fullIntegral(sp, p.l - end, p.r - end);
        continue;
      }
      double mid = bounded(end, p.l, h);
      if (mid > p.l)
        sum -= p.peak(p.l, mid) * sp.integrate(p.l - end + beta, mid - end + beta, p.a);
      if (h > mid)
        sum += p.peak(mid, h) * sp.integrate(mid - end, h - end, p.a);
    }
    return sum;
  }
  Complex phase(double omega) const {
    if (panels.empty())
      return std::polar(1., -omega * time);
    Complex z = 0.;
    for (const auto &p : panels)
      z += p.phase(omega);
    return z;
  }
};
} // namespace integrated_segment
