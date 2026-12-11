// Exact projection of marginalized CT-HYB creation rows onto the cubic
// splines used by SVDFunc. Only the four polynomial moments of each cell
// depend on the configuration. Accumulate those once for all retained modes.
#pragma once
#include "integrated_bath.h"

namespace integrated_segment {
class SvdCellMoments {
  using Moments = std::array<double, 4>;
  struct CachedCell {
    Moments moments;
    double decay;
  };
  std::vector<double> knots, invWidth;
  std::vector<int> firstCell;
  double binsPerTime;
  std::map<double, std::vector<CachedCell>> fullCells;
  std::vector<Moments> sums;
  int cells;

  int cell(double t) const {
    int bin = bounded(int(t * binsPerTime), 0, int(firstCell.size()) - 1);
    int i = firstCell[bin];
    while (i + 1 < cells && t >= knots[i + 1])
      ++i;
    while (i && t < knots[i])
      --i;
    return i;
  }

  // m[k] = integral_0^1 y^k exp(-z*y) dy. Origin at the larger
  // density endpoint keeps all exponentials <= 1. Near z=0 integration
  // by parts would subtract nearly equal numbers, so use its Taylor series.
  static Moments unitMoments(double z, double decay) {
    if (z == 0.)
      return {1., .5, 1. / 3., .25};
    Moments m;
    if (z < .5) {
      static const auto coeff = [] {
        std::array<Moments, 15> a{};
        double factorial = 1.;
        for (int j = 0; j < 15; ++j) {
          for (int k = 0; k < 4; ++k)
            a[j][k] = factorial / (j + k + 1);
          factorial /= -(j + 1.);
        }
        return a;
      }();
      m = coeff.back();
      for (int j = 13; j >= 0; --j)
        for (int k = 0; k < 4; ++k)
          m[k] = coeff[j][k] + z * m[k];
    } else {
      m[0] = (1. - decay) / z;
      for (int k = 1; k < 4; ++k)
        m[k] = (k * m[k - 1] - decay) / z;
    }
    return m;
  }

  // x=(tau-knot)/cellWidth = start+span*y. A negative span integrates
  // from the right (higher density) endpoint. m already includes the
  // integration length, but not the Monte Carlo weight.
  static Moments translateMoments(const Moments &m, double start, double span) {
    double a = start * m[0], b = span * m[1], c = span * span * m[2];
    return {m[0], a + b, start * (a + 2. * b) + c,
            start * start * (a + 3. * b) + 3. * start * c + span * span * span * m[3]};
  }
  static void add(Moments &out, const Moments &m, double weight) {
    for (int k = 0; k < 4; ++k)
      out[k] += weight * m[k];
  }
  void partial(Moments *out, int i, double begin, double end, double slope, double &weight) const {
    double length = std::abs(end - begin);
    if (!length)
      return;
    double z = length * std::abs(slope), decay = std::exp(-z);
    auto m =
        translateMoments(unitMoments(z, decay), (begin - knots[i]) * invWidth[i], (end - begin) * invWidth[i]);
    add(out[i], m, weight * length);
    weight *= decay;
  }
  // In lag coordinates x=end-start the density has slope -panel.a.
  // Walk from high to low density so each cached cell propagator decays.
  void piece(Moments *out, double lo, double hi, double slope, double peakWeight,
             const std::vector<CachedCell> &cache, double duration, const Moments *whole) const {
    int first = cell(lo), last = cell(hi);
    double begin = slope > 0 ? hi : lo, end = slope > 0 ? lo : hi;
    if (first == last) {
      // Translating times by beta may round a very narrow interval to
      // one lag. Its true duration and its atomic mass are still finite.
      double z = std::abs(slope) * duration;
      Moments m = whole ? *whole : unitMoments(z, std::exp(-z));
      add(out[first],
          translateMoments(m, (begin - knots[first]) * invWidth[first],
                           (slope > 0 ? -duration : duration) * invWidth[first]),
          peakWeight * duration);
      return;
    }
    int i = slope > 0 ? last : first, step = slope > 0 ? -1 : 1, final = slope > 0 ? first : last;
    partial(out, i, begin, slope > 0 ? knots[i] : knots[i + 1], slope, peakWeight);
    for (i += step; i != final; i += step) {
      add(out[i], cache[i].moments, peakWeight);
      peakWeight *= cache[i].decay;
    }
    partial(out, final, slope > 0 ? knots[final + 1] : knots[final], end, slope, peakWeight);
  }

public:
  void scale(double factor) {
    for (auto& cell : sums)
      for (double& moment : cell) moment *= factor;
  }

  SvdCellMoments(const std::vector<double> &times, int channels)
      : knots(times), invWidth(times.size() - 1), firstCell(4 * times.size()),
        binsPerTime(firstCell.size() / times.back()), sums(channels * (times.size() - 1), Moments{}),
        cells(times.size() - 1) {
    for (int i = 0; i < cells; ++i)
      invWidth[i] = 1. / (knots[i + 1] - knots[i]);
    int i = 0;
    for (size_t b = 0; b < firstCell.size(); ++b) {
      while (i + 1 < cells && knots[i + 1] <= b / binsPerTime)
        ++i;
      firstCell[b] = i;
    }
  }
  struct PreparedPanel {
    const Panel &density;
    double peak;
    Moments whole;
    const std::vector<CachedCell> &table;
  };
  void point(int channel, double lag, double weight) {
    int i = cell(lag);
    double u = (lag - knots[i]) * invWidth[i];
    add(sums[channel * cells + i], {1., u, u * u, u * u * u}, weight);
  }
  // Each panel is shared by all end columns. Look up its local slope once.
private:
  const std::vector<CachedCell> &cache(double slope) {
    auto found = fullCells.find(slope);
    if (found != fullCells.end())
      return found->second;
    auto &table = fullCells[slope];
    table.resize(cells);
    for (int i = 0; i < cells; ++i) {
      double h = knots[i + 1] - knots[i], z = std::abs(slope) * h, decay = std::exp(-z);
      auto m = unitMoments(z, decay);
      if (slope > 0)
        m = translateMoments(m, 1., -1.);
      for (double &v : m)
        v *= h;
      table[i] = {m, decay};
    }
    return table;
  }

public:
  PreparedPanel prepare(const Panel &p, bool movingEnd = false) {
    double z = std::abs(p.a) * (p.r - p.l);
    return {p, p.peak(p.l, p.r), unitMoments(z, std::exp(-z)), cache(movingEnd ? p.a : -p.a)};
  }
  // t_end - t_start is the lag in the existing Green estimator. Split the
  // panel exactly at the fermionic discontinuity, then wrap its negative
  // part. A marginal panel can have support on BOTH sides of an end.
  void panel(int channel, const PreparedPanel &prepared, double end, double weight) {
    const auto &p = prepared.density;
    const auto &table = prepared.table;
    const auto &whole = prepared.whole;
    const double peak = prepared.peak;
    Moments *out = &sums[channel * cells];
    double beta = knots.back(), slope = -p.a;
    if (end >= p.r) {
      piece(out, end - p.r, end - p.l, slope, weight * peak, table, p.r - p.l, &whole);
    } else if (end <= p.l) {
      piece(out, (end - p.r) + beta, (end - p.l) + beta, slope, -weight * peak, table, p.r - p.l, &whole);
    } else {
      piece(out, 0., end - p.l, slope, weight * p.peak(p.l, end), table, end - p.l, nullptr);
      piece(out, (end - p.r) + beta, beta, slope, -weight * p.peak(end, p.r), table, p.r - end, nullptr);
    }
  }
  // Here the lag is t_end - fixedStart. Use the original interval width
  // rather than reflecting narrow intervals near zero about beta.
  void endPanel(int channel, const PreparedPanel &prepared, double fixedStart, double weight) {
    const Panel &p = prepared.density;
    Moments *out = &sums[channel * cells];
    double beta = knots.back();
    if (fixedStart <= p.l || fixedStart >= p.r) {
      bool wrap = fixedStart >= p.r;
      double shift = wrap ? beta : 0.;
      piece(out, (p.l - fixedStart) + shift, (p.r - fixedStart) + shift, p.a,
            (wrap ? -weight : weight) * prepared.peak, prepared.table, p.r - p.l, &prepared.whole);
    } else {
      piece(out, (p.l - fixedStart) + beta, beta, p.a, -weight * p.peak(p.l, fixedStart), prepared.table,
            fixedStart - p.l, nullptr);
      piece(out, 0., p.r - fixedStart, p.a, weight * p.peak(fixedStart, p.r), prepared.table, p.r - fixedStart,
            nullptr);
    }
  }
  void panelPair(int channel, const Panel &end, const Panel &start, double weight) {
    // The observable uses end-start, the opposite lag from the bath entry.
    lagIntegral(end, end.r, start, start.r, knots, [&](int i, double t, double density) {
      double u = (t - knots[i]) * invWidth[i];
      add(sums[channel * cells + i], {1., u, u * u, u * u * u}, weight * density);
    });
  }
  // Nodal values and second derivatives describe precisely the same
  // polynomial as SVDFunc::FastInterp. Contract AFTER summing configurations.
  double coefficient(int channel, const Cubic *polynomials) const {
    double result = 0.;
    for (int i = 0; i < cells; ++i)
      for (int k = 0; k < 4; ++k)
        result += sums[channel * cells + i][k] * polynomials[i][k];
    return result;
  }
};

} // namespace integrated_segment
