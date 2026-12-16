// Partial summation of signed CIX endpoint times for independent segment flavors.
#pragma once
#include "integrated_bath.h"
#include <sstream>
#include <numeric>
#include <functional>
#include <limits>
#include <set>

namespace integrated_segment {
inline void require(bool ok, const std::string &why) {
  if (!ok)
    throw std::runtime_error("Integrated segment sampling: " + why);
}
} // namespace integrated_segment
#include "integrated_update.h"
#include "integrated_energy.h"
#include <memory>
namespace integrated_segment {
using Event = std::pair<double, bool>; // true is creation in the solver's operator basis
struct Config {
  std::vector<std::vector<Event>> events;
  int seam = 0, group = 0;
  void setSeam(int f, bool occupied) {
    if (occupied)
      seam |= 1 << f;
    else
      seam &= ~(1 << f);
  }
};
struct Model {
  int nf;
  double beta, energyOrigin;
  EnergySeparation separation;
  std::vector<int> state, dep, groups, block, within;
  // Disjoint sets of interacting flavors inferred from the entire Fock table.
  // Empty means the full atomic timeline must be used.
  std::vector<int> energyComponents, componentOf;
  std::vector<double> energy;
  // Each group selects at most one endpoint per flavor. Negative endpoints
  // are annihilators in the input CIX, including when the flavor is a hole.
  std::vector<int> annihilationMasks;
  std::vector<Spline> bath, reversedBath;
  int groupIndex(int mask, int annihilations) const {
    for (size_t i = 0; i < groups.size(); ++i)
      if (groups[i] == mask && annihilationMasks[i] == annihilations)
        return int(i);
    return -1;
  }
  explicit Model(const ClusterData &cl, double b, const std::string &selection, const mesh1D &tau,
                 const std::vector<function2D<spline1D<double> *>> &dt, bool earlyReject, double energyRelTol, double muShift=0.,
                 double minDeltat=common::minDeltat)
      : nf(cl.N_flavors), beta(b), dep(nf), block(nf), within(nf), bath(nf * nf) {
    require(nf > 0 && nf < std::numeric_limits<int>::digits && cl.max_size == 1 && cl.nsize == (1 << nf),
            "a complete scalar Fock CIX is required");
    state.resize(cl.nsize);
    energy.resize(cl.nsize);
    // A Nambu hole vacuum need not have physical N=0.
    for (int s = 1; s <= cl.nsize; ++s) {
      bool empty = true;
      for (int f = 0; f < nf; ++f)
        if (cl.Fi(2 * f + 1, s))
          empty = false;
      if (empty) {
        require(!state[0], "ambiguous Fock vacuum");
        state[0] = s;
      }
    }
    require(state[0] != 0, "missing Fock vacuum");
    energyOrigin = cl.Enes[cl.Eind(state[0], 0)] - muShift * cl.Ns[state[0]];
    std::set<int> seen;
    for (int m = 0; m < cl.nsize; ++m) {
      int s = state[m];
      require(s && seen.insert(s).second, "incomplete Fock transition graph");
      energy[m] = cl.Enes[cl.Eind(s, 0)] - muShift * cl.Ns[s] - energyOrigin;
      require(std::isfinite(energy[m]), "nonfinite relative Fock-state energy");
      for (int f = 0; f < nf; ++f) {
        int bit = 1 << f, op = 2 * f;
        int next = cl.Fi(op, s);
        if (m & bit) {
          require(!next && cl.Fi(op + 1, s) == state[m ^ bit], "invalid occupied transition");
          continue;
        }
        require(!cl.Fi(op + 1, s) && next > 0 && next <= cl.nsize && cl.Fi(op + 1, next) == s,
                "invalid creation transition");
        double fm = cl.FM(op, s)(0, 0);
        require(std::abs(std::abs(fm) - 1) < 1e-12 && std::abs(fm - cl.FM(op + 1, next)(0, 0)) < 1e-12,
                "noncanonical creation matrix element");
        int &target = state[m | bit];
        require(!target || target == next, "inconsistent occupation labels");
        target = next;
        for (int g = 0; g < f; ++g)
          if (!(m & (1 << g))) {
            int sg = cl.Fi(2 * g, s);
            require(sg > 0 && sg <= cl.nsize && cl.Fi(op, sg) && cl.Fi(2 * g, next) &&
                        std::abs(fm * cl.FM(2 * g, next)(0, 0) +
                                 cl.FM(2 * g, s)(0, 0) * cl.FM(op, sg)(0, 0)) < 1e-12,
                    "creation operators do not anticommute");
          }
      }
    }
    separation.configure(energy, dep, beta, energyRelTol);
    findEnergyComponents();
    require(!selection.empty(), "supply IntegratedFlavors (zero-based CIX flavors)");
    std::istringstream in(selection);
    std::string part;
    require(selection.back() != '|', "empty flavor group");
    while (std::getline(in, part, '|')) {
      int mask = 0, annihilations = 0;
      std::istringstream list(part);
      std::string word;
      require(!part.empty() && part.back() != ',', "empty flavor");
      while (std::getline(list, word, ',')) {
        bool end = !word.empty() && word.back() == '-';
        std::string index = word;
        if (end || (!index.empty() && index.back() == '+'))
          index.pop_back();
        require(!index.empty() && index.find_first_not_of("0123456789") == std::string::npos,
                "expected a CIX flavor with an optional trailing + or -: " + word);
        int f = std::stoi(index);
        require(f < nf && !(mask & (1 << f)), "invalid or duplicate flavor " + word);
        require(!(dep[f] & mask), "selected flavors interact in the local energy");
        mask |= 1 << f;
        if (end)
          annihilations |= 1 << f;
      }
      require(mask && groupIndex(mask, annihilations) < 0, "empty or repeated group");
      groups.push_back(mask);
      annihilationMasks.push_back(annihilations);
    }
    int allEnds = std::accumulate(annihilationMasks.begin(), annihilationMasks.end(), 0, std::bit_or<int>());
    if (allEnds)
      reversedBath.resize(nf * nf);
    for (int bidx = 0; bidx < cl.N_ifl; ++bidx)
      for (int a = 0; a < cl.ifl_dim[bidx]; ++a) {
        int f = cl.fl_from_ifl[bidx][a];
        block[f] = bidx;
        within[f] = a;
        for (int j = 0; j < cl.ifl_dim[bidx]; ++j) {
          int g = cl.fl_from_ifl[bidx][j];
          auto &sp = bath[f * nf + g];
          const auto &source = *dt[bidx][a][j];
          for (int i = 0; i < tau.size() - 1; ++i) {
            double h = tau[i + 1] - tau[i], dy = (source[i + 1] - source[i]) / h, v = source.df(i),
                   w = source.df(i + 1);
            sp.append(tau[i], h, {source[i], v, (3 * dy - 2 * v - w) / h, (v + w - 2 * dy) / (h * h)}, f == g,
                      -minDeltat);
          }
          sp.finishMesh(beta);
          if (earlyReject)
            sp.prepareEnvelopes();
          if ((allEnds & (1 << g)) && !sp.exactlyZero) {
            // With t_end as the integration variable the fermionic lag
            // reverses: D_rev(t) = -D(beta-t) on the positive interval.
            Spline &rev = reversedBath[f * nf + g];
            for (int i = int(sp.c.size()) - 1; i >= 0; --i) {
              double origin = beta - sp.x[i + 1];
              Cubic q = translate(sp.c[i], sp.x[i + 1] - sp.x[i]);
              q[0] = -q[0];
              q[2] = -q[2];
              if (!rev.x.empty() && origin == rev.x.back()) {
                rev.c.back() = q;
              } else if (origin < beta) {
                rev.x.push_back(origin);
                rev.c.push_back(q);
              }
            }
            rev.finishMesh(beta);
            for (int mask = 0; mask < cl.nsize; ++mask)
              if ((mask & dep[g]) == mask)
                rev.prepare(-slope(g, mask));
          }
          if (std::any_of(groups.begin(), groups.end(), [&](int m) { return m & (1 << f); }))
            for (int m = 0; m < cl.nsize; ++m)
              if ((m & dep[f]) == m)
                sp.prepare(slope(f, m));
        }
      }
  }
  void findEnergyComponents() {
    // dep[f] was obtained from mixed finite differences at *every* background
    // occupation. This includes couplings which occur only in a many-body term.
    const int all = (1 << nf) - 1;
    int remaining = all;
    while (remaining) {
      int component = remaining & -remaining;
      for (int frontier = component; frontier;) {
        int neighbors = 0;
        for (int f = 0; f < nf; ++f)
          if (frontier & (1 << f))
            neighbors |= dep[f];
        frontier = neighbors & ~component;
        component |= frontier;
      }
      energyComponents.push_back(component);
      remaining &= ~component;
    }
    if (energyComponents.size() == 1) {
      energyComponents.clear();
      return;
    }

    // Certify E(n) = E(0) + sum_A [E(n & A) - E(0)] at every state, at
    // input roundoff. Also cap beta*error since this enters a log weight.
    // A failed certificate simply selects the ordinary full-system action.
    for (int n = 0; n <= all; ++n) {
      long double e0 = energy[0], reconstructed = e0, scale = 1 + std::abs(e0);
      for (int component : energyComponents) {
        long double term = static_cast<long double>(energy[n & component]) - e0;
        reconstructed += term;
        scale += std::abs(term);
      }
      long double err = std::abs(reconstructed - energy[n]);
      if (!(err <= 8 * std::numeric_limits<double>::epsilon() * scale && beta * err <= 1e-11L)) {
        energyComponents.clear();
        return;
      }
    }
    componentOf.resize(nf);
    for (int i = 0; i < int(energyComponents.size()); ++i)
      for (int f = 0; f < nf; ++f)
        if (energyComponents[i] & (1 << f))
          componentOf[f] = i;
  }
  double slope(int f, int mask) const {
    int m = mask & dep[f];
    return energy[m | (1 << f)] - energy[m];
  }
};
struct Timeline {
  std::vector<double> t;
  std::vector<int> mask;
  double logAtom = 0;
  void build(const Config &c, const Model &m, int flavors, double energyOffset) {
    t.push_back(0.);
    std::vector<std::pair<double, int>> points;
    for (int f = 0; f < m.nf; ++f)
      if (flavors & (1 << f))
        for (auto e : c.events[f])
          points.emplace_back(e.first, f);
    std::sort(points.begin(), points.end());
    int current = c.seam & flavors;
    mask.push_back(current);
    for (auto e : points) {
      logAtom -= (e.first - t.back()) * (m.energy[current] - energyOffset);
      current ^= 1 << e.second;
      t.push_back(e.first);
      mask.push_back(current);
    }
    logAtom -= (m.beta - t.back()) * (m.energy[current] - energyOffset);
  }
  int at(double x) const { return mask[std::upper_bound(t.begin(), t.end(), x) - t.begin() - 1]; }
};
inline void makePanels(Row &row, double l, double h, const Model &m, const Config &c, const Timeline &path,
                       double &logWeight, bool creation = true) {
  std::vector<double> cuts{l, h};
  int f = row.flavor;
  for (int g = 0; g < m.nf; ++g)
    if (m.dep[f] & (1 << g)) {
      auto &e = c.events[g];
      auto it = std::upper_bound(e.begin(), e.end(), Event{l, true});
      for (; it != e.end() && it->first < h; ++it)
        cuts.push_back(it->first);
    }
  std::sort(cuts.begin(), cuts.end());
  double log = 0., highest = 0., atReference = 0.;
  for (size_t k = 1; k < cuts.size(); ++k) {
    double a = (creation ? 1. : -1.) * m.slope(f, path.at(cuts[k - 1]));
    row.panels.push_back({cuts[k - 1], cuts[k], a, log});
    if (row.time >= cuts[k - 1] && row.time <= cuts[k])
      atReference = log + a * (row.time - cuts[k - 1]);
    log += a * (cuts[k] - cuts[k - 1]);
    highest = std::max(highest, log);
  }
  double total = 0.;
  for (auto &p : row.panels) {
    p.logleft -= highest;
    total += p.peak(p.l, p.r) * mass(p.r - p.l, p.a);
  }
  require(total > 0 && std::isfinite(total), "invalid integrated row mass");
  log = std::log(total);
  for (auto &p : row.panels) {
    p.logleft -= log;
    p.fullPeak = p.peak(p.l, p.r);
  }
  // The retained auxiliary start is uniform on the seam-split gap.
  row.logCorrection = highest + log - atReference - std::log(h - l);
  logWeight += row.logCorrection;
}
// Cramer's-rule occupation probes can cut either endpoint integral at t.
inline double signedEntry(const Model &m, const Row &row, const Row &end, double rowLimit, double endLimit) {
  int f = row.flavor, g = end.flavor, ch = f * m.nf + g;
  if (m.block[f] != m.block[g] || m.bath[ch].exactlyZero)
    return 0.;
  if (end.panels.empty())
    return row.entry(m.bath[ch], end.time, rowLimit);
  if (row.panels.empty())
    return end.entry(m.reversedBath[ch], row.time, endLimit);
  const Spline &bath = m.bath[ch];
  double total = 0.;
  for (const auto &p : row.panels)
    for (const auto &q : end.panels)
      lagIntegral(p, rowLimit, q, endLimit, bath.x, [&](int cell, double t, double weight) {
        total += weight * translate(bath.c[cell], t - bath.x[cell])[0];
      });
  return total;
}
using Endpoint = std::pair<int, double>; // canonical flavor order, then time within flavor
} // namespace integrated_segment
#include "integrated_rejection.h"
#include "integrated_gap_update.h"
#include "integrated_boundary_update.h"
#include "integrated_border_update.h"
namespace integrated_segment {
// Symmetric difference of two occupation histories for the moved flavor.
// Occupation toggles at every endpoint. At a shared endpoint both histories
// toggle, so the difference stays the same. Include both sides of the seam.
inline std::vector<std::pair<double, double>> changedIntervals(const Config &old, const Config &trial,
                                                               int f, double beta) {
  const auto &a = old.events[f], &b = trial.events[f];
  std::vector<std::pair<double, double>> intervals;
  bool different = (old.seam ^ trial.seam) & (1 << f);
  size_t i = 0, j = 0;
  double left = 0.;
  while (i < a.size() || j < b.size()) {
    if (i < a.size() && j < b.size() && a[i].first == b[j].first) {
      ++i;
      ++j;
      continue;
    }
    double t = (j == b.size() || (i < a.size() && a[i].first < b[j].first)) ? a[i++].first : b[j++].first;
    if (different)
      intervals.emplace_back(left, t);
    left = t;
    different = !different;
  }
  if (different)
    intervals.emplace_back(left, beta);
  return intervals;
}
struct Weight {
  static constexpr int refreshInterval = 200; // consecutive accepted low-rank updates
  std::vector<double> componentLogWeight; // cached -integral [E(n & A)-E(0)] dt for each A
  double logabs = 0., logdet = 0., logLocal = 0.;
  bool earlyRejected = false;
  double inverseError = -1.; // computed once per accepted configuration, only if screening needs it

  // Upper bounds for column sums of |D|. An empty cache requests a fresh scan.
  std::vector<double> columnNorms;
  static double columnNormUpper(const double *column, int n) {
    const int stride = 1;
    const double sum = FNAME(dasum)(&n, column, &stride);
    // Cover rounding in the BLAS reduction, including implementations that
    // flush subnormals to zero. All summands have the same sign.
    return sum * (1. + 4. * n * std::numeric_limits<double>::epsilon()) +
           n * std::numeric_limits<double>::min();
  }

  double screeningInverseError() {
    if (inverseError >= 0.)
      return inverseError;
    // Roundoff in an updated inverse can be amplified by conditioning.
    // Estimate an absolute entrywise allowance using the matrix 1-norms.
    // If the estimate is too large, use the ordinary trial determinant.
    int n = rows.size();
    double normD = 0., normB = 0.;
    const bool scanMatrix = columnNorms.empty();
    if (scanMatrix)
      columnNorms.resize(n);
    for (int col = 0; col < n; ++col) {
      const int stride = 1;
      const size_t offset = size_t(col) * n;
      if (scanMatrix)
        columnNorms[col] = columnNormUpper(matrix.data() + offset, n);
      const double d = columnNorms[col];
      double b = FNAME(dasum)(&n, inverse.data() + offset, &stride);
      if (!std::isfinite(d) || !std::isfinite(b)) {
        columnNorms.clear(); // the scan may have stopped partway through
        return inverseError = std::numeric_limits<double>::infinity();
      }
      normD = std::max(normD, d);
      normB = std::max(normB, b);
    }
    double relative = 16. * n * (updates + 1) * std::numeric_limits<double>::epsilon() * normD * normB;
    return inverseError = relative < 1e-5 ? relative * normB : std::numeric_limits<double>::infinity();
  }
  int sign = 1, detsign = 1, updates = 0;
  std::unique_ptr<Update> pending;
  std::unique_ptr<BorderUpdate> pendingBorder;
  std::unique_ptr<GapUpdate> pendingGap;
  std::unique_ptr<BoundaryUpdate> pendingBoundary;
  void commitUpdate(const Weight &old) {
    if (pendingBorder) {
      pendingBorder->commit(old.inverse, inverse);
      pendingBorder.reset();
    } else if (pendingBoundary) {
      pendingBoundary->commit(old.inverse, rows.size(), inverse);
      pendingBoundary.reset();
    } else if (pendingGap) {
      if (pendingGap->gap.kind == GapPartition::merge)
        pendingGap->commitMerge(old.inverse, old.rows.size(), inverse);
      else
        pendingGap->commitSplit(old.inverse, old.rows.size(), inverse);
      pendingGap.reset();
    } else {
      pending->commit(old.inverse, inverse);
      pending.reset();
    }
  }
  std::vector<Row> rows, columns; // columns is empty on the original creation-only path
  std::vector<Endpoint> ends;
  std::vector<double> matrix, lu, inverse; // column major
  std::vector<int> piv;
  struct RowRun { int first, oldFirst, length; };
  std::vector<RowRun> deferredRows;
  std::vector<int> deferredColumns; // matching old column, or -1 for a changed column
  bool sameMatrix = false, alignedMatrix = false;
  void carryColumnNorms(const Weight &old, const std::vector<int> &added, const std::vector<int> &lost) {
    // A common column changes only on the lost and added rows. For wide
    // changes it is cheaper to let the next screening call scan it directly.
    if (old.columnNorms.empty() || added.size() + lost.size() > 24)
      return;
    const int n = rows.size(), prev = old.rows.size();
    const double operations = 4. + added.size() + lost.size();
    columnNorms.resize(n);
    for (int j = 0; j < n; ++j) {
      const double *next = matrix.data() + size_t(n) * j;
      const int source = deferredColumns[j];
      if (source < 0) {
        columnNorms[j] = columnNormUpper(next, n);
        continue;
      }
      const double *prior = old.matrix.data() + size_t(prev) * source;
      double loss = 0., gain = 0.;
      for (int i : lost)
        loss += std::abs(prior[i]);
      for (int i : added)
        gain += std::abs(next[i]);
      // base >= old exact sum. Absolute padding covers rounding of both
      // sums and the subtraction, even when loss nearly cancels base.
      const double base = old.columnNorms[source];
      const double pad = 8. * operations * std::numeric_limits<double>::epsilon() * (base + loss + gain) +
                         operations * std::numeric_limits<double>::min();
      const double upper = (base - loss) + gain + pad;
      columnNorms[j] = std::isfinite(upper) && upper >= 0. ? upper : std::numeric_limits<double>::infinity();
    }
  }
  void finishAcceptedMatrix(Weight &old) {
    if (deferredRows.empty())
      return;
    // The cached row runs describe the entire unchanged submatrix. Their
    // gaps are precisely the entries to subtract from or add to a column.
    std::vector<int> lost, added;
    int i = 0, prev = 0;
    for (const RowRun &run : deferredRows) {
      while (i < run.first)
        added.push_back(i++);
      while (prev < run.oldFirst)
        lost.push_back(prev++);
      i += run.length;
      prev += run.length;
    }
    while (i < int(rows.size()))
      added.push_back(i++);
    while (prev < int(old.rows.size()))
      lost.push_back(prev++);
    carryColumnNorms(old, added, lost);
    if (!alignedMatrix) {
      completeMatrix(old);
      return;
    }
    // This move has passed its final acceptance test. The surviving entries
    // already occupy their final slots in the old matrix. Patch just the gaps.
    const int n = rows.size();
    for (int j = 0; j < n; ++j) {
      double *dst = old.matrix.data() + size_t(n) * j;
      const double *src = matrix.data() + size_t(n) * j;
      if (deferredColumns[j] < 0)
        std::copy_n(src, n, dst);
      else
        for (int i : added)
          dst[i] = src[i];
    }
    matrix.swap(old.matrix);
    deferredRows.clear();
    deferredColumns.clear();
  }
  void completeMatrix(const Weight &old) {
    if (deferredRows.empty())
      return;
    for (size_t j = 0; j < deferredColumns.size(); ++j) {
      if (deferredColumns[j] < 0)
        continue;
      const double *src = old.matrix.data() + old.rows.size() * deferredColumns[j];
      double *dst = matrix.data() + rows.size() * j;
      for (const RowRun &run : deferredRows)
        std::copy_n(src + run.oldFirst, run.length, dst + run.first);
    }
    deferredRows.clear();
    deferredColumns.clear();
  }
  Weight(const Model &m, const Config &c, Weight *old = nullptr, bool reference = false,
         RejectionCounts *screen = nullptr, double loguMinusQ = 0., int changedFlavor = -1,
         std::vector<double> *spareMatrix = nullptr, const Config *oldConfig = nullptr) {
    if (oldConfig && c.group != oldConfig->group)
      old = nullptr; // the same endpoints can have different integration roles
    const bool checkIntervals = old && oldConfig && !reference && changedFlavor >= 0 && old->rows.size() >= 48;
    const bool localAction = checkIntervals && !m.energyComponents.empty();
    Timeline fullPath;
    std::vector<Timeline> componentPaths;
    if (localAction) {
      componentPaths.resize(m.energyComponents.size());
      componentLogWeight = old->componentLogWeight;
      const bool initialize = componentLogWeight.empty();
      componentLogWeight.resize(componentPaths.size());
      logabs = -m.beta * m.energy[0];
      for (int a = 0; a < int(componentPaths.size()); ++a) {
        if (initialize || a == m.componentOf[changedFlavor]) {
          componentPaths[a].build(c, m, m.energyComponents[a], m.energy[0]);
          componentLogWeight[a] = componentPaths[a].logAtom;
        }
        logabs += componentLogWeight[a];
      }
    } else {
      fullPath.build(c, m, (1 << m.nf) - 1, 0.);
      logabs = fullPath.logAtom;
    }
    std::vector<std::pair<double, double>> intervals;
    if (checkIntervals)
      intervals = changedIntervals(*oldConfig, c, changedFlavor, m.beta);
    int endMask = m.annihilationMasks[c.group];
    int startMask = m.groups[c.group] & ~endMask;
    std::vector<Endpoint> ids;
    size_t oldStart = 0, oldEnd = 0;
    for (int f = 0; f < m.nf; ++f) {
      const auto &ev = c.events[f];
      if ((c.seam & (1 << f)) && (ev.size() / 2) % 2)
        sign = -sign;
      for (size_t j = 0; j < ev.size(); ++j) {
        double t = ev[j].first;
        bool creation = ev[j].second;
        if (!creation) {
          ends.emplace_back(f, t);
          if (!endMask)
            continue;
        }
        Row endpoint{f, t, {}, 0, 0.};
        if ((creation ? startMask : endMask) & (1 << f)) {
          double left = j ? ev[j - 1].first : 0.;
          double right = j + 1 < ev.size() ? ev[j + 1].first : m.beta;
          if (old && changedFlavor >= 0) {
            const auto &prior = creation ? old->rows : old->columns;
            size_t &cursor = creation ? oldStart : oldEnd;
            while (cursor < prior.size() &&
                   (prior[cursor].flavor < f || (prior[cursor].flavor == f && prior[cursor].time < t)))
              ++cursor;
            if (cursor < prior.size() && prior[cursor].flavor == f && prior[cursor].time == t) {
              const Row &cached = prior[cursor];
              bool independent = !(m.dep[f] & (1 << changedFlavor));
              if (!cached.panels.empty() && cached.panels.front().l == left &&
                  cached.panels.back().r == right &&
                  (independent ||
                   (checkIntervals && std::none_of(intervals.begin(), intervals.end(), [&](const auto &span) {
                      return left < span.second && right > span.first;
                    })))) {
                endpoint = cached;
                logabs += endpoint.logCorrection;
              }
            }
          }
          if (endpoint.panels.empty()) {
            const Timeline &path = localAction ? componentPaths[m.componentOf[f]] : fullPath;
            makePanels(endpoint, left, right, m, c, path, logabs, creation);
          }
        }
        if (creation)
          ids.emplace_back(f, endpoint.panels.empty() ? t : endpoint.panels.front().l);
        (creation ? rows : columns).push_back(std::move(endpoint));
      }
    }
    logLocal = logabs;
    int n = rows.size();
    if (!n)
      return;
    std::vector<int> ir(n, -1), ic(n, -1);
    if (old) {
      size_t j = 0;
      for (int i = 0; i < n; ++i) {
        while (j < old->rows.size()) {
          auto &r = old->rows[j];
          Endpoint key{r.flavor, r.panels.empty() ? r.time : r.panels.front().l};
          if (key >= ids[i]) {
            if (key == ids[i] && rows[i] == r) {
              ir[i] = j;
              rows[i].reconstructionDepth = r.reconstructionDepth;
            }
            break;
          }
          ++j;
        }
      }
      j = 0;
      for (int i = 0; i < n; ++i) {
        while (j < old->ends.size() && old->ends[j] < ends[i])
          ++j;
        if (j < old->ends.size() && old->ends[j] == ends[i] && (!endMask || columns[i] == old->columns[j]))
          ic[i] = j;
      }
    }
    // Moving an auxiliary time inside an already integrated interval can
    // leave every normalized row and column identical in canonical order.
    // Only live proposals may borrow the determinant; the local action and
    // seam sign above belong to the new configuration.
    if (spareMatrix && old && oldConfig && changedFlavor >= 0 && !reference && int(old->rows.size()) == n) {
      sameMatrix = true;
      for (int i = 0; i < n; ++i) {
        if (ir[i] != i || ic[i] != i) {
          sameMatrix = false;
          break;
        }
      }
      if (sameMatrix) {
        logdet = old->logdet;
        detsign = old->detsign;
        sign *= detsign;
        logabs += logdet;
        return;
      }
    }
    GapPartition gap;
    bool possibleShift = false;
    if (old && !reference && old->rows.size() >= 48 && old->updates < refreshInterval) {
      int oldSize = old->rows.size();
      int nr = std::count(ir.begin(), ir.end(), -1), nc = std::count(ic.begin(), ic.end(), -1);
      const bool singleFlavor = changedFlavor >= 0 && oldConfig && c.group == oldConfig->group;
      possibleShift = !endMask && singleFlavor && oldSize == n && nr == 2 && nc == 1;
      bool removal = oldSize == n + 1, insertion = oldSize + 1 == n;
      if (singleFlavor && ((removal && nr == 1 && nc == 0) || (insertion && nr == 2 && nc == 1)))
        gap = GapPartition::find(removal, old->rows, rows, old->ends, ends, ir, ic);
      bool cofactorShape = (removal && nc == 0 && nr <= 1) || (oldSize == n && nr + nc == 1);
      if (screen && cofactorShape && !old->inverse.empty()) {
        double logCut = loguMinusQ + old->logLocal - logLocal;
        // An extreme cutoff or an unreliable cached inverse is inconclusive.
        // Never invert a matrix solely to try a cheap rejection.
        if (logCut > -700. && logCut < 700.) {
          double error = old->screeningInverseError(), cutoff = std::exp(logCut);
          if (std::isfinite(error)) {
            if (gap.kind == GapPartition::merge) {
              ++screen->mergeTried;
              earlyRejected = rejectMergedGap(gap, old->inverse, oldSize, error, cutoff);
              screen->mergeRejected += earlyRejected;
            } else {
              earlyRejected = rejectByCofactors(m, rows, ends, columns, ir, ic, oldSize, old->inverse, error,
                                                cutoff, *screen);
              screen->cofactorRejected += earlyRejected;
            }
            if (earlyRejected)
              return; // trial is discarded; sign and logabs are not a trial weight
          }
        }
      }
    }
    // Repeated subtraction/division during a long sequence of splits
    // could amplify old entry errors. After eight reconstructions along a
    // row's ancestry, refresh its changed entries directly from the spline.
    if (gap.kind != GapPartition::none) {
      bool joining = gap.kind == GapPartition::merge;
      int fromDepth =
          joining ? std::max(old->rows[gap.left].reconstructionDepth, old->rows[gap.right].reconstructionDepth)
                  : old->rows[gap.parent].reconstructionDepth;
      if (fromDepth >= 8) {
        gap.kind = GapPartition::none;
      } else {
        int derived = joining ? gap.parent : (gap.leftMass < gap.rightMass ? gap.right : gap.left);
        rows[derived].reconstructionDepth = fromDepth + 1;
      }
    }
    // A local proposal normally leaves long consecutive runs of rows intact.
    // Compute each run once and reuse it for every column with a matching end.
    std::vector<RowRun> runs;
    std::vector<int> changedRows;
    for (int i = 0; old && i < n;) {
      if (ir[i] < 0) {
        changedRows.push_back(i++);
        continue;
      }
      int first = i++;
      while (i < n && ir[i] == ir[first] + (i - first))
        ++i;
      runs.push_back({first, ir[first], i - first});
    }
    // Borrow storage only after the rejection bounds have been exhausted.
    // Unchanged entries can stay unwritten until a trial needs a complete matrix.
    if (spareMatrix)
      matrix.swap(*spareMatrix);
    matrix.resize(size_t(n) * n);
    // A low-rank ratio reads only changed rows and columns. A virtual
    // measurement partner, in contrast, needs its whole matrix on return.
    if (spareMatrix && old && !reference && n >= 48 && old->rows.size() >= 48 &&
        old->updates < refreshInterval && !runs.empty()) {
      deferredRows.swap(runs);
      deferredColumns = ic;
      alignedMatrix = int(old->rows.size()) == n;
      if (alignedMatrix) {
        for (const RowRun &run : deferredRows)
          if (run.first != run.oldFirst)
            alignedMatrix = false;
        for (int j = 0; j < n; ++j)
          if (ic[j] >= 0 && ic[j] != j)
            alignedMatrix = false;
      }
    }
    ShiftedBoundary shift;
    if (possibleShift && shift.find(old->rows, rows, old->ends, ends, ir, ic, changedRows)) {
      shift.assemble(m, rows, ends, old->matrix, matrix, deferredRows.empty());
      if (!old->inverse.empty()) {
        const double error = old->screeningInverseError();
        if (std::isfinite(error)) {
          std::unique_ptr<BoundaryUpdate> update(new BoundaryUpdate);
          if (update->ratio(shift, old->matrix, old->inverse, matrix, n, error)) {
            detsign = old->detsign * (update->det < 0. ? -1 : 1);
            logdet = old->logdet + std::log(std::abs(update->det));
            sign *= detsign;
            logabs += logdet;
            updates = old->updates + 1;
            pendingBoundary = std::move(update);
            return;
          }
        }
      }
    } else {
      for (int j = 0; j < n; ++j) {
        double *column = matrix.data() + size_t(n) * j;
        int g = ends[j].first;
        auto fill = [&](int i) {
          int f = rows[i].flavor;
          if (endMask) {
            column[i] = signedEntry(m, rows[i], columns[j], m.beta, m.beta);
            return;
          }
          column[i] = m.block[f] == m.block[g] ? rows[i].entry(m.bath[f * m.nf + g], ends[j].second, m.beta) : 0.;
        };
        if (ic[j] < 0) {
          for (int i = 0; i < n; ++i)
            fill(i);
        } else {
          const double *oldColumn = old->matrix.data() + old->rows.size() * ic[j];
          for (const RowRun &run : runs)
            std::copy_n(oldColumn + run.oldFirst, run.length, column + run.first);
          if (gap.kind == GapPartition::merge) {
            // On surviving columns the parent is a convex sum of its children.
            column[gap.parent] = gap.leftMass * oldColumn[gap.left] + gap.rightMass * oldColumn[gap.right];
          } else if (gap.kind == GapPartition::split) {
            // Integrate the lighter child, then solve the same identity for
            // the heavier one. Its mass is >= 1/2, even if one gap is tiny.
            bool leftIsLight = gap.leftMass < gap.rightMass;
            int light = leftIsLight ? gap.left : gap.right, heavy = leftIsLight ? gap.right : gap.left;
            double wl = leftIsLight ? gap.leftMass : gap.rightMass,
                   wh = leftIsLight ? gap.rightMass : gap.leftMass;
            fill(light);
            column[heavy] = (oldColumn[gap.parent] - wl * column[light]) / wh;
          } else {
            for (int i : changedRows)
              fill(i);
          }
        }
      }
    }
    // A true tiling has only one independent border in the parent/difference basis.
    if (gap.kind != GapPartition::none && gap.parent == gap.left && gap.right == gap.left + 1 &&
        !old->inverse.empty()) {
      const double error = old->screeningInverseError();
      if (std::isfinite(error)) {
        std::unique_ptr<GapUpdate> update(new GapUpdate);
        int ratioSign;
        double logRatio;
        if (update->ratio(gap, old->inverse, old->rows.size(), matrix, error, ratioSign, logRatio)) {
          detsign = old->detsign * ratioSign;
          logdet = old->logdet + logRatio;
          sign *= detsign;
          logabs += logdet;
          updates = old->updates + 1;
          pendingGap = std::move(update);
          return;
        }
      }
    }
    if (old && !reference && n >= 48 && old->rows.size() >= 48 && old->updates < refreshInterval) {
      if (old->rows.size() != rows.size() && !old->inverse.empty()) {
        double error = old->screeningInverseError();
        if (std::isfinite(error)) {
          std::unique_ptr<BorderUpdate> border(new BorderUpdate);
          if (border->ratio(old->rows.size(), ir, ic, matrix, old->inverse, error)) {
            detsign = old->detsign * border->sign;
            logdet = old->logdet + border->logdet;
            sign *= detsign;
            logabs += logdet;
            updates = old->updates + 1;
            pendingBorder = std::move(border);
            return;
          }
        }
      }
      std::unique_ptr<Update> update(new Update(old->rows.size(), ir, ic));
      // At large order a full factorization is expensive enough to justify
      // more changed rows/columns. Keep the existing crossover for small baths.
      const int maxUpdateRank = n >= 512 ? 12 : 8;
      if (update->r <= maxUpdateRank) {
        old->invert();
        if (update->ratio(old->matrix, old->inverse, matrix)) {
          logdet = old->logdet + update->logdet;
          detsign = old->detsign * update->sign;
          logabs += logdet;
          sign *= detsign;
          updates = old->updates + 1;
          pending = std::move(update);
          return;
        }
      }
    }
    if (old)
      completeMatrix(*old); // a dense fallback reads every entry
    factorize(sign);
  }

  // The determinant and inverse belong to the same assembled hybridization matrix.
  // A dense trial and a periodic refresh use exactly the same pivot/sign convention.
  void factorize(int localSign) {
    int n = rows.size();
    updates = 0;
    inverseError = -1.;
    inverse.clear();
    detsign = 1;
    logdet = 0.;
    lu = matrix;
    piv.resize(n);
    int info = 0;
    FNAME(dgetrf)(&n, &n, lu.data(), &n, piv.data(), &info);
    require(info >= 0, "LAPACK factorization failed");
    if (info > 0) {
      logabs = -std::numeric_limits<double>::infinity();
      sign = 0;
      return;
    }
    for (int i = 0; i < n; ++i) {
      double d = lu[i + n * i];
      if ((d < 0) != (piv[i] != i + 1))
        detsign = -detsign;
      logdet += std::log(std::abs(d));
    }
    logabs = logLocal + logdet;
    sign = localSign * detsign;
    require(std::isfinite(logabs), "nonfinite marginal weight");
  }
  // Commit low-rank updates only for the live Metropolis walk. Temporary
  // measurement partners use commitUpdate and cannot advance the walker's age.
  bool acceptMove(Weight &old, double logu, double logq, std::vector<double> &spareInverse) {
    auto passes = [&]() { return sign && logu < logabs - old.logabs + logq; };
    if (earlyRejected || !passes())
      return false;
    if (sameMatrix) {
      matrix.swap(old.matrix);
      inverse.swap(old.inverse);
      lu.swap(old.lu);
      piv.swap(old.piv);
      columnNorms.swap(old.columnNorms);
      inverseError = old.inverseError;
      updates = old.updates; // the inverse has undergone no new update
      return true;
    }
    if (!updates)
      return true; // dense trial or empty matrix
    if (updates < refreshInterval) {
      finishAcceptedMatrix(old);
      // Each low-rank kernel overwrites the whole result. Preserve the spare's
      // size as well as its capacity so resize initializes only new elements.
      inverse.swap(spareInverse);
      commitUpdate(old);
      return true;
    }
    // Refresh this candidate once, after its low-rank ratio passes. A fresh
    // determinant can resolve a borderline draw or reveal a singular matrix.
    // Use the original draw, and leave the old walker intact on rejection.
    completeMatrix(old);
    factorize(sign * detsign); // extract the local sign before replacing the determinant
    if (!passes())
      return false;
    pending.reset();
    pendingBorder.reset();
    pendingGap.reset();
    pendingBoundary.reset();
    invert();
    return true;
  }
  void invert() {
    int n = rows.size();
    if (!inverse.empty() || !n)
      return;
    // The LU factors are kept because a measurement can release a temporary
    // inverse and request it again. Ask the linked LAPACK for its workspace.
    inverse = lu;
    int info, lwork = -1;
    double optimum;
    FNAME(dgetri)(&n, inverse.data(), &n, piv.data(), &optimum, &lwork, &info);
    require(info == 0 && optimum >= n && optimum <= std::numeric_limits<int>::max(),
            "invalid LAPACK inverse workspace");
    lwork = int(optimum);
    static thread_local std::vector<double> work;
    work.resize(lwork);
    FNAME(dgetri)(&n, inverse.data(), &n, piv.data(), work.data(), &lwork, &info);
    require(info == 0, "inverting marginal hybridization matrix failed");
  }
};
inline double circularDistance(double from, double to, double b) {
  return to > from ? to - from : b - from + to;
}
// q(reverse)/q(forward) is returned in log form. The first endpoint is
// uniform; its occupation fixes its type. Its partner lies before the next
// event of this flavor. Each removable oriented arc has probability 1/(2k).
template <class RNG> bool propose(Config &c, const Model &m, RNG &rng, int &type, double &logq, int &changedFlavor) {
  logq = 0.;
  int f = int(rng() * m.nf);
  changedFlavor = f;
  auto &e = c.events[f];
  int n = e.size();
  double u = rng();
  if (u < .025 && m.groups.size() > 1) {
    type = 4;
    changedFlavor = -1;
    c.group = (c.group + 1 + int(rng() * (m.groups.size() - 1))) % m.groups.size();
    return true;
  }
  if (u < .05) {
    type = 3;
    if (n)
      return false;
    c.seam ^= 1 << f;
    return true;
  }
  if (rng() < common::PChangeOrder) {
    if (rng() < .5) {
      type = 0;
      double t = rng() * m.beta;
      int j = std::lower_bound(e.begin(), e.end(), Event{t, false}) - e.begin();
      bool start = n ? (j < n ? e[j].second : e[0].second) : !(c.seam & (1 << f));
      double len = n ? circularDistance(t, e[j % n].first, m.beta) : m.beta;
      double te = std::fmod(t + len * rng(), m.beta);
      if (t == te || t == 0 || te == 0 || (n && (e[j % n].first == t || e[j % n].first == te)))
        return false;
      e.insert(e.begin() + j, {t, start});
      e.insert(std::lower_bound(e.begin(), e.end(), Event{te, !start}), {te, !start});
      logq = std::log(m.beta * len / (n + 2));
    } else {
      type = 1;
      if (!n)
        return false;
      int j = int(rng() * n), k = (j + 1) % n;
      double len = n == 2 ? m.beta : circularDistance(e[j].first, e[(j + 2) % n].first, m.beta);
      logq = std::log(n / (m.beta * len));
      if (n == 2)
        c.setSeam(f, !e[j].second);
      e.erase(e.begin() + std::max(j, k));
      e.erase(e.begin() + std::min(j, k));
    }
  } else {
    type = 2;
    if (!n)
      return false;
    int j = int(rng() * n);
    double l = e[(j + n - 1) % n].first, h = e[(j + 1) % n].first;
    double t = std::fmod(l + circularDistance(l, h, m.beta) * rng(), m.beta);
    if (t == 0 || t == l || t == h)
      return false;
    bool start = e[j].second;
    e.erase(e.begin() + j);
    e.insert(std::lower_bound(e.begin(), e.end(), Event{t, start}), {t, start});
  }
  if (!e.empty())
    c.setSeam(f, !e.front().second);
  return true;
}
} // namespace integrated_segment
