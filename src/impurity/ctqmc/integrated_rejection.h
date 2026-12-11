// Rejection tests for the integrated segment sampler. Included after Model
// and Endpoint in integrated_segment.h. See INTEGRATED_SEGMENT.md for the
// determinant identities, proposal threshold, and numerical safeguards.
#pragma once
namespace integrated_segment {
struct RejectionCounts {
  long long mergeTried = 0, mergeRejected = 0;
  long long cofactorTried = 0, cofactorRejected = 0, afterRefinement = 0;
};

// Matches map each trial index to an unchanged old index or -1. Removing
// unmatched entries leaves a strictly increasing sequence (flavor/time order).
inline std::vector<int> unmatchedOld(const std::vector<int> &matches, int oldSize) {
  std::vector<int> missing;
  int next = 0;
  for (int match : matches) {
    if (match < 0)
      continue;
    while (next < match)
      missing.push_back(next++);
    ++next;
  }
  while (next < oldSize)
    missing.push_back(next++);
  return missing;
}

struct GapPartition {
  enum Kind { none, merge, split } kind = none;
  int parent = -1, left = -1, right = -1, boundary = -1;
  double leftMass = 0., rightMass = 0.;

  static double probabilityMass(const Row &whole, double l, double h) {
    double total = 0.;
    for (const Panel &panel : whole.panels) {
      double a = std::max(l, panel.l), b = std::min(h, panel.r);
      if (a < b)
        total += panel.peak(a, b) * mass(b - a, panel.a);
    }
    return total;
  }

  // The birth/death changes events of only one flavor. That flavor cannot
  // change its own energy slope. If the intervals tile the same gap, each
  // child's probability density is the parent's density conditioned on
  // that child. Checking the three boundaries also excludes seam changes.
  static GapPartition find(bool removing, const std::vector<Row> &oldRows, const std::vector<Row> &newRows,
                           const std::vector<Endpoint> &oldEnds, const std::vector<Endpoint> &newEnds,
                           const std::vector<int> &rowMatch, const std::vector<int> &colMatch) {
    GapPartition gap;
    std::vector<int> oldLost = unmatchedOld(rowMatch, oldRows.size()), newLost;
    for (int i = 0; i < int(rowMatch.size()); ++i)
      if (rowMatch[i] < 0)
        newLost.push_back(i);
    const auto &two = removing ? oldLost : newLost; // two rows on the split side
    const auto &single = removing ? newLost : oldLost;
    if (two.size() != 2 || single.size() != 1 || two[1] != two[0] + 1)
      return gap;
    if (removing) {
      auto lostEnds = unmatchedOld(colMatch, oldEnds.size());
      if (lostEnds.size() != 1)
        return gap;
      gap.boundary = lostEnds[0];
    } else {
      gap.boundary = std::find(colMatch.begin(), colMatch.end(), -1) - colMatch.begin();
    }
    gap.parent = single[0];
    gap.left = two[0];
    gap.right = two[1];
    const Row &whole = (removing ? newRows : oldRows)[gap.parent];
    const auto &children = removing ? oldRows : newRows;
    const Row &left = children[gap.left], &right = children[gap.right];
    const auto &end = (removing ? oldEnds : newEnds)[gap.boundary];
    if (whole.flavor != end.first || left.flavor != whole.flavor || right.flavor != whole.flavor ||
        whole.panels.empty() || left.panels.empty() || right.panels.empty())
      return gap;
    double l = whole.panels.front().l, h = whole.panels.back().r, cut = end.second;
    if (l != left.panels.front().l || cut != left.panels.back().r || cut != right.panels.front().l ||
        h != right.panels.back().r)
      return gap;
    gap.leftMass = probabilityMass(whole, l, cut);
    gap.rightMass = probabilityMass(whole, cut, h);
    if (std::abs(gap.leftMass + gap.rightMass - 1.) < 5e-13)
      gap.kind = removing ? merge : split;
    return gap;
  }
};

// The threshold is u * (q_forward/q_reverse) * local_old/local_new.
// All tests compare to the SAME uniform draw used by ordinary Metropolis.
// Only reject strictly below threshold, with slack for inverse updates,
// cancellation of cofactor products, and summing/integrating row entries.
inline bool belowCutoff(double upper, double scale, double inverseSlack, double cutoff) {
  double padded = upper + 1e-7 * (1. + scale) + inverseSlack;
  return std::isfinite(padded) && padded < cutoff;
}

inline bool rejectMergedGap(const GapPartition &gap, const std::vector<double> &inverse, int order,
                            double inverseError, double cutoff) {
  // Expanding the merged row gives two complementary minors of the old
  // matrix. Dropping opposite children gives opposite cofactor parities
  // (the children occupy adjacent rows of their flavor). The common sign
  // disappears in |det(new)/det(old)|. B[j,i] is inv[j + order*i].
  double left = gap.leftMass * inverse[gap.boundary + order * gap.right];
  double right = gap.rightMass * inverse[gap.boundary + order * gap.left];
  return belowCutoff(std::abs(left - right), std::abs(left) + std::abs(right),
                     (gap.leftMass + gap.rightMass) * inverseError, cutoff);
}

inline Spline::Range entryEnvelope(const Row &row, const Spline &spline, double end, double beta) {
  if (row.panels.empty()) {
    double v = row.entry(spline, end, beta);
    return Spline::Range(v, v);
  }
  // The row density is positive and normalized. Across t=end the bath
  // changes sign and argument. Enclose both one-sided limits BEFORE taking
  // their union; using the ordinary spline range across the seam is wrong.
  double l = row.panels.front().l, h = row.panels.back().r;
  Spline::Range result;
  if (l < end) {
    auto negative = spline.envelope(l - end + beta, std::min(h, end) - end + beta);
    result.include(Spline::Range(-negative.high, -negative.low));
  }
  if (h > end)
    result.include(spline.envelope(std::max(l, end) - end, h - end));
  return result;
}

// Handle one changed row, one changed column, or one deletion with at most
// one rewritten surviving row. A determinant is linear in that row/column.
// Compute an interval for its cofactor expansion BEFORE building the trial.
inline bool rejectByCofactors(const Model &model, const std::vector<Row> &rows,
                              const std::vector<Endpoint> &ends, const std::vector<Row> &columns,
                              const std::vector<int> &rowMatch, const std::vector<int> &colMatch, int oldSize,
                              const std::vector<double> &inverse, double inverseError, double cutoff,
                              RejectionCounts &counts) {
  int n = rows.size();
  bool removing = oldSize == n + 1;
  auto oldRows = unmatchedOld(rowMatch, oldSize), oldCols = unmatchedOld(colMatch, oldSize);
  auto B = [&](int col, int row) { return inverse[col + oldSize * row]; };
  ++counts.cofactorTried;
  if (removing && oldRows.size() == 1) {
    // Ordinary single row/column deletion: Jacobi's complementary minor.
    double ratio = std::abs(B(oldCols[0], oldRows[0]));
    return belowCutoff(ratio, ratio, inverseError, cutoff);
  }
  bool changingRow = !oldRows.empty();
  int trialRow = std::find(rowMatch.begin(), rowMatch.end(), -1) - rowMatch.begin();
  int trialCol = std::find(colMatch.begin(), colMatch.end(), -1) - colMatch.begin();
  struct Term {
    int row, col;
    double coefficient, low, high;
    double width() const { return high - low; }
  };
  std::vector<Term> terms;
  terms.reserve(n);
  double lo = 0., hi = 0., scale = 0., inverseSlack = 0.;
  for (int p = 0; p < n; ++p) {
    int i = changingRow ? trialRow : p, j = changingRow ? p : trialCol;
    const Row &row = rows[i];
    int f = row.flavor, g = ends[j].first;
    const Spline &spline = model.bath[f * model.nf + g];
    if (model.block[f] != model.block[g] || spline.exactlyZero)
      continue;
    double coeff, coeffScale, coeffError = inverseError;
    if (removing) {
      // Expansion along the replacement row leaves two deleted rows and
      // two deleted columns of the original matrix. Jacobi reduces each
      // minor to this signed 2x2 determinant of B, up to one global sign.
      double a = B(oldCols[0], oldRows[0]), b = B(colMatch[j], oldRows[1]);
      double c = B(oldCols[0], oldRows[1]), d = B(colMatch[j], oldRows[0]);
      coeff = a * b - c * d;
      coeffScale = std::abs(a * b) + std::abs(c * d);
      coeffError *= std::abs(a) + std::abs(b) + std::abs(c) + std::abs(d) + 2. * inverseError;
    } else {
      coeff = changingRow ? B(colMatch[j], oldRows[0]) : B(oldCols[0], rowMatch[i]);
      coeffScale = std::abs(coeff);
    }
    Spline::Range v;
    if (columns.empty() || columns[j].panels.empty()) {
      v = entryEnvelope(row, spline, ends[j].second, model.beta);
    } else {
      // Both time densities are positive. Enclose the entire difference
      // of their supports, splitting the lag interval at the fermionic wrap.
      const Row &end = columns[j];
      double lo = (row.panels.empty() ? row.time : row.panels.front().l) - end.panels.back().r;
      double hi = (row.panels.empty() ? row.time : row.panels.back().r) - end.panels.front().l;
      if (lo < 0.) {
        auto neg = spline.envelope(lo + model.beta, std::min(0., hi) + model.beta);
        v.include(Spline::Range(-neg.high, -neg.low));
      }
      if (hi > 0.)
        v.include(spline.envelope(std::max(lo, 0.), hi));
    }
    double low = coeff * v.low, high = coeff * v.high;
    if (coeff < 0.)
      std::swap(low, high);
    if (!std::isfinite(low) || !std::isfinite(high) || !(low <= high))
      return false;
    lo += low;
    hi += high;
    scale += coeffScale * v.magnitude();
    inverseSlack += coeffError * v.magnitude();
    if (low < high)
      terms.push_back({i, j, coeff, low, high});
  }
  auto excludesAcceptance = [&]() {
    return lo <= hi && belowCutoff(std::max(std::abs(lo), std::abs(hi)), scale, inverseSlack, cutoff);
  };
  if (excludesAcceptance())
    return true;

  // Spend at most eight full row-entry integrals on proof. Tighten the
  // largest contribution intervals first. An inconclusive result simply
  // returns control to the existing determinant update with the same draw.
  size_t limit = std::min<size_t>(8, terms.size());
  std::partial_sort(terms.begin(), terms.begin() + limit, terms.end(),
                    [](const Term &a, const Term &b) { return a.width() > b.width(); });
  for (size_t k = 0; k < limit; ++k) {
    const Term &term = terms[k];
    const Row &row = rows[term.row];
    const auto &end = ends[term.col];
    double exact =
        term.coefficient *
        (columns.empty() ? row.entry(model.bath[row.flavor * model.nf + end.first], end.second, model.beta)
                         : signedEntry(model, row, columns[term.col], model.beta, model.beta));
    if (!std::isfinite(exact) || exact < term.low || exact > term.high)
      return false;
    lo += exact - term.low;
    hi += exact - term.high;
    if (excludesAcceptance()) {
      ++counts.afterRefinement;
      return true;
    }
  }
  return false;
}
} // namespace integrated_segment
