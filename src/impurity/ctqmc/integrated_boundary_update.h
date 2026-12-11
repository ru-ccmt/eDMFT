// Change of partition of an integrated row at fixed order.
#pragma once
namespace integrated_segment {
// Moving an interior annihilation time repartitions the same parent interval.
// Endpoints are stored in canonical order. Both children must remain on the
// same side of the thermal seam and every other column must still be aligned.
struct ShiftedBoundary {
  int left = -1, right = -1, boundary = -1, light = -1, heavy = -1;
  double oldLeft, oldRight, newLeft, newRight, lightMass, heavyMass;

  static std::pair<double, double> masses(const Row &left, const Row &right) {
    // Continuity fixes u*p_left(cut) = v*p_right(cut). Evaluate the two
    // densities in the log domain so a strongly polarized row is safe.
    const Panel &last = left.panels.back();
    const double logL = last.logleft + last.a * (last.r - last.l), logR = right.panels.front().logleft;
    const double high = std::max(logL, logR), u = std::exp(logR - high), v = std::exp(logL - high);
    return {u / (u + v), v / (u + v)};
  }
  bool find(const std::vector<Row> &prior, std::vector<Row> &next, const std::vector<Endpoint> &priorEnds,
            const std::vector<Endpoint> &nextEnds, const std::vector<int> &rows, const std::vector<int> &cols,
            const std::vector<int> &changed) {
    if (changed.size() != 2 || changed[1] != changed[0] + 1)
      return false;
    const int L = changed[0], R = changed[1];
    if ((L > 0 && rows[L - 1] != L - 1) || (R + 1 < int(rows.size()) && rows[R + 1] != R + 1))
      return false;
    const Row &ol = prior[L], &orr = prior[R], &nl = next[L], &nr = next[R];
    if (ol.panels.empty() || orr.panels.empty() || nl.panels.empty() || nr.panels.empty() ||
        ol.flavor != orr.flavor || ol.flavor != nl.flavor || ol.flavor != nr.flavor ||
        std::max(ol.reconstructionDepth, orr.reconstructionDepth) >= 8)
      return false;
    const int b = std::find(cols.begin(), cols.end(), -1) - cols.begin();
    if (b == int(cols.size()) || (b > 0 && cols[b - 1] != b - 1) ||
        (b + 1 < int(cols.size()) && cols[b + 1] != b + 1) || ol.flavor != nextEnds[b].first ||
        ol.flavor != priorEnds[b].first || ol.panels.front().l != nl.panels.front().l ||
        orr.panels.back().r != nr.panels.back().r || ol.panels.back().r != priorEnds[b].second ||
        orr.panels.front().l != priorEnds[b].second || nl.panels.back().r != nextEnds[b].second ||
        nr.panels.front().l != nextEnds[b].second)
      return false;
    auto before = masses(ol, orr), after = masses(nl, nr);
    if (!std::isfinite(before.first + before.second + after.first + after.second))
      return false;
    left = L;
    right = R;
    boundary = b;
    oldLeft = before.first;
    oldRight = before.second;
    newLeft = after.first;
    newRight = after.second;
    bool leftLight = newLeft < newRight;
    light = leftLight ? L : R;
    heavy = leftLight ? R : L;
    lightMass = leftLight ? newLeft : newRight;
    heavyMass = leftLight ? newRight : newLeft;
    next[heavy].reconstructionDepth = 1 + std::max(ol.reconstructionDepth, orr.reconstructionDepth);
    return true;
  }
  void assemble(const Model &m, const std::vector<Row> &rows, const std::vector<Endpoint> &ends,
                const std::vector<double> &oldMatrix, std::vector<double> &matrix) const {
    const int n = rows.size();
    // All retained rows and columns keep their indices. Copy the dense block
    // once, then overwrite both affected rows and the entire moved column.
    matrix = oldMatrix;
    const Row &direct = rows[light];
    for (int j = 0; j < n; ++j) {
      const int g = ends[j].first;
      double *col = matrix.data() + size_t(n) * j;
      if (j == boundary) {
        for (int i = 0; i < n; ++i) {
          const int f = rows[i].flavor;
          col[i] =
              m.block[f] == m.block[g] ? rows[i].entry(m.bath[f * m.nf + g], ends[j].second, m.beta) : 0.;
        }
      } else {
        const double parent = oldLeft * col[left] + oldRight * col[right];
        col[light] = m.block[direct.flavor] == m.block[g]
                         ? direct.entry(m.bath[direct.flavor * m.nf + g], ends[j].second, m.beta)
                         : 0.;
        col[heavy] = (parent - lightMass * col[light]) / heavyMass;
      }
    }
  }
};
// The old and new child pairs have the same weighted parent on retained columns.
// Shear the old pair by adding alpha*(R-L) to both rows (unit determinant).
// Their new weighted sum now equals the old parent. The only remaining changes
// are the difference row and the boundary column: a rank-two perturbation.
struct BoundaryUpdate {
  ShiftedBoundary s;
  std::vector<double> x, y, w;
  double alpha, k00, k01, k10, k11, det;

  bool ratio(const ShiftedBoundary &cut, const std::vector<double> &D, const std::vector<double> &B,
             const std::vector<double> &next, int n, double error) {
    s = cut;
    const int L = s.left, R = s.right, b = s.boundary;
    alpha = s.oldRight - s.newRight;
    // B is the old inverse, C is the inverse after the shear. Factoring
    // the two changes as U V^T gives C U = [x,y] and V^T = [w^T; e_b^T].
    // z is the column change mapped back through the inverse shear.
    std::vector<double> z(n);
    x.resize(n);
    y.resize(n);
    w.resize(n);
    const double *oldCol = D.data() + size_t(n) * b, *newCol = next.data() + size_t(n) * b;
    const double delta = alpha * (newCol[R] - newCol[L]);
    const double *BL = B.data() + size_t(n) * L, *BR = B.data() + size_t(n) * R;
    double wNorm = 0., zNorm = 0.;
    for (int j = 0; j < n; ++j) {
      const size_t off = size_t(n) * j;
      w[j] = j == b ? 0. : (next[off + R] - next[off + L]) - (D[off + R] - D[off + L]);
      z[j] = newCol[j] - oldCol[j] - (j == L || j == R ? delta : 0.);
      x[j] = s.oldLeft * BR[j] - s.oldRight * BL[j];
      wNorm += std::abs(w[j]);
      zNorm += std::abs(z[j]);
    }
    int inc = 1;
    double one = 1., zero = 0.;
    FNAME(dgemv)("N", &n, &n, &one, B.data(), &n, z.data(), &inc, &zero, y.data(), &inc);
    // The matrix determinant lemma uses K = I + V^T C U.
    k00 = 1.;
    k01 = 0.;
    k10 = x[b];
    k11 = 1. + y[b];
    double scale00 = 1., scale01 = 0.;
    for (int j = 0; j < n; ++j) {
      const double wx = w[j] * x[j], wy = w[j] * y[j];
      k00 += wx;
      k01 += wy;
      scale00 += std::abs(wx);
      scale01 += std::abs(wy);
    }
    det = k00 * k11 - k01 * k10;
    // Propagate the old absolute inverse-error allowance through the four
    // contractions and then the 2x2 determinant. A small or uncertain result
    // is delegated to the existing general update or a full factorization.
    const double ex = error, ey = error * zNorm, ea = wNorm * ex, eb = wNorm * ey;
    const double margin =
        ea * std::abs(k11) + ey * std::abs(k00) + eb * std::abs(k10) + ex * std::abs(k01) + ea * ey + eb * ex;
    return std::isfinite(det) && std::abs(det) > 16. * margin + 1e-9 * (1. + scale00 * (1. + std::abs(k11)) +
                                                                        scale01 * std::abs(k10));
  }

  void commit(const std::vector<double> &B, int n, std::vector<double> &out) const {
    const int L = s.left, R = s.right, b = s.boundary;
    const double *BL = B.data() + size_t(n) * L, *BR = B.data() + size_t(n) * R;
    int inc = 1;
    double one = 1., zero = 0.;
    std::vector<double> wB(n);
    FNAME(dgemv)("T", &n, &n, &one, B.data(), &n, w.data(), &inc, &zero, wB.data(), &inc);
    // Woodbury gives B_new = C - [x,y] K^-1 [w^T C; e_b^T C].
    // The shear changes only columns L,R of B. Fold it into the same
    // streaming pass as the two outer products.
    const double shearW = alpha * (wB[L] + wB[R]), shearB = alpha * (BL[b] + BR[b]);
    out.resize(size_t(n) * n);
    for (int i = 0; i < n; ++i) {
      const double *src = B.data() + size_t(n) * i;
      double *dst = out.data() + size_t(n) * i;
      const int orient = (i == L) - (i == R);
      double a = wB[i] + orient * shearW, c = src[b] + orient * shearB;
      const double p = (k11 * a - k01 * c) / det, q = (k00 * c - k10 * a) / det;
      if (orient) {
        for (int j = 0; j < n; ++j)
          dst[j] = src[j] + orient * alpha * (BL[j] + BR[j]) - x[j] * p - y[j] * q;
      } else {
        for (int j = 0; j < n; ++j)
          dst[j] = src[j] - x[j] * p - y[j] * q;
      }
    }
  }
};
} // namespace integrated_segment
