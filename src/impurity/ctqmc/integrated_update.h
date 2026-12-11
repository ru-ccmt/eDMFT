// Determinant lemma for a changed set of rows/columns, including births and
// deaths. Pad the smaller matrix by an identity and permute it into alignment.
#pragma once
namespace integrated_segment {
struct Alignment {
  std::vector<int> slot, changed;
  int parity = 1;
  Alignment(const std::vector<int> &matches, int size) : slot(size, -1) {
    std::vector<bool> used(size);
    for (int i = 0; i < int(matches.size()); ++i)
      if (matches[i] >= 0) {
        slot[i] = matches[i];
        used[slot[i]] = true;
      }
    int next = 0;
    for (int i = 0; i < size; ++i)
      if (slot[i] < 0) {
        while (used[next])
          ++next;
        slot[i] = next++;
        changed.push_back(i);
      }
    std::fill(used.begin(), used.end(), false);
    for (int i = 0; i < size; ++i)
      if (!used[i]) {
        int n = 0;
        for (int j = i; !used[j]; j = slot[j]) {
          used[j] = true;
          ++n;
        }
        if (n % 2 == 0)
          parity = -parity;
      }
  }
};
struct Update {
  int oldN, newN, n, r;
  Alignment row, col;
  std::vector<double> x, vt, small, y, inv;
  std::vector<int> piv;
  int sign = 1;
  double logdet = 0;
  Update(int oldOrder, const std::vector<int> &ir, const std::vector<int> &ic)
      : oldN(oldOrder), newN(ir.size()), n(std::max(oldN, newN)), row(ir, n), col(ic, n) {
    r = row.changed.size() + col.changed.size();
  }
  bool ratio(const std::vector<double> &old, const std::vector<double> &oldInv,
             const std::vector<double> &trial) {
    sign = row.parity * col.parity;
    if (!r)
      return true;
    const int nr = row.changed.size(), nc = col.changed.size();
    const double one = 1., zero = 0.;
    auto delta = [&](int i, int j) {
      int a = row.slot[i], b = col.slot[j];
      double v = i < newN && j < newN ? trial[i + newN * j] : double(i == j);
      return v - (a < oldN && b < oldN ? old[a + oldN * b] : double(a == b));
    };
    x.assign(n * r, 0.);
    vt.assign(r * n, 0.);
    for (int p = 0; p < nr; ++p) {
      int i = row.changed[p], a = row.slot[i];
      if (a < oldN)
        std::copy_n(&oldInv[oldN * a], oldN, &x[n * p]);
      else
        x[a + n * p] = 1.;
      for (int j = 0; j < n; ++j)
        vt[p + r * col.slot[j]] = delta(i, j);
    }
    if (nc) {
      std::vector<bool> skip(n);
      for (int i : row.changed)
        skip[i] = true;
      std::vector<double> u(n * nc, 0.);
      for (int p = 0; p < nc; ++p) {
        int j = col.changed[p];
        vt[nr + p + r * col.slot[j]] = 1.;
        for (int i = 0; i < n; ++i)
          if (!skip[i])
            u[row.slot[i] + n * p] = delta(i, j);
      }
      FNAME(dgemm)("N", "N", &oldN, &nc, &oldN, &one, oldInv.data(), &oldN, u.data(), &n, &zero, &x[n * nr],
                   &n);
      for (int p = 0; p < nc; ++p)
        for (int i = oldN; i < n; ++i)
          x[i + n * (nr + p)] = u[i + n * p];
    }
    small.resize(r * r);
    piv.resize(r);
    FNAME(dgemm)("N", "N", &r, &r, &n, &one, vt.data(), &r, x.data(), &n, &zero, small.data(), &r);
    double scale = 1.;
    for (int p = 0; p < r; ++p)
      small[p + p * r] += 1.;
    for (double v : small)
      scale = std::max(scale, std::abs(v));
    int info;
    FNAME(dgetrf)(&r, &r, small.data(), &r, piv.data(), &info);
    if (info != 0)
      return false;
    for (int i = 0; i < r; ++i) {
      double d = small[i + i * r];
      if (!(std::abs(d) > 1e-10 * scale) || !std::isfinite(d))
        return false;
      if ((d < 0) != (piv[i] != i + 1))
        sign = -sign;
      logdet += std::log(std::abs(d));
    }
    return true;
  }
  void commit(const std::vector<double> &original, std::vector<double> &dest) {
    const double one = 1., zero = 0., minus = -1.;
    inv.assign(n * n, 0.);
    for (int j = 0; j < oldN; ++j)
      std::copy_n(&original[j * oldN], oldN, &inv[j * n]);
    for (int i = oldN; i < n; ++i)
      inv[i + i * n] = 1.;
    if (r) {
      y.resize(r * n);
      FNAME(dgemm)("N", "N", &r, &n, &n, &one, vt.data(), &r, inv.data(), &n, &zero, y.data(), &r);
      int info;
      FNAME(dgetrs)("N", &r, &n, small.data(), &r, piv.data(), y.data(), &r, &info);
      require(info == 0, "low-rank inverse update failed");
      FNAME(dgemm)("N", "N", &n, &n, &r, &minus, x.data(), &n, y.data(), &r, &one, inv.data(), &n);
    }
    dest.resize(newN * newN);
    for (int i = 0; i < newN; ++i)
      for (int j = 0; j < newN; ++j)
        dest[j + newN * i] = inv[col.slot[j] + n * row.slot[i]];
  }
};
} // namespace integrated_segment
