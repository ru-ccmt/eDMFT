#pragma once

// Exact bordered update for one insertion or removal with changed spectator rows.
// Integration can change several rows even when only one segment is added.
namespace integrated_segment {
struct BorderUpdate {
  int oldSize, newSize, newRowCount, rank, boundaryColumn, sign;
  // In the equations below I denotes the common rows, J = lostRows and K = newRows.
  // B is the old inverse, D the trial matrix, b the added or removed column.
  // Storage passed to BLAS is column major. rhsRows maps a trial row to its
  // old row index, or encodes replacement index k as -(k+1).
  bool birth;
  double logdet;
  std::vector<int> rhsRows;
  std::vector<double> basis, replacement, smallInverse;
  static int trailingParity(const std::vector<int> &index, int size) {
    long long count = 0;
    for (int a = 0; a < int(index.size()); ++a)
      count += size - 1 - index[a] - (int(index.size()) - 1 - a);
    return count % 2 ? -1 : 1;
  }
  bool ratio(int oldOrder, const std::vector<int> &rowMatch, const std::vector<int> &colMatch,
             const std::vector<double> &D, const std::vector<double> &B, double inverseError) {
    oldSize = oldOrder;
    newSize = rowMatch.size();
    birth = newSize > oldSize;
    if (std::abs(oldSize - newSize) != 1)
      return false;
    std::vector<int> newRows;
    int previous = -1;
    for (int i = 0; i < newSize; ++i) {
      if (rowMatch[i] < 0)
        newRows.push_back(i);
      else {
        if (rowMatch[i] <= previous || rowMatch[i] >= oldSize)
          return false;
        previous = rowMatch[i];
      }
    }
    newRowCount = newRows.size();
    rank = birth ? newRowCount : newRowCount + 1;
    const int lostCount = birth ? rank - 1 : rank;
    // Larger borders use the existing general update or a fresh LU.
    if (rank <= 0 || rank > 24)
      return false;
    auto lostRows = unmatchedOld(rowMatch, oldSize);
    if (int(lostRows.size()) != lostCount)
      return false;
    if (birth) {
      auto it = std::find(colMatch.begin(), colMatch.end(), -1);
      if (it == colMatch.end())
        return false;
      boundaryColumn = it - colMatch.begin();
    } else {
      auto miss = unmatchedOld(colMatch, oldSize);
      if (miss.size() != 1)
        return false;
      boundaryColumn = miss.front();
    }
    for (int j = 0; j < newSize; ++j) {
      int expected =
          birth ? (j == boundaryColumn ? -1 : j - (j > boundaryColumn)) : j + (j >= boundaryColumn);
      if (colMatch[j] != expected)
        return false;
    }
    // Move J, K and the boundary to the end, retaining the fermionic permutation signs.
    sign = trailingParity(lostRows, oldSize) * trailingParity(newRows, newSize) *
           ((std::max(oldSize, newSize) - 1 - boundaryColumn) % 2 ? -1 : 1);
    rhsRows = rowMatch;
    for (int a = 0; a < newRowCount; ++a)
      rhsRows[newRows[a]] = -1 - a;
    const int stride = 1;
    const double one = 1., zero = 0., minusOne = -1.;
    basis.resize(size_t(oldSize) * rank);
    for (int a = 0; a < lostCount; ++a)
      std::copy_n(B.data() + size_t(oldSize) * lostRows[a], oldSize, basis.data() + size_t(oldSize) * a);
    const double *boundary = birth ? D.data() + size_t(newSize) * boundaryColumn : nullptr;
    double zNorm = 0.;
    if (birth) {
      std::vector<double> z(oldSize);
      for (int i = 0; i < newSize; ++i)
        if (rowMatch[i] >= 0) {
          z[rowMatch[i]] = boundary[i];
          zNorm += std::abs(boundary[i]);
        }
      FNAME(dgemv)("N", &oldSize, &oldSize, &minusOne, B.data(), &oldSize, z.data(), &stride, &zero,
                   basis.data() + size_t(oldSize) * lostCount, &stride);
    }
    // W (replacement) contains the replacement rows on old columns. On removal the
    // deleted column is padded with zero. X (basis) holds B[:,J] and, on a birth,
    // one extra column -B[:,I] z, where z is the new column on common rows.
    replacement.assign(size_t(newRowCount) * oldSize, 0.);
    std::vector<double> rowNorm(newRowCount);
    for (int j = 0; j < newSize; ++j)
      if (colMatch[j] >= 0) {
        const double *col = D.data() + size_t(newSize) * j;
        for (int a = 0; a < newRowCount; ++a) {
          replacement[a + size_t(newRowCount) * colMatch[j]] = col[newRows[a]];
          rowNorm[a] += std::abs(col[newRows[a]]);
        }
      }
    // Common rows are already satisfied. The remaining system is
    //   death: S = [W B[:,J]; B[b,J]]  (last equation sets x[b]=0)
    //   birth: S = [W B[:,J], d - W B[:,I] z], d = D[K,b].
    // det(S) with the above permutation signs is the signed ratio.
    std::vector<double> S(rank * rank, 0.);
    if (newRowCount)
      FNAME(dgemm)("N", "N", &newRowCount, &rank, &oldSize, &one, replacement.data(), &newRowCount,
                   basis.data(), &oldSize, &zero, S.data(), &rank);
    if (birth)
      for (int a = 0; a < newRowCount; ++a)
        S[a + rank * lostCount] += boundary[newRows[a]];
    else
      for (int k = 0; k < rank; ++k)
        S[newRowCount + rank * k] = basis[boundaryColumn + size_t(oldSize) * k];
    double scale = 0., errorBound = 0.;
    for (double v : S) {
      if (!std::isfinite(v))
        return false;
      scale = std::max(scale, std::abs(v));
    }
    // Bound the perturbation propagated from the cached old inverse into S.
    for (double norm : rowNorm)
      errorBound = std::max(errorBound, norm * inverseError * (lostCount + (birth ? zNorm : 0.)));
    if (!birth)
      errorBound = std::max(errorBound, rank * inverseError);
    smallInverse.resize(rank * rank);
    if (rank <= 2) {
      double det = rank == 1 ? S[0] : S[0] * S[3] - S[1] * S[2];
      if (!std::isfinite(det) || det == 0.)
        return false;
      if (det < 0.)
        sign = -sign;
      logdet = std::log(std::abs(det));
      if (rank == 1)
        smallInverse[0] = 1. / det;
      else {
        smallInverse[0] = S[3] / det;
        smallInverse[1] = -S[1] / det;
        smallInverse[2] = -S[2] / det;
        smallInverse[3] = S[0] / det;
      }
    } else {
      std::vector<int> piv(rank);
      int info;
      logdet = 0.;
      FNAME(dgetrf)(&rank, &rank, S.data(), &rank, piv.data(), &info);
      if (info != 0)
        return false;
      for (int i = 0; i < rank; ++i) {
        double v = S[i + rank * i];
        if (!std::isfinite(v) || v == 0.)
          return false;
        if ((v < 0.) != (piv[i] != i + 1))
          sign = -sign;
        logdet += std::log(std::abs(v));
        smallInverse[i + rank * i] = 1.;
      }
      FNAME(dgetrs)("N", &rank, &rank, S.data(), &rank, piv.data(), smallInverse.data(), &rank, &info);
      if (info != 0)
        return false;
    }
    double inverseNorm = 0.;
    for (int i = 0; i < rank; ++i) {
      double a = 0.;
      for (int j = 0; j < rank; ++j)
        a += std::abs(smallInverse[i + rank * j]);
      if (!std::isfinite(a))
        return false;
      inverseNorm = std::max(inverseNorm, a);
    }
    // Amplification of inverse uncertainty or severe small-system cancellation
    // makes this update unsafe; the caller then takes its usual fallback.
    return inverseNorm * (16. * errorBound + 1e-10 * (1. + rank * scale)) < 1.;
  }
  void commit(const std::vector<double> &B, std::vector<double> &dest) const {
    // Solve for each column of the new inverse. Its common-row part is
    // already given by the corresponding column of B; correct it by X*y.
    // y solves the same small system S, now for a unit right-hand side.
    const double one = 1., zero = 0.;
    std::vector<double> rowTimesInverse(size_t(newRowCount) * oldSize), rhs(rank), coefficients(rank),
        zeroColumn(oldSize);
    if (newRowCount)
      FNAME(dgemm)("N", "N", &newRowCount, &oldSize, &oldSize, &one, replacement.data(), &newRowCount,
                   B.data(), &oldSize, &zero, rowTimesInverse.data(), &newRowCount);
    dest.resize(size_t(newSize) * newSize);
    for (int i = 0; i < newSize; ++i) {
      int a = rhsRows[i];
      const double *base = a < 0 ? zeroColumn.data() : B.data() + size_t(oldSize) * a;
      for (int t = 0; t < newRowCount; ++t)
        rhs[t] = a >= 0 ? -rowTimesInverse[t + size_t(newRowCount) * a] : double(t == -1 - a);
      if (!birth)
        rhs[newRowCount] = a >= 0 ? -base[boundaryColumn] : 0.;
      for (int t = 0; t < rank; ++t) {
        double v = 0.;
        for (int j = 0; j < rank; ++j)
          v += smallInverse[t + rank * j] * rhs[j];
        coefficients[t] = v;
      }
      double *out = dest.data() + size_t(newSize) * i;
      auto copySegment = [&](int offset, int len, int src) {
        const double *x = basis.data() + src;
        const double *ref = base + src;
        double *to = out + offset;
        if (rank == 1) {
          double a = coefficients[0];
          for (int j = 0; j < len; ++j)
            to[j] = ref[j] + a * x[j];
        } else if (rank == 2) {
          double a = coefficients[0], c = coefficients[1];
          for (int j = 0; j < len; ++j)
            to[j] = ref[j] + a * x[j] + c * x[oldSize + j];
        } else {
          std::copy_n(ref, len, to);
          for (int k = 0; k < rank; ++k) {
            double a = coefficients[k];
            const double *v = x + size_t(oldSize) * k;
            for (int j = 0; j < len; ++j)
              to[j] += a * v[j];
          }
        }
      };
      copySegment(0, boundaryColumn, 0);
      if (birth) {
        out[boundaryColumn] = coefficients[rank - 1];
        copySegment(boundaryColumn + 1, oldSize - boundaryColumn, boundaryColumn);
      } else
        copySegment(boundaryColumn, oldSize - 1 - boundaryColumn, boundaryColumn + 1);
    }
  }
};
} // namespace integrated_segment
