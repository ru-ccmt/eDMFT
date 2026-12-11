// Determinant and inverse for a birth/death that partitions one integrated row.
// Included after GapPartition. All matrices use LAPACK column-major storage.
#pragma once
namespace integrated_segment {
struct GapUpdate {
  GapPartition gap;
  double pivot = 0.;                             // merged cofactor, or Schur complement for a split
  std::vector<double> inverseBorder, difference; // B*z and w for an accepted split

  // In the larger matrix change the two child rows L,R to u*L+v*R
  // (the old parent on retained columns) and R-L. Moving the latter
  // row and boundary column b to the end introduces (-1)^(R+b).
  // The row change has determinant u+v, very close to but not assumed 1.
  bool ratio(const GapPartition &part, const std::vector<double> &oldInverse, int n,
             const std::vector<double> &trial, double inverseError, int &ratioSign, double &logRatio) {
    const int left = part.left, right = part.right, b = part.boundary;
    const double u = part.leftMass, v = part.rightMass;
    double scale, uncertainty;
    if (part.kind == GapPartition::merge) {
      const double first = u * oldInverse[b + size_t(n) * right];
      const double second = v * oldInverse[b + size_t(n) * left];
      pivot = first - second;
      scale = std::abs(first) + std::abs(second);
      uncertainty = (u + v) * inverseError;
    } else {
      // In bordered form the upper-left block is the entire old matrix.
      // z is the new boundary column in this basis, w is (R-L) on the
      // retained columns. The last scalar after elimination is d-w^T B z.
      const int N = n + 1;
      const double *boundary = trial.data() + size_t(N) * b;
      std::vector<double> border(n);
      difference.resize(n);
      inverseBorder.resize(n);
      double borderNorm = 0., differenceNorm = 0.;
      for (int i = 0; i < n; ++i) {
        border[i] = i == left ? u * boundary[left] + v * boundary[right] : boundary[i + (i >= right)];
        const double *column = trial.data() + size_t(N) * (i + (i >= b));
        difference[i] = column[right] - column[left];
        borderNorm += std::abs(border[i]);
        differenceNorm += std::abs(difference[i]);
      }
      const int inc = 1;
      const double one = 1., zero = 0.;
      FNAME(dgemv)("N", &n, &n, &one, oldInverse.data(), &n, border.data(), &inc, &zero, inverseBorder.data(),
                   &inc);
      const double d = boundary[right] - boundary[left];
      double sum = 0.;
      scale = std::abs(d);
      for (int i = 0; i < n; ++i) {
        const double term = difference[i] * inverseBorder[i];
        sum += term;
        scale += std::abs(term);
      }
      pivot = d - sum;
      uncertainty = inverseError * borderNorm * differenceNorm;
    }
    // A small pivot amplifies cancellation in the accepted inverse.
    // Leave the generic determinant-lemma / full LU paths available.
    if (!std::isfinite(pivot) || !(std::abs(pivot) > 1e-9 * (1. + scale) + 16. * uncertainty))
      return false;
    gap = part;
    ratioSign = ((right + b) % 2 ? -1 : 1) * (pivot < 0. ? -1 : 1);
    logRatio = std::log(std::abs(pivot) / (gap.kind == GapPartition::split ? u + v : 1.));
    return true;
  }

  void commitMerge(const std::vector<double> &oldInverse, int N, std::vector<double> &inverse) const {
    const int n = N - 1, left = gap.left, right = gap.right, b = gap.boundary;
    const double u = gap.leftMass, v = gap.rightMass, invMass = 1. / (u + v);
    const double *BL = oldInverse.data() + size_t(N) * left;
    const double *BR = oldInverse.data() + size_t(N) * right;
    // In the transformed inverse the parent and difference columns are
    // (BL+BR)/(u+v) and (u*BR-v*BL)/(u+v). Eliminate row b and the
    // difference column by one outer product on the surviving indices.
    std::vector<double> factor(n);
    for (int j = 0; j < n; ++j) {
      const int original = j + (j >= b);
      factor[j] = (u * BR[original] - v * BL[original]) / pivot;
    }
    inverse.resize(size_t(n) * n);
    for (int i = 0; i < n; ++i) {
      double *out = inverse.data() + size_t(n) * i;
      if (i == left) {
        const double val = (BL[b] + BR[b]) * invMass;
        for (int j = 0; j < b; ++j)
          out[j] = (BL[j] + BR[j]) * invMass - factor[j] * val;
        for (int j = b; j < n; ++j)
          out[j] = (BL[j + 1] + BR[j + 1]) * invMass - factor[j] * val;
      } else {
        const double *src = oldInverse.data() + size_t(N) * (i + (i >= right));
        const double val = src[b];
        for (int j = 0; j < b; ++j)
          out[j] = src[j] - factor[j] * val;
        for (int j = b; j < n; ++j)
          out[j] = src[j + 1] - factor[j] * val;
      }
    }
  }

  void commitSplit(const std::vector<double> &oldInverse, int n, std::vector<double> &inverse) const {
    const int N = n + 1, left = gap.left, right = gap.right, b = gap.boundary;
    std::vector<double> leftProduct(n), factor(N);
    const int inc = 1;
    const double one = 1., zero = 0.;
    FNAME(dgemv)("T", &n, &n, &one, oldInverse.data(), &n, difference.data(), &inc, &zero, leftProduct.data(),
                 &inc);
    // The bordered inverse is diag(B,0) + [Bz;-1]*[w^T B,-1]/pivot.
    // Write its columns directly in canonical child order, undoing the
    // row change. No padded dense temporary or permutation pass is needed.
    for (int j = 0; j < n; ++j)
      factor[j + (j >= b)] = inverseBorder[j] / pivot;
    factor[b] = -1. / pivot;
    inverse.resize(size_t(N) * N);
    for (int i = 0; i < N; ++i) {
      double *out = inverse.data() + size_t(N) * i;
      const int original = i == right ? left : i - (i > right);
      const double *src = oldInverse.data() + size_t(n) * original;
      double coeff = leftProduct[original];
      if (i == left || i == right) {
        const double mass = i == left ? gap.leftMass : gap.rightMass;
        coeff = mass * coeff + (i == left ? 1. : -1.);
        for (int j = 0; j < b; ++j)
          out[j] = mass * src[j] + factor[j] * coeff;
        for (int j = b + 1; j < N; ++j)
          out[j] = mass * src[j - 1] + factor[j] * coeff;
      } else {
        for (int j = 0; j < b; ++j)
          out[j] = src[j] + factor[j] * coeff;
        for (int j = b + 1; j < N; ++j)
          out[j] = src[j - 1] + factor[j] * coeff;
      }
      out[b] = factor[b] * coeff;
    }
  }
};
} // namespace integrated_segment
