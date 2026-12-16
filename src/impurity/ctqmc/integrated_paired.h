// One-sided correlated sampling of two baths in an integrated segment walk.
// Only B drives proposals. On each measured configuration C evaluate both
// conditional Green functions, including the marginalized endpoint phases.
// The A numerator and its signed denominator both carry |W_A(C)/W_B(C)|.
#pragma once
static void DysonSelfEnergy(function2D<dcomplex> &,
                            const function2D<dcomplex> &, const ClusterData &,
                            const mesh1D &, const function2D<dcomplex> &,
                            double, int, function1D<bool> &,
                            function1D<bool> &);

namespace integrated_segment {

class PairedGreen {
  std::unique_ptr<SvdMeasurement> projection;
  std::vector<function2D<dcomplex>> freq;

public:
  void setup(const ClusterData &cl, SVDFunc &svd, int nw) {
    if (common::Qsvd) {
      projection.reset(new SvdMeasurement(svd, cl));
    } else {
      freq.resize(cl.N_ifl);
      for (int b = 0; b < cl.N_ifl; ++b) {
        freq[b].resize(cl.N_baths(b), nw);
        freq[b] = 0.;
      }
    }
  }
  void scale(double x) {
    if (projection)
      projection->scale(x);
    else
      for (auto &b : freq)
        b *= dcomplex(x);
  }
  void measure(Weight &w, const Model &m, const ClusterData &cl,
               const mesh1D &om, double x) {
    if (projection)
      projection->measure(w, m, cl, x);
    else
      measureGreen(w, m, cl, om, freq, x);
  }
  // Compress Nambu signs/conjugations just as in the ordinary estimator.
  // Transform coefficients only once, after all the local measurements.
  std::vector<double> spectrum(
      const ClusterData &cl, SVDFunc &svd, int nw,
      const double *pairTarget, const SvdMeasurement *sharedSvd = nullptr,
      const std::vector<function2D<dcomplex>> *sharedFreq = nullptr) const {
    const int nf = cl.N_unique_fl;
    std::vector<double> out(2 * nf * nw, 0.);
    const auto *projected = sharedSvd ? sharedSvd : projection.get();
    if (projected) {
      std::vector<function2D<double>> byBlock(cl.N_ifl);
      for (int b = 0; b < cl.N_ifl; ++b)
        byBlock[b].resize(cl.N_baths(b), svd.lmax);
      projected->finish(svd, byBlock);
      function2D<double> coeff(nf, svd.lmax);
      coeff = 0.;
      for (int l = 0; l < svd.lmax; ++l) {
        bool even = svd(l, 0) * svd(l, -1) > 0.;
        for (int b = 0; b < cl.N_ifl; ++b)
          for (int j = 0; j < cl.N_baths(b); ++j) {
            int f = cl.bfl_index[b][j];
            double a = double(cl.sign[b][j]) / cl.fl_deg[f];
            if (cl.conjg[b][j] && even)
              a = -a;
            coeff(f, l) += a * byBlock[b](j, l);
          }
      }
      if (pairTarget) {
        auto raw = pairEndpoints(coeff[3], svd);
        shiftPairEndpoints(coeff[3], svd, *pairTarget-raw.zero, -*pairTarget-raw.beta);
      }
      for (int f = 0; f < nf; ++f) {
        spline1D<double> spline;
        function1D<dcomplex> series(nw);
        svd.CreateSplineFromCoeff(spline, coeff[f]);
        svd.MatsubaraFrequency(series, spline, nw);
        for (int k = 0; k < nw; ++k) {
          out[2 * (f * nw + k)] = series[k].real();
          out[2 * (f * nw + k) + 1] = series[k].imag();
        }
      }
    } else {
      for (int b = 0; b < cl.N_ifl; ++b)
        for (int j = 0; j < cl.N_baths(b); ++j) {
          int f = cl.bfl_index[b][j];
          double a = double(cl.sign[b][j]) / cl.fl_deg[f];
          for (int k = 0; k < nw; ++k) {
            auto z = (sharedFreq ? (*sharedFreq)[b] : freq[b])(j, k);
            out[2 * (f * nw + k)] += a * z.real();
            out[2 * (f * nw + k) + 1] += (cl.conjg[b][j] ? -a : a) * z.imag();
          }
        }
    }
    return out;
  }
};

class PairedBath {
  const function2D<dcomplex> &deltaB;
  function2D<dcomplex> deltaA, anchor, estimate;
  mesh1D measured;
  std::unique_ptr<Model> oldModel;
  PairedGreen a, b;
  double oldMu = 0., oldTol = 1e-6, oldFloor = 1e-7;
  int oldNtau = 0;
  std::string flavors;
  std::vector<std::pair<double, double>> tail;
  mesh1D oldMesh;
  double logScale = -std::numeric_limits<double>::infinity();
  double signedA = 0., signedB = 0., totalRatio = 0., squaredRatio = 0.,
         samples = 0.;
  double pairA = 0., pairB = 0.;
  bool constrainPair = false;
  bool defined = false, separateCurrent = false, supportLost = false;

public:
  PairedBath(const ClusterData &cl, const mesh1D &omega,
             const function2D<dcomplex> &current, int nom,
             const std::string &cix)
      : deltaB(current) {
    std::ifstream params("PARAMS.previous");
    require(bool(params), "PairedBath needs PARAMS.previous");
    double beta = 100., U = 0.;
    int oldNom = 0, nhigh = 40;
    std::string line, oldCix = "imp.cix", mode, sampling;
    while (std::getline(params, line)) {
      std::istringstream row(line);
      std::string key;
      if (!(row >> key) || key[0] == '#')
        continue;
      if (key == "mu")
        row >> oldMu;
      else if (key == "beta")
        row >> beta;
      else if (key == "U")
        row >> U;
      else if (key == "nom")
        row >> oldNom;
      else if (key == "Ntau")
        row >> oldNtau;
      else if (key == "Nhigh")
        row >> nhigh;
      else if (key == "minDeltat")
        row >> oldFloor;
      else if (key == "IntegratedEnergyRelTol")
        row >> oldTol;
      else if (key == "cix")
        row >> oldCix;
      else if (key == "IntegratedFlavors")
        row >> flavors;
      else if (key == "mode")
        row >> mode;
      else if (key == "SegmentSampling")
        row >> sampling;
      else
        continue;
      require(!row.fail(), "invalid " + key + " in PARAMS.previous");
    }
    require(beta == common::beta && U == common::U && oldCix == cix &&
                sampling == "integrated" && (mode.empty() || mode == "GH"),
            "PairedBath requires compatible beta, U, CIX and integrated GH "
            "reference");
    if (!oldNtau)
      oldNtau = int(5 * beta + 100);
    if (!oldNom)
      oldNom = int(2 * beta);
    require(oldNom > 0 && oldNtau >= 3 && nhigh > 0 && oldTol >= 0 &&
                oldFloor >= 0 && std::isfinite(oldMu),
            "invalid reference bath parameters");
    std::ifstream delta("Delta.inp.previous");
    int n = 0, m = 0;
    require(delta && CheckStream(delta, n, m) && n >= 3 &&
                m == 1 + 2 * cl.N_unique_fl,
            "invalid Delta.inp.previous dimensions");
    require(ReadDelta(cl.N_unique_fl, delta, n, m, oldMesh, deltaA, tail, beta,
                      nhigh),
            "cannot read Delta.inp.previous");
    int nw = std::min(nom, std::min(oldNom, oldMesh.size()));
    require(nw > 0, "no common measured Matsubara frequencies");
    measured.resize(nw);
    anchor.resize(cl.N_unique_fl, nw);
    std::ifstream ref("Sig.out.previous");
    int k = 0;
    while (k < nw && std::getline(ref, line)) {
      std::istringstream row(line);
      row >> std::ws;
      if (row.eof() || row.peek() == '#')
        continue;
      double w, re, im;
      require((row >> w) && std::abs(w - omega[k]) < 1e-7 * omega[k],
              "Sig.out.previous Matsubara mesh mismatch");
      measured[k] = omega[k];
      for (int f = 0; f < cl.N_unique_fl; ++f) {
        require((row >> re >> im) && std::isfinite(re) && std::isfinite(im),
                "invalid Sig.out.previous");
        anchor(f, k) = dcomplex(re, im);
      }
      row >> std::ws;
      require(row.eof(), "Sig.out.previous channel count mismatch");
      ++k;
    }
    require(k == nw, "missing or incomplete Sig.out.previous");
  }
  void initialize(const ClusterData &cl, const Model &current, SVDFunc &svd,
                  bool spikeMeasurement, bool matchEndpoint) {
    constrainPair = matchEndpoint;
    // Reuse the unmodified CIX energy table before B's numerical-energy
    // projection. The old chemical potential shifts each physical N sector.
    mesh1D tau;
    std::vector<function2D<spline1D<double> *>> dt(cl.N_ifl);
    std::vector<std::unique_ptr<spline1D<double>>> storage;
    BuildBathSplines(cl, oldNtau, tau, oldMesh, deltaA, tail, oldFloor, dt,
                     storage);
    oldModel.reset(new Model(cl, common::beta, flavors, tau, dt, false, oldTol,
                             oldMu - common::mu, oldFloor));
    require(
        oldModel->groups == current.groups &&
            oldModel->annihilationMasks == current.annihilationMasks,
        "PairedBath needs the same integrated endpoint groups in both baths");
    // One-sided reweighting needs B to cover the support of A. If an
    // entire hybridization channel disappears, configurations contributing
    // to A can become unreachable in B. Keep the ordinary solve usable.
    for (size_t j = 0; j < current.bath.size(); ++j)
      if (current.bath[j].exactlyZero && !oldModel->bath[j].exactlyZero)
        supportLost = true;
    if (supportLost)
      return;
    require(!constrainPair || canMeasurePairD(*oldModel, cl), "reference bath does not support direct pair_d");
    a.setup(cl, svd, measured.size());
    // Without spike conditioning the ordinary G accumulator already contains
    // the very same B measurements. For a conditioned ordinary estimator,
    // keep matched unconditioned B and A measurements for the difference.
    separateCurrent = spikeMeasurement;
    if (separateCurrent)
      b.setup(cl, svd, measured.size());
  }
  void measure(const Config &c, Weight &live, const Model &current,
               const ClusterData &cl) {
    if (supportLost)
      return;
    ++samples;
    signedB += live.sign;
    if (separateCurrent) {
      b.measure(live, current, cl, measured, 1.);
      if (constrainPair) pairB += signedPairD(live, current, cl);
    }
    Weight old(*oldModel, c);
    if (!old.sign)
      return;
    // W contains the local action as well as the determinant. The omitted
    // constant energy origins cancel between A's numerator and denominator.
    double lr = old.logabs - live.logabs;
    require(std::isfinite(lr), "nonfinite paired-bath log weight");
    if (lr > logScale) {
      double fac = std::exp(logScale - lr);
      a.scale(fac);
      signedA *= fac;
      pairA *= fac;
      totalRatio *= fac;
      squaredRatio *= fac * fac;
      logScale = lr;
    }
    double r = std::exp(lr - logScale);
    signedA += old.sign * r;
    totalRatio += r;
    squaredRatio += r * r;
    a.measure(old, *oldModel, cl, measured, r);
    if (constrainPair) pairA += r * signedPairD(old, *oldModel, cl);
  }
  void finish(const ClusterData &cl, SVDFunc &svd,
              const SvdMeasurement *projected,
              const std::vector<function2D<dcomplex>> &ordinary, double ordinaryPair) {
    if (supportLost) {
      if (common::my_rank == 0)
        (*xout) << "PairedBath unavailable: a reference hybridization channel "
                   "vanishes in the sampled bath" << std::endl;
      return;
    }
    const int nw = measured.size(), nf = cl.N_unique_fl;
    double globalScale = logScale;
#ifdef _MPI
    MPI_Allreduce(&logScale, &globalScale, 1, MPI_DOUBLE, MPI_MAX,
                  MPI_COMM_WORLD);
#endif
    double scale =
        std::isfinite(globalScale) ? std::exp(logScale - globalScale) : 0.;
    std::vector<double> ga = a.spectrum(cl, svd, nw, constrainPair ? &pairA : nullptr);
    std::vector<double> gb =
        b.spectrum(cl, svd, nw, constrainPair ? (separateCurrent ? &pairB : &ordinaryPair) : nullptr,
                   separateCurrent ? nullptr : projected,
                   separateCurrent ? nullptr : &ordinary);
    for (double &x : ga)
      x *= scale;
    double z[] = {signedA * scale, signedB, totalRatio * scale,
                  squaredRatio * scale * scale, samples};
#ifdef _MPI
    MPI_Allreduce(MPI_IN_PLACE, ga.data(), ga.size(), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, gb.data(), gb.size(), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, z, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (common::my_rank != 0)
      return;
    if (!z[0] || !z[1] || !z[3]) {
      (*xout) << "PairedBath unavailable: zero signed normalization or zero "
                 "reference support"
              << std::endl;
      return;
    }
    (*xout) << "PairedBath: samples=" << z[4]
            << " weight_ESS_fraction=" << z[2] * z[2] / (z[3] * z[4])
            << " reweighted_sign_A=" << z[0] / z[2] << " sign_B=" << z[1] / z[4]
            << std::endl;
    function2D<dcomplex> g(nf, nw), sigma(nf, nw);
    estimate = anchor;
    function1D<bool> blocks(cl.N_ifl), channels(nf);
    for (int ref = 0; ref < 2; ++ref) {
      const auto &values = ref ? ga : gb;
      double den = ref ? z[0] : z[1];
      for (int f = 0; f < nf; ++f)
        for (int k = 0; k < nw; ++k) {
          int j = 2 * (f * nw + k);
          g(f, k) = dcomplex(values[j] / den, values[j + 1] / den);
        }
      DysonSelfEnergy(sigma, g, cl, measured, ref ? deltaA : deltaB,
                      ref ? oldMu : common::mu, nw, blocks, channels);
      for (int f = 0; f < nf; ++f)
        for (int k = 0; k < nw; ++k)
          estimate(f, k) += ref ? -sigma(f, k) : sigma(f, k);
    }
    for (int f = 0; f < nf; ++f)
      for (int k = 0; k < nw; ++k)
        if (!std::isfinite(estimate(f, k).real()) ||
            !std::isfinite(estimate(f, k).imag())) {
          (*xout) << "PairedBath unavailable: nonfinite Dyson inverse"
                  << std::endl;
          return;
        }
    defined = true;
  }
  // Only the common measured frequencies have a correlated difference.
  // Supply the ordinary tail on the full mesh used by the DMFT driver.
  int spectrum(const function2D<dcomplex> &ordinary,
               function2D<dcomplex> &result) const {
    if (!defined)
      return 0;
    result = ordinary;
    for (int f = 0; f < estimate.size_N(); ++f)
      for (int k = 0; k < measured.size(); ++k)
        result(f, k) = estimate(f, k);
    return measured.size();
  }
};
} // namespace integrated_segment
