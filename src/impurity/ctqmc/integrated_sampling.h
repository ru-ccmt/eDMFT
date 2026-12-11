// Native solver adapter. The original state and its estimators are used only
// by the ordinary sampler. Both paths share the final MPI/Dyson processing.
#pragma once
#include <cerrno>
#include <chrono>
namespace integrated_segment {
// Cumulative, nonoverlapping wall times for one rank and one sampling phase.
struct Progress {
  using Clock = std::chrono::steady_clock;
  using Time = Clock::time_point;
  struct Work {
    long long calls = 0, accepted = 0;
    double seconds = 0.;
    void record(Time start, bool accept = false) {
      ++calls;
      accepted += accept;
      seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
  };
  Work moves[5], fast, green;
  RejectionCounts screens;
  Time begin = Clock::now();
  static const char *moveName(int type) {
    static const char *const names[] = {"insert", "remove", "shift", "empty/full", "group"};
    return names[type];
  }

  void print(std::ostream &out, int rank, long long step, long long steps, int order, bool warmup, int sites,
             double fastSign, double greenSign, const function1D<double> &obs,
             const function1D<double> &blockOrders) const {
    double wall = std::chrono::duration<double>(Clock::now() - begin).count();
    long long attempts = 0;
    for (const Work &move : moves)
      attempts += move.calls;
    std::ostringstream line;
    line << std::fixed << std::setprecision(2) << "Integrated segment step " << step << "/" << steps << " ("
         << 100. * step / steps << "%), rank " << rank << ", " << (warmup ? "warmup" : "production")
         << ", order=" << order << ", phase wall=" << wall << " s, steps/s=" << (wall ? attempts / wall : 0.)
         << '\n';
    if (!warmup) {
      line << std::defaultfloat << std::setprecision(7) << "  Fast samples=" << fast.calls << "  <s>=";
      if (fast.calls)
        line << fastSign / fast.calls;
      else
        line << "--";
      line << "  G samples=" << green.calls << "  <s>_G=";
      if (green.calls)
        line << greenSign / green.calls;
      else
        line << "--";
      if (fastSign) {
        double norm = sites * fastSign;
        double nf = obs[0] / norm;
        double meanOrder = 0.;
        for (int b = 0; b < blockOrders.size(); ++b)
          meanOrder += blockOrders[b] / fastSign;
        line << "  n_imp/site=" << nf << "  <Sz>/site=" << obs[3] / norm << "  chiS0=" << obs[1] / norm
             << "  chiD=" << obs[2] / norm - 0.25 * nf * nf * common::beta << "  <order>=" << meanOrder
             << "  Ekin(cluster)=" << -meanOrder / common::beta;
      } else {
        line << "  Signed observables unavailable (zero fast sign sum)";
      }
      line << '\n';
    }
    line << "  Cumulative phase timings       calls    %steps   %accept    seconds    %wall     us/call\n";
    double accounted = 0.;
    auto row = [&](const char *name, const Work &w, bool proposal) {
      accounted += w.seconds;
      line << "  " << std::left << std::setw(24) << name << std::right << std::setw(11) << w.calls
           << std::fixed << std::setprecision(2) << std::setw(10)
           << (attempts ? 100. * w.calls / attempts : 0.);
      if (proposal && w.calls)
        line << std::setw(10) << 100. * w.accepted / w.calls;
      else
        line << std::setw(10) << "--";
      line << std::setw(11) << std::setprecision(3) << w.seconds << std::setw(9) << std::setprecision(2)
           << (wall ? 100. * w.seconds / wall : 0.);
      if (w.calls)
        line << std::setw(12) << 1.e6 * w.seconds / w.calls;
      else
        line << std::setw(12) << "--";
      line << '\n';
    };
    for (int i = 0; i < 5; ++i)
      if (moves[i].calls)
        row(moveName(i), moves[i], true);
    if (!warmup) {
      row("equal-time (tsampleFast)", fast, false);
      row(common::Qsvd ? "G(SVD+check) (tsample)" : "G(iw) (tsample)", green, false);
    }
    line << "  Other loop work: " << std::max(0., wall - accounted) << " s\n";
    if (screens.mergeTried || screens.cofactorTried)
      line << "  Early rejections (rejected/tested): gap merge=" << screens.mergeRejected << "/"
           << screens.mergeTried << ", cofactor=" << screens.cofactorRejected << "/" << screens.cofactorTried
           << " (after refinement=" << screens.afterRefinement << ")\n";
    out << line.str() << std::flush;
  }
};

inline Config load(const Model &m, const ClusterData &cl, const std::string &name, int initialMask) {
  Config c;
  c.events.resize(m.nf);
  c.seam = initialMask;
  std::ifstream in(name);
  if (!in) {
    require(errno == ENOENT, "cannot read checkpoint " + name);
    return c;
  }
  std::string line;
  std::getline(in, line);
  int blocks = -1;
  require(bool(in >> blocks) && blocks == cl.N_ifl, "incompatible status block count in " + name);
  for (int b = 0; b < blocks; ++b) {
    int n = -1;
    require(bool(in >> n) && n >= 0, "invalid status order in " + name);
    for (int j = 0; j < n; ++j) {
      int fs, fe;
      double s, e;
      require(bool(in >> s >> e >> fs >> fe) && s > 0 && s < m.beta && e > 0 && e < m.beta && fs >= 0 &&
                  fe >= 0 && fs < cl.ifl_dim[b] && fe < cl.ifl_dim[b],
              "invalid endpoint in " + name);
      c.events[cl.fl_from_ifl[b][fs]].push_back({s, true});
      c.events[cl.fl_from_ifl[b][fe]].push_back({e, false});
    }
  }
  std::string trailer;
  if (in >> trailer) {
    int mask = 0;
    require(trailer == "IntegratedSegmentV1" && bool(in >> c.seam >> mask) && c.seam >= 0 &&
                c.seam < int(m.state.size()),
            "invalid integrated status footer in " + name);
    int ends = 0; // the original three-field footer used creation endpoints only
    std::getline(in, line);
    std::istringstream extra(line);
    extra >> std::ws;
    if (!extra.eof())
      require(bool(extra >> ends) && ends >= 0 && !(ends & ~mask), "invalid saved annihilation mask");
    int group = m.groupIndex(mask, ends);
    if (group >= 0)
      c.group = group;
  }
  for (int f = 0; f < m.nf; ++f) {
    auto &ev = c.events[f];
    std::sort(ev.begin(), ev.end());
    if (ev.empty())
      continue;
    require(ev.size() % 2 == 0, "unbalanced endpoint count in " + name);
    for (size_t j = 0; j < ev.size(); ++j) {
      const auto &next = ev[(j + 1) % ev.size()];
      require(ev[j].second != next.second && ev[j].first != next.first,
              "nonalternating segment status in " + name);
    }
    if (!trailer.empty())
      require(bool(c.seam & (1 << f)) != ev.front().second, "inconsistent seam in " + name);
    c.setSeam(f, !ev.front().second);
  }
  return c;
}
inline void save(const Config &c, const Model &m, const ClusterData &cl, const std::string &name) {
  std::string tmp = name + ".integrated.tmp";
  std::ofstream out(tmp);
  out << "# CTQMC status with integrated segment boundary occupations\n"
      << cl.N_ifl << "\n"
      << std::setprecision(17);
  for (int b = 0; b < cl.N_ifl; ++b) {
    std::vector<std::pair<double, int>> s, e;
    for (int j = 0; j < cl.ifl_dim[b]; ++j)
      for (auto t : c.events[cl.fl_from_ifl[b][j]])
        (t.second ? s : e).emplace_back(t.first, j);
    std::sort(s.begin(), s.end());
    std::sort(e.begin(), e.end());
    out << s.size() << "\n";
    for (size_t i = 0; i < s.size(); ++i)
      out << s[i].first << " " << e[i].first << " " << s[i].second << " " << e[i].second << "\n";
  }
  out << "IntegratedSegmentV1 " << c.seam << " " << m.groups[c.group];
  if (m.annihilationMasks[c.group])
    out << " " << m.annihilationMasks[c.group];
  out << "\n";
  out.close();
  require(out.good() && std::rename(tmp.c_str(), name.c_str()) == 0, "cannot save " + name);
}
class SvdMeasurement {
  SvdCellMoments sums;
  std::vector<int> offset;
  static std::vector<double> times(const SVDFunc &svd) {
    std::vector<double> t(svd.tau.size());
    for (int i = 0; i < svd.tau.size(); ++i)
      t[i] = svd.tau[i];
    return t;
  }
  static int channels(const ClusterData &cl) {
    int n = 0;
    for (int b = 0; b < cl.N_ifl; ++b)
      n += cl.N_baths(b);
    return n;
  }

public:
  SvdMeasurement(const SVDFunc &svd, const ClusterData &cl) : sums(times(svd), channels(cl)), offset(cl.N_ifl) {
    for (int b = 1; b < cl.N_ifl; ++b)
      offset[b] = offset[b - 1] + cl.N_baths(b - 1);
  }
  void measure(Weight &w, const Model &m, const ClusterData &cl, double probability) {
    w.invert();
    int n = w.rows.size();
    double signWeight = -w.sign * probability / m.beta;
    // End columns are contiguous within a flavor. Only same-block columns
    // contribute; the Nambu compression/sign conventions are applied later
    // by the ordinary solver's signed MPI/SVD processing.
    for (int j0 = 0; j0 < n;) {
      int g = w.ends[j0].first, j1 = j0 + 1, b = m.block[g];
      while (j1 < n && w.ends[j1].first == g)
        ++j1;
      if (!w.columns.empty() && !w.columns[j0].panels.empty()) {
        for (int j = j0; j < j1; ++j)
          for (const Panel &q : w.columns[j].panels) {
            auto prepared = sums.prepare(q, true);
            for (int i = 0; i < n; ++i) {
              const Row &row = w.rows[i];
              double weight = signWeight * w.inverse[j + n * i];
              if (m.block[row.flavor] != b || weight == 0.)
                continue;
              int ch = offset[b] + cl.tfl_index[b](m.within[g], m.within[row.flavor]);
              if (row.panels.empty())
                sums.endPanel(ch, prepared, row.time, weight);
              else
                for (const Panel &p : row.panels)
                  sums.panelPair(ch, q, p, weight);
            }
          }
        j0 = j1;
        continue;
      }
      for (int i = 0; i < n; ++i) {
        const Row &row = w.rows[i];
        if (m.block[row.flavor] != b)
          continue;
        int ch = offset[b] + cl.tfl_index[b](m.within[g], m.within[row.flavor]);
        const double *B = &w.inverse[n * i];
        if (row.panels.empty()) {
          for (int j = j0; j < j1; ++j) {
            double lag = w.ends[j].second - row.time, weight = signWeight * B[j];
            if (lag < 0.) {
              lag += m.beta;
              weight = -weight;
            }
            if (weight != 0.)
              sums.point(ch, lag, weight);
          }
        } else {
          for (const Panel &p : row.panels) {
            auto prepared = sums.prepare(p);
            for (int j = j0; j < j1; ++j)
              if (B[j] != 0.)
                sums.panel(ch, prepared, w.ends[j].second, signWeight * B[j]);
          }
        }
      }
      j0 = j1;
    }
  }
  void scale(double factor) { sums.scale(factor); }

  void finish(const SVDFunc &svd, std::vector<function2D<double>> &G) const {
    std::vector<Cubic> polynomial(svd.tau.size() - 1);
    for (int l = 0; l < svd.lmax; ++l) {
      for (int i = 0; i < svd.tau.size() - 1; ++i) {
        double h = svd.tau[i + 1] - svd.tau[i], q = h * h / 6.;
        double u = svd.ff2(i, l, 0), v = svd.ff2(i + 1, l, 0);
        double a = q * svd.ff2(i, l, 1), b = q * svd.ff2(i + 1, l, 1);
        polynomial[i] = {u, v - u - 2. * a - b, 3. * a, b - a};
      }
      for (size_t b = 0; b < G.size(); ++b)
        for (int ib = 0; ib < G[b].size_N(); ++ib)
          G[b](ib, l) = sums.coefficient(offset[b] + ib, polynomial.data());
    }
  }
};

inline void measureGreen(Weight &w, const Model &m, const ClusterData &cl, const mesh1D &omega,
                         std::vector<function2D<dcomplex>> &G, double probability) {
  int n = w.rows.size(), nw = omega.size();
  if (!n)
    return;
  w.invert();
  // One real GEMM for the whole Matsubara mesh of each creation flavor.
  int nphase = 2 * nw;
  std::vector<double> start(size_t(n) * nphase), tmp(start.size());
  std::vector<Complex> end(size_t(n) * nw);
  for (int im = 0; im < nw; ++im)
    for (int j = 0; j < n; ++j)
      end[j + im * n] = w.columns.empty() ? std::polar(1., omega[im] * w.ends[j].second)
                                          : std::conj(w.columns[j].phase(omega[im]));
  const double alpha = -w.sign * probability / m.beta, zero = 0.;
  for (int first = 0; first < n;) {
    int f = w.rows[first].flavor, last = first + 1;
    while (last < n && w.rows[last].flavor == f)
      ++last;
    int k = last - first;
    for (int im = 0; im < nw; ++im)
      for (int i = 0; i < k; ++i) {
        Complex z = w.rows[first + i].phase(omega[im]);
        start[i + 2 * im * k] = z.real();
        start[i + (2 * im + 1) * k] = z.imag();
      }
    FNAME(dgemm)("N", "N", &n, &nphase, &k, &alpha, w.inverse.data() + first * n, &n, start.data(), &k, &zero,
                 tmp.data(), &n);
    int b = m.block[f];
    for (int im = 0; im < nw; ++im)
      for (int j = 0; j < n; ++j) {
        int g = w.ends[j].first;
        if (m.block[g] != b)
          continue;
        Complex z = end[j + im * n] * Complex(tmp[j + 2 * im * n], tmp[j + (2 * im + 1) * n]);
        G[b](cl.tfl_index[b](m.within[g], m.within[f]), im) += dcomplex(z.real(), z.imag());
      }
    first = last;
  }
}
// At a probe time inside a marginalized gap, occupation is the indicator
// t_start < probe. Its signed conditional insertion is one restricted row
// divided by the ordinary marginal determinant (Cramer's rule).
inline std::vector<double> probeOccupation(Weight &w, const Model &m, const Config &c, double t) {
  int n = w.rows.size();
  std::vector<double> occ(m.nf);
  for (int f = 0; f < m.nf; ++f) {
    auto &ev = c.events[f];
    auto it = std::upper_bound(ev.begin(), ev.end(), Event{t, true});
    occ[f] = it == ev.begin() ? bool(c.seam & (1 << f)) : (it - 1)->second;
  }
  for (int i = 0; i < n; ++i) {
    const auto &r = w.rows[i];
    if (r.panels.empty() || t < r.panels.front().l || t >= r.panels.back().r)
      continue;
    w.invert();
    double x = 0;
    for (int j = 0; j < n; ++j) {
      int g = w.ends[j].first;
      if (m.block[g] == m.block[r.flavor])
        x += w.inverse[j + n * i] * (w.columns.empty()
                                         ? r.entry(m.bath[r.flavor * m.nf + g], w.ends[j].second, t)
                                         : signedEntry(m, r, w.columns[j], t, m.beta));
    }
    occ[r.flavor] = x;
  }
  for (size_t j = 0; j < w.columns.size(); ++j) {
    const Row &end = w.columns[j];
    if (end.panels.empty() || t < end.panels.front().l || t >= end.panels.back().r)
      continue;
    w.invert();
    double ended = 0.;
    for (int i = 0; i < n; ++i)
      ended += w.inverse[j + n * i] * signedEntry(m, w.rows[i], end, m.beta, t);
    occ[end.flavor] = 1. - ended; // occupied until the integrated annihilation
  }
  return occ;
}
} // namespace integrated_segment

#include "integrated_spike.h"
#include "integrated_paired.h"

template <class Rand>
void CTQMC<Rand>::SampleIntegrated(long long steps, const std::string &selection, int rank, bool earlyReject,int checkNom,double energyRelTol,
                                        double spikeCutoff,const std::string& spikeChannels,unsigned measurementSeed, integrated_segment::PairedBath* paired) {
  using namespace integrated_segment;
  Model model(cluster, common::beta, selection, tau, Deltat, earlyReject, energyRelTol);
  if (paired) paired->initialize(cluster, model, svd, spikeCutoff>0.);
  // Cold start, full rebuild, incremental updates, energy observables and
  // the HB1 tail must describe one Hamiltonian. Keep Enes in its original
  // absolute convention for postprocessing; use centered energies in MC.
  if (model.separation.maxCorrection > 0.) {
    cluster.integratedEnergyCorrection.assign(cluster.nsize + 1, 0.);
    for (size_t n = 0; n < model.state.size(); ++n) {
      int s = model.state[n], i = cluster.Eind(s, 0);
      double correction = model.energy[n] - (cluster.Enes[i] - model.energyOrigin);
      cluster.integratedEnergyCorrection[s] = correction;
      cluster.Enes[i] += correction;
    }
  }
  (*yout) << std::setprecision(12) << "IntegratedEnergyRelTol=" << energyRelTol << " energy scale=" << model.separation.scale
          << " cutoff=" << model.separation.cutoff << " max state energy correction=" << model.separation.maxCorrection
          << " max omitted mixed difference=" << model.separation.maxOmittedMixed
          << " beta*max correction=" << model.beta * model.separation.maxCorrection << std::endl;
  if (model.separation.retriedStrict)
    (*yout) << "Energy projection failed all-state verification (candidate max correction="
            << model.separation.rejectedCorrection << "); using roundoff-only dependencies." << std::endl;
  // A cold start samples the atomic boundary state, including full flavors.
  std::vector<double> atomic(model.energy.size());
  double minimum = *std::min_element(model.energy.begin(), model.energy.end());
  for (size_t i = 0; i < atomic.size(); ++i)
    atomic[i] = std::exp(-(model.energy[i] - minimum) * model.beta);
  std::partial_sum(atomic.begin(), atomic.end(), atomic.begin());
  int initial = std::upper_bound(atomic.begin(), atomic.end(), rand() * atomic.back()) - atomic.begin();
  initial = std::min(initial, int(atomic.size()) - 1);
  std::string file = NameOfFile("status", rank);
  Config c = integrated_segment::load(model, cluster, file, initial);
  Weight weight(model, c);
  const bool verify = std::getenv("CTQMC_VERIFY_INTEGRATED") != nullptr;
  require(weight.sign != 0, "initial configuration has zero marginal weight");
  std::vector<double> dn(model.nf), ds(model.nf);
  int vacuum = model.state[0];
  for (int f = 0; f < model.nf; ++f) {
    dn[f] = cluster.Ns[model.state[1 << f]] - cluster.Ns[vacuum];
    ds[f] = cluster.Sz[model.state[1 << f]] - cluster.Sz[vacuum];
  }
  for (size_t mask = 0; mask < model.state.size(); ++mask) {
    double number = cluster.Ns[vacuum], spin = cluster.Sz[vacuum];
    for (int f = 0; f < model.nf; ++f)
      if (mask & (1 << f)) {
        number += dn[f];
        spin += ds[f];
      }
    require(std::abs(number - cluster.Ns[model.state[mask]]) < 1e-10 &&
                std::abs(spin - cluster.Sz[model.state[mask]]) < 1e-10,
            "CIX charge or spin is not additive in occupation");
  }
  long long tried[5] = {}, accepted[5] = {};
  aver_observables = 0.;
  (*yout) << "Integrated segment sampler: flavors=" << selection << " initial order=" << weight.rows.size()
          << " sign=" << weight.sign << " log|extended weight|=" << std::setprecision(16) << weight.logabs - model.beta * model.energyOrigin
          << std::endl;
  (*yout) << "Integrated atomic action: ";
  if (model.energyComponents.empty()) {
    (*yout) << "full timeline";
  } else {
    (*yout) << "verified flavor components";
    for (int component : model.energyComponents) {
      (*yout) << " {";
      bool first = true;
      for (int f = 0; f < model.nf; ++f)
        if (component & (1 << f)) {
          (*yout) << (first ? "" : ",") << f;
          first = false;
        }
      (*yout) << "}";
    }
  }
  (*yout) << std::endl;
  std::unique_ptr<SpikeMeasurement> spike;
  if (spikeCutoff > 0.) {
    spike.reset(new SpikeMeasurement(model,cluster,spikeCutoff,spikeChannels,measurementSeed));
    (*yout) << "Integrated spike cutoff=" << spikeCutoff << " channel coefficients=" << spikeChannels << std::endl;
  }
  std::unique_ptr<SvdMeasurement> projected;
  mesh1D checkOmega;
  if (common::Qsvd) {
    projected.reset(new SvdMeasurement(svd,cluster));
    if (checkNom) {
      checkOmega.resize(checkNom);
      for (int im=0;im<checkNom;++im) checkOmega[im]=(2*im+1)*M_PI/model.beta;
      Gaver.resize(cluster.N_ifl);
      for (int b=0;b<cluster.N_ifl;++b) {
        Gaver[b].resize(cluster.N_baths(b),checkNom);
        Gaver[b]=0.;
      }
    }
    (*yout)<<"Integrated SVD: modes="<<svd.lmax<<" direct check frequencies="<<checkNom<<std::endl;
  }
  std::vector<double> spareMatrix; // dense trial storage for this walker
  Progress progress;
  (*yout) << "Integrated sampling intervals: tsample=" << common::tsample
          << ", tsampleFast=" << common::tsampleFast << ", Ncout=" << common::Ncout
          << ", IntegratedEarlyReject=" << earlyReject << std::endl;
  for (long long step = 1; step <= steps; ++step) {
    auto moveStart = Progress::Clock::now();
    int type;
    bool tookMove = false;
    {
      Config trial = c;
      double logq;
      int changedFlavor;
      bool valid = propose(trial, model, rand, type, logq, changedFlavor);
      ++tried[type];
      if (valid) {
        // A bound can reject only for this particular uniform draw. Reuse
        // it for the full Metropolis comparison whenever the bound is loose.
        double logu = std::log(rand());
        Weight cand(model, trial, &weight, false, earlyReject ? &progress.screens : nullptr,
                    logu - logq, changedFlavor, &spareMatrix, &c);
        if (verify && cand.earlyRejected) {
          Weight exactOld(model, c), exactNew(model, trial);
          require(!exactNew.sign || logu >= exactNew.logabs - exactOld.logabs + logq,
                  "early rejection would discard an accepted proposal in a full rebuild");
        } else if (verify) {
          Weight exact(model, trial);
          require(cand.sign == exact.sign && (!cand.sign || std::abs(cand.logabs - exact.logabs) < 1e-7),
                  "updated weight disagrees with a complete independent rebuild");
        }
        if (!cand.earlyRejected && cand.sign && logu < cand.logabs - weight.logabs + logq) {
          if (cand.pending || cand.pendingGap || cand.pendingBoundary || cand.pendingBorder) {
            cand.commitUpdate(weight);
            if (verify) {
              Weight exact(model, trial);
              exact.invert();
              for (size_t i = 0; i < exact.inverse.size(); ++i)
                require(std::abs(cand.inverse[i] - exact.inverse[i]) <
                            1e-7 * (1. + std::abs(exact.inverse[i])),
                        "updated inverse disagrees with a complete rebuild");
            }
          }
          c = std::move(trial);
          // Recycle the old matrix on acceptance and the trial matrix on rejection.
          spareMatrix.swap(weight.matrix);
          weight = std::move(cand);
          ++accepted[type];
          tookMove = true;
        } else if (!cand.matrix.empty()) {
          spareMatrix.swap(cand.matrix);
        }
      }
    }
    progress.moves[type].record(moveStart, tookMove);
    bool report = (common::Ncout > 0 && step % common::Ncout == 0) || step == steps;
    if (step <= common::warmup) {
      if (report || step == common::warmup)
        progress.print(*yout, rank, step, steps, weight.rows.size(), true, cluster.Nm, asign_fast, asign,
                       aver_observables, kaver);
      if (step == common::warmup)
        progress = Progress();
      continue;
    }
    int n = weight.rows.size(), sign = weight.sign;
    // The shared writer reports orders below size()/2 (storage is sized in
    // operators, with two per pair). MPI reduces only the logical size.
    if (n >= histogram.size()/2) {
      const int oldSize = histogram.size();
      const int newSize = 2 * std::max(oldSize, n + 1);
      histogram.resize_preserve(newSize);  // Grow storage without losing counts.
      histogram.resize_virtual(newSize);   // Expose the new bins before zeroing.
      std::fill(histogram.MemPt() + oldSize, histogram.MemPt() + newSize, 0.);
    }
    ++histogram[n];
    if (step % common::tsampleFast == 0) {
      auto measureStart = Progress::Clock::now();
      // The trace at the fixed origin is an unbiased equal-time probability.
      int state = model.state[c.seam];
      AProb(state - 1, 0) += sign;
      asign_fast += sign;
      ++Naver;
      for (const auto &r : weight.rows)
        kaver[model.block[r.flavor]] += sign;
      double num = cluster.Ns[state], sz = cluster.Sz[state];
      auto occ = probeOccupation(weight, model, c, rand() * model.beta);
      double nt = std::inner_product(dn.begin(), dn.end(), occ.begin(), double(cluster.Ns[vacuum]));
      double st = std::inner_product(ds.begin(), ds.end(), occ.begin(), double(cluster.Sz[vacuum]));
      aver_observables[0] += sign * num;
      aver_observables[3] += sign * sz;
      aver_observables[1] += sign * model.beta * sz * st;
      aver_observables[2] += sign * .25 * model.beta * num * nt;
      progress.fast.record(measureStart);
    }
    if (step % common::tsample == 0) {
      auto measureStart = Progress::Clock::now();
      auto addGreen = [&](Weight& member, double probability) {
        if (projected) {
          projected->measure(member,model,cluster,probability);
          if (checkNom) measureGreen(member,model,cluster,checkOmega,Gaver,probability);
        } else {
          measureGreen(member,model,cluster,iom,Gaver,probability);
        }
        asign += probability * member.sign;
      };
      if (paired) paired->measure(c, weight, model, cluster);
      if (spike) spike->measure(c,weight,addGreen);
      else addGreen(weight,1.);
      progress.green.record(measureStart);
    }
    if (report)
      progress.print(*yout, rank, step, steps, n, false, cluster.Nm, asign_fast, asign, aver_observables,
                     kaver);
  }
  if (paired) paired->finish(cluster, svd, projected.get(), Gaver);
  if (spike) spike->report(*yout);
  if (projected) projected->finish(svd,Gsvd);
  for (int i = 0; i < 5; ++i)
    if (tried[i])
      (*yout) << "Integrated " << Progress::moveName(i) << ": attempts=" << tried[i]
              << " accepted=" << accepted[i] << std::endl;
  (*xout) << "Integrated segment mean sign=" << (Naver ? asign_fast / double(Naver) : 0.)
          << " samples=" << Naver << std::endl;
  if (common::SaveStatus)
    integrated_segment::save(c, model, cluster, file);
  Variation.resize(cluster.N_ifl);
  for (int b = 0; b < cluster.N_ifl; ++b)
    Variation[b].assign(cluster.N_baths(b), 0.);
}
