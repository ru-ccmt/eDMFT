// Native solver adapter. The original state and its estimators are used only
// by the ordinary sampler. Both paths share the final MPI/Dyson processing.
#pragma once
#include <bitset>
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
  Work moves[5], fast, green, gx;
  RejectionCounts screens;
  Time begin = Clock::now();
  static const char *moveName(int type) {
    static const char *const names[] = {"insert", "remove", "shift", "empty/full", "group"};
    return names[type];
  }

  void print(std::ostream &out, int rank, long long step, long long steps, int order, bool warmup, int sites,
             double fastSign, double greenSign, const function1D<double> &obs,
             const function1D<double> &blockOrders, const double *pairSum = nullptr) const {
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
      if (pairSum) {
        line << "  pair_d=";
        if (greenSign) line << *pairSum / greenSign;
        else line << "--";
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
      if (gx.calls) row("G_X(iw0) direct", gx, false);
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
    project(w, m, cl, w.inverse, -w.sign * probability / m.beta);
  }

  // In an exchange, the inverse changes globally. For an unchanged cut line,
  // however, its SVD kernel depends only on the two endpoints. Linearity lets
  // us project [(1-q) s_live B_live + q s_partner B_partner] just once.
  // Row equality includes every normalized atomic panel. An explicit end
  // matches only at the same flavor and time. No approximate time matching.
  void measureExchange(Weight &live, Weight &partner, double q, const Model &m, const ClusterData &cl) {
    live.invert();
    partner.invert();
    const size_t n = live.rows.size(), k = partner.rows.size();
    liveRow.assign(k, -1);
    liveEnd.assign(k, -1);
    auto rowKey = [](const Row &row) {
      return Endpoint{row.flavor, row.panels.empty() ? row.time : row.panels.front().l};
    };
    // Both configurations are already sorted by flavor and then by time.
    size_t r = 0, e = 0;
    for (size_t i = 0; i < k; ++i) {
      const Row &row = partner.rows[i];
      const Endpoint key = rowKey(row);
      while (r < n && rowKey(live.rows[r]) < key) ++r;
      if (r < n && live.rows[r] == row) liveRow[i] = r;
      while (e < n && live.ends[e] < partner.ends[i]) ++e;
      if (e < n && live.ends[e] == partner.ends[i]) liveEnd[i] = e;
    }

    combined.resize(live.inverse.size());
    const double liveWeight = (1. - q) * live.sign, partnerWeight = q * partner.sign;
    for (size_t i = 0; i < combined.size(); ++i)
      combined[i] = liveWeight * live.inverse[i];
    remaining = partner.inverse;
    for (size_t i = 0; i < k; ++i) {
      if (liveRow[i] < 0) continue;
      double *target = combined.data() + n * liveRow[i];
      for (size_t j = 0; j < k; ++j) {
        if (liveEnd[j] < 0) continue;
        target[liveEnd[j]] += partnerWeight * remaining[j + k*i];
        remaining[j + k*i] = 0.;
      }
    }
    // Only scratch coefficients were changed. Direct-frequency checks, pair_d,
    // spike tests and subsequent MC moves still see the original inverses.
    project(live, m, cl, combined, -1. / m.beta);
    project(partner, m, cl, remaining, -partnerWeight / m.beta);
  }

private:
  std::vector<int> liveRow, liveEnd;
  std::vector<double> combined, remaining;

  void project(const Weight &w, const Model &m, const ClusterData &cl,
               const std::vector<double> &coefficients, double signWeight) {
    int n = w.rows.size();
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
              double weight = signWeight * coefficients[j + n * i];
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
        const double *B = &coefficients[n * i];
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

public:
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
// Validate site order, spin/hole convention, bond channels and local translations
// before interpreting onsite minus opposite-corner as the normal X/Y channel.
inline bool isSiteNambuPlaquette(const Model &m, const ClusterData &cl) {
  if (cl.Nm != 4 || m.nf != 8 || cl.N_ifl != 1 || cl.ifl_dim[0] != 8 || cl.N_unique_fl != 6)
    return false;
  const int normal[] = {0, 1, 1, 2}, anomalous[] = {4, 3, 3, 5};
  for (int f = 0; f < 8; ++f) {
    if (m.within[f] != f || cl.Ns[m.state[1 << f]] - cl.Ns[m.state[0]] != (f < 4 ? 1 : -1))
      return false;
    for (int g = 0; g < 8; ++g) {
      int bond = (f ^ g) & 3, index = cl.tfl_index[0](g, f);
      bool pair = (f < 4) != (g < 4), hole = f >= 4 && g >= 4;
      if (cl.bfl_index[0][index] != (pair ? anomalous[bond] : normal[bond]) ||
          cl.sign[0][index] != (hole || (pair && bond == 2) ? -1 : 1) ||
          bool(cl.conjg[0][index]) != hole)
        return false;
    }
  }
  // The CIX enforces translation symmetry of the bath. The local energies
  // can still break it. The two primitive translations generate the plaquette.
  for (int state = 0; state < 256; ++state)
    for (int shift : {1, 2}) {
      int translated = 0;
      for (int f = 0; f < 8; ++f)
        if (state & (1 << f)) translated |= 1 << (f ^ shift);
      double a = m.energy[state], b = m.energy[translated];
      if (std::abs(a - b) > 64 * std::numeric_limits<double>::epsilon() *
                            std::max(1., std::max(std::abs(a), std::abs(b))))
        return false;
    }
  return true;
}

// Direct equal-time pairing additionally needs two translated representatives
// of each directed bond. The frequency-domain X/Y projection uses all rows.
inline bool canMeasurePairD(const Model &m, const ClusterData &cl) {
  if (!isSiteNambuPlaquette(m, cl)) return false;
  for (size_t k = 0; k < m.groups.size(); ++k) {
    int mask = m.groups[k], up = mask & 15, down = mask >> 4;
    // Two translated representatives per spin for each directed bond.
    if (m.annihilationMasks[k] || (up & down) || (up | down) != 15 ||
        std::bitset<4>(up).count() != 2)
      return false;
  }
  return true;
}

// A measurement of the normal X/Y channel on the site-ordered Nambu plaquette.
// The direct sum at the full measurement times is a control for the more
// frequent direct sum. Both use the live configuration, even when the main
// SVD numerator and sign are averaged over virtual spike-measurement partners.
class GXMeasurement {
  std::vector<double> endReal, endImag;
  Complex denseSum{}, fullSum{};
  long long denseCount = 0, fullCount = 0;

public:
  static constexpr const char *header = "# omega Re_GX Im_GX Re_GX_SVD Im_GX_SVD  (normal G_X = G_Y)";
  void measure(Weight &w, double beta, bool fullStep) {
    // A populated inverse also enables different determinant update paths.
    // If this diagnostic materializes an inverse, restore the previous cache
    // state afterwards so it cannot select a different Monte Carlo update.
    const bool hadInverse = !w.inverse.empty();
    w.invert();
    const size_t n = w.ends.size();
    const double omega = M_PI/beta;
    endReal.resize(n);
    endImag.resize(n);
    std::array<size_t,9> first{};
    // Weight builds end columns contiguously in flavor order. A marginalized
    // annihilation time uses its normalized panel phase, just as in measureGreen.
    for (size_t j = 0; j < n; ++j) {
      ++first[w.ends[j].first+1];
      Complex phase = w.columns.empty() ? std::polar(1., omega*w.ends[j].second)
                                        : std::conj(w.columns[j].phase(omega));
      endReal[j] = phase.real();
      endImag[j] = phase.imag();
    }
    std::partial_sum(first.begin(), first.end(), first.begin());
    Complex sum{};
    for (size_t i = 0; i < n; ++i) {
      const Row &row = w.rows[i];
      const int f = row.flavor;
      const double *column = w.inverse.data()+n*i;
      Complex end{};
      // Site order (00,10,01,11): f^3 is the opposite corner of this spin.
      for (int g : {f, f^3}) {
        double re = 0., im = 0.;
        for (size_t j = first[g]; j < first[g+1]; ++j) {
          re += column[j]*endReal[j];
          im += column[j]*endImag[j];
        }
        end += (g == f ? 1. : -1.) * Complex(re, im);
      }
      Complex term = row.phase(omega)*end;
      sum += f < 4 ? term : -std::conj(term);
    }
    // Average four origins and two physical spins. Normalize by the signed
    // full-measurement denominator only after pooling all MPI ranks.
    if (!hadInverse) w.inverse.clear();
    Complex signedGX = -double(w.sign)*sum/(8.*beta);
    denseSum += signedGX;
    ++denseCount;
    if (fullStep) {
      fullSum += signedGX;
      ++fullCount;
    }
  }

  void pool(int rank, int master) {
    std::array<double,4> sums{denseSum.real(), denseSum.imag(), fullSum.real(), fullSum.imag()};
    std::array<long long,2> counts{denseCount, fullCount};
#ifdef _MPI
    std::array<double,4> combined{};
    std::array<long long,2> samples{};
    MPI_Reduce(sums.data(), combined.data(), 4, MPI_DOUBLE, MPI_SUM, master, MPI_COMM_WORLD);
    MPI_Reduce(counts.data(), samples.data(), 2, MPI_LONG_LONG_INT, MPI_SUM, master, MPI_COMM_WORLD);
    if (rank != master) return;
    sums = combined;
    counts = samples;
#endif
    denseSum = {sums[0], sums[1]};
    fullSum = {sums[2], sums[3]};
    denseCount = counts[0];
    fullCount = counts[1];
  }

  bool write(double omega, dcomplex svdGX, double signSum, int interval) const {
    if (!denseCount || !fullCount || !signSum) return false;
    // (mean B_dense - mean B_full) / mean(sign_full). Use actual pooled
    // counts: warmup and production need not end on either measurement grid.
    Complex correction = (denseSum*(double(fullCount)/denseCount)-fullSum)/signSum;
    dcomplex improved = svdGX + dcomplex(correction.real(), correction.imag());
    std::ofstream out("G_X.dat");
    out << header << '\n'
        << "# interval=" << interval << " dense_samples=" << denseCount
        << " full_samples=" << fullCount << " signed_full_sum=" << std::setprecision(16) << signSum << '\n'
        << omega << " " << improved << " " << svdGX << '\n';
    out.close();
    if (!out) return false;
    (*xout) << "Normal G_X=G_Y at iw0 (Re,Im): " << improved << "  SVD: " << svdGX
            << "  direct sampling interval=" << interval << std::endl;
    return true;
  }
};

// Take (F(0+) - F(beta-))/2 directly in the cut-line estimator. For an
// integrated creation at t_i and an explicit annihilation at t_j, the limit
// of the time-difference kernel is the normalized atomic density p_i(t_j).
// The direct sum uses the same signed inverse and bond signs as measureGreen.
// The factor two accounts for the translated half of the creation flavors.
// This helper is called only after canMeasurePairD has checked that identity.
inline double signedPairD(Weight &w, const Model &m, const ClusterData &cl) {
  w.invert();
  int n = w.rows.size();
  double sum = 0.;
  for (int i = 0; i < n; ++i) {
    const Row &row = w.rows[i];
    if (row.panels.empty()) continue;
    double lo = row.panels.front().l, hi = row.panels.back().r;
    for (int j = 0; j < n; ++j) {
      auto [flavor, time] = w.ends[j];
      if (time <= lo || time >= hi) continue;
      int index = cl.tfl_index[0](flavor, row.flavor);
      if (cl.bfl_index[0][index] != 3) continue;
      for (const Panel &panel : row.panels)
        if (time < panel.r) {
          sum += cl.sign[0][index] * w.inverse[j + n*i] * panel.peak(time, time);
          break;
        }
    }
  }
  return -2. * w.sign * sum / (m.beta * cl.fl_deg[3]);
}

// Equal-time anomalous F has zero anticommutator: F(0+) = P and F(beta-) = -P.
// In the orthonormal basis, the least change of the coefficient vector lies
// in the span of the two endpoint vectors. The 2x2 Gram solve below is exact
// even when the discretized basis does not have perfect time-reflection parity.
struct PairEndpoints { double zero = 0., beta = 0.; };
inline PairEndpoints pairEndpoints(const functionb<double> &c, const SVDFunc &svd) {
  PairEndpoints value;
  for (int l = 0; l < c.size(); ++l) {
    value.zero += c[l] * svd(l,0);
    value.beta += c[l] * svd(l,-1);
  }
  return value;
}
inline void shiftPairEndpoints(functionb<double> &c, const SVDFunc &svd, double deltaZero, double deltaBeta) {
  double zz = 0., zb = 0., bb = 0.;
  for (int l = 0; l < c.size(); ++l) {
    double z = svd(l,0), b = svd(l,-1);
    zz += z*z;
    zb += z*b;
    bb += b*b;
  }
  double det = zz*bb - zb*zb;
  require(det > 1.e-12*zz*bb, "anomalous SVD basis cannot resolve both endpoints");
  double az = (bb*deltaZero-zb*deltaBeta)/det, ab = (zz*deltaBeta-zb*deltaZero)/det;
  for (int l = 0; l < c.size(); ++l) c[l] += az*svd(l,0) + ab*svd(l,-1);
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
#include "integrated_exchange_svd.h"

template <class Rand>
void CTQMC<Rand>::SampleIntegrated(long long steps, const std::string &selection, int rank, bool earlyReject,int checkNom,double energyRelTol,
                                        double spikeCutoff,const std::string& spikeChannels,unsigned measurementSeed, integrated_segment::PairedBath* paired, bool constrainPair,
                                        integrated_segment::GXMeasurement &gx, int gxInterval, const std::string& exchangeRef, double exchangeStrength) {
  using namespace integrated_segment;
  Model model(cluster, common::beta, selection, tau, Deltat, earlyReject, energyRelTol);
  require(!gxInterval || isSiteNambuPlaquette(model, cluster),
          "IntegratedGXInterval requires the translation-symmetric site Nambu plaquette");
  const bool measurePairD = canMeasurePairD(model, cluster);
  double pairSum = 0.;
  require(!constrainPair || (measurePairD && common::Qsvd && svd.lmax >= 2),
          "IntegratedPairConstraint needs a translation-symmetric site Nambu plaquette, complementary integrated creations, and at least two SVD modes");
  std::unique_ptr<ExchangeSvdMeasurement> exchange;
  if (!exchangeRef.empty())
    exchange.reset(new ExchangeSvdMeasurement(exchangeRef,model,cluster,measurementSeed));
  if (paired) paired->initialize(cluster, model, svd, spikeCutoff>0. || exchange != nullptr, constrainPair);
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
  long long exchangeMeasurements = 0;
  double totalPartnerShare = 0.;
  std::unique_ptr<SpikeMeasurement> spike, partnerSpike;
  if (spikeCutoff > 0.) {
    spike.reset(new SpikeMeasurement(model,cluster,spikeCutoff,spikeChannels,measurementSeed));
    if (exchange)
      partnerSpike.reset(new SpikeMeasurement(model,cluster,spikeCutoff,spikeChannels,measurementSeed+105697U));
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
  std::vector<double> spareMatrix, spareInverse; // dense trial storage for this walker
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
        const bool checkInverse = verify && (cand.updates > 0 || (cand.sameMatrix && !weight.inverse.empty()));
        if (cand.acceptMove(weight, logu, logq, spareInverse)) {
          if (checkInverse) {
            Weight exact(model, trial);
            require(cand.sign == exact.sign && std::abs(cand.logabs - exact.logabs) < 1e-7,
                    "accepted weight disagrees with a complete rebuild");
            for (size_t j = 0; j < cand.columnNorms.size(); ++j) {
              long double sum = 0.;
              for (size_t i = 0; i < cand.rows.size(); ++i)
                sum += std::abs(cand.matrix[i + j * cand.rows.size()]);
              require(cand.columnNorms[j] >= sum, "cached column norm underestimates its sum");
            }
            exact.invert();
            for (size_t i = 0; i < exact.inverse.size(); ++i)
              require(std::abs(cand.inverse[i] - exact.inverse[i]) <
                          1e-7 * (1. + std::abs(exact.inverse[i])),
                      "updated inverse disagrees with a complete rebuild");
          }
          c = std::move(trial);
          // Recycle the old matrix on acceptance and the trial matrix on rejection.
          if (!weight.matrix.empty())
            spareMatrix.swap(weight.matrix);
          if (!weight.inverse.empty())
            spareInverse.swap(weight.inverse);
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
    const bool fullStep = step % common::tsample == 0;
    if (gxInterval && (fullStep || step % gxInterval == 0)) {
      auto begin = Progress::Clock::now();
      gx.measure(weight, model.beta, fullStep);
      progress.gx.record(begin);
    }
    if (fullStep) {
      auto measureStart = Progress::Clock::now();
      auto addObservables = [&](Weight& member, double probability) {
        if (!projected || checkNom)
          measureGreen(member, model, cluster, projected ? checkOmega : iom, Gaver, probability);
        if (measurePairD) pairSum += probability * signedPairD(member, model, cluster);
        asign += probability * member.sign;
      };
      auto addGreen = [&](Weight& member, double probability) {
        if (projected) projected->measure(member, model, cluster, probability);
        addObservables(member, probability);
      };
      if (paired) paired->measure(c, weight, model, cluster);
      auto measureMember = [&](const Config& cfg, Weight& member, double share, SpikeMeasurement* filter) {
        if (share == 0.) return;
        if (filter) filter->measure(cfg, member, [&](Weight& w, double p) { addGreen(w, share*p); });
        else addGreen(member, share);
      };
      bool sharedProjection = false;
      auto measurePartner = [&](const Config& cfg, Weight& partner, double q) {
        // A spike replaces its member with a conditional average over virtual
        // times. Keep that entire estimator and its RNG on the ordinary path.
        sharedProjection = projected && q < 1. && weight.columns.empty() && partner.columns.empty()
            && (!spike || (spike->belowCutoff(weight) && partnerSpike->belowCutoff(partner)));
        if (sharedProjection) {
          projected->measureExchange(weight, partner, q, model, cluster);
          addObservables(partner, q);
        } else {
          measureMember(cfg, partner, q, partnerSpike.get());
        }
      };
      double partnerShare = 0.;
      if (exchange) {
        ++exchangeMeasurements;
        if (exchangeStrength > 0.)
          partnerShare = exchange->measure(c, weight, model, cluster, exchangeStrength, measurePartner);
        totalPartnerShare += partnerShare;
      }
      if (sharedProjection) {
        // The exchange callback restores the incoming inverse-cache state.
        // A full measurement normally leaves the live inverse ready to use.
        weight.invert();
        addObservables(weight, 1. - partnerShare);
      } else {
        measureMember(c, weight, 1. - partnerShare, spike.get());
      }
      progress.green.record(measureStart);
    }
    if (report)
      progress.print(*yout, rank, step, steps, n, false, cluster.Nm, asign_fast, asign, aver_observables,
                     kaver, measurePairD ? &pairSum : nullptr);
  }
  if (projected) projected->finish(svd,Gsvd);
  if (measurePairD) {
    PairEndpoints raw;
    if (projected) {
      for (int j = 0; j < cluster.N_baths(0); ++j)
        if (cluster.bfl_index[0][j] == 3) {
          auto endpoint = pairEndpoints(Gsvd[0][j], svd);
          double a = double(cluster.sign[0][j]) / cluster.fl_deg[3];
          raw.zero += a * endpoint.zero;
          raw.beta += a * endpoint.beta;
        }
      if (constrainPair) {
        // Distribute only the common d-wave correction. Keep the differences
        // among individual bond estimates. Compression then hits pairSum.
        for (int j = 0; j < cluster.N_baths(0); ++j)
          if (cluster.bfl_index[0][j] == 3) {
            auto &c = Gsvd[0][j];
            double sign = cluster.sign[0][j];
            shiftPairEndpoints(c, svd, sign*(pairSum-raw.zero), sign*(-pairSum-raw.beta));
          }
      }
    }
    double sums[] = {pairSum, asign, .5*(raw.zero-raw.beta)};
#ifdef _MPI
    MPI_Allreduce(MPI_IN_PLACE, sums, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (rank == 0) {
      std::ostringstream line;
      line << std::setprecision(15) << "Direct equal-time pair_d=";
      if (sums[1]) line << sums[0] / sums[1];
      else line << "--";
      line << "  signed numerator=" << sums[0] << "  signed denominator=" << sums[1];
      if (projected && sums[1]) line << "  pair_d_SVD_raw=" << sums[2]/sums[1];
      (*xout) << line.str() << std::endl;
    }
  }
  if (paired) paired->finish(cluster, svd, projected.get(), Gaver, pairSum);
  if (exchange)
    (*xout) << "IntegratedExchangeSVD rank " << rank << ": full measurements=" << exchangeMeasurements
            << " mean partner weight=" << (exchangeMeasurements ? totalPartnerShare/exchangeMeasurements : 0.) << std::endl;
  if (spike) spike->report(*yout);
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
