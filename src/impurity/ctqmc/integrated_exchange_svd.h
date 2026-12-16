// Full-SVD measurement using virtual site exchanges ranked at the first Matsubara frequency.
// The Markov chain stays on its original configuration. Only signed measurements
// are averaged over an orbit, with its exact conditional probabilities.
#pragma once
namespace integrated_segment {
namespace anomalous_exchange {
// A symmetric interval starts with an invariant occupation mask and returns
// to the invariant subspace at its other end. Swapping the flavor histories
// on the closed interval is an involution, including in extended coordinates.
struct ExchangeMap {
  std::vector<std::pair<int, int>> pairs;
  bool invert = false;
};
struct XEvent {
  double t;
  int f;
  bool role;
};
struct XArc {
  int lo, hi;
};
struct XOrbit {
  ExchangeMap map;
  std::array<int, 8> to;
  std::vector<XEvent> ev;
  std::vector<XArc> arcs;
  XOrbit(const Config &c, const ExchangeMap &m) : map(m) {
    to.fill(-1);
    for (auto [f, g] : m.pairs) {
      to[f] = g;
      to[g] = f;
    }
    for (int f = 0; f < 8; ++f)
      if (to[f] >= 0)
        for (const auto &p : c.events[f])
          ev.push_back({p.first, f, p.second});
    std::sort(ev.begin(), ev.end(), [](auto &a, auto &b) { return a.t < b.t; });
    int mask = c.seam;
    auto invariant = [&]() {
      for (auto [f, g] : m.pairs)
        if ((((mask >> f) ^ (mask >> g)) & 1) != m.invert)
          return false;
      return true;
    };
    bool same = invariant();
    int first = -1;
    for (int i = 0; i < int(ev.size()); ++i) {
      if (i && ev[i].t == ev[i - 1].t) {
        arcs.clear();
        return;
      }
      mask ^= 1 << ev[i].f;
      bool now = invariant();
      if (same && !now)
        first = i;
      else if (!same && now && first >= 0) {
        arcs.push_back({first, i});
        first = -1;
      }
      same = now;
    }
  }
  Config flip(const Config &c, int label) const {
    Config cp = c;
    auto arc = arcs[label];
    for (auto [f, g] : map.pairs)
      for (int h : {f, g}) {
        auto &target = cp.events[h];
        target.clear();
        for (auto p : c.events[h])
          if (p.first < ev[arc.lo].t || p.first > ev[arc.hi].t)
            target.push_back(p);
      }
    for (int i = arc.lo; i <= arc.hi; ++i) {
      auto e = ev[i];
      cp.events[to[e.f]].push_back({e.t, bool(e.role ^ map.invert)});
    }
    for (auto [f, g] : map.pairs)
      for (int h : {f, g})
        std::sort(cp.events[h].begin(), cp.events[h].end());
    return cp;
  }
};
struct ProbeValue {
  double logmag, sign, residual;
};
struct DysonProbe {
  using C = std::complex<double>;
  const Model &model;
  Weight &base;
  int n;
  double omega, center;
  C coef[8][8];
  std::vector<C> sp, ep, left, right;
  std::vector<int> rf, ef;
  C total{};
  DysonProbe(const Model &m, const ClusterData &cl, Weight &w, const std::array<double, 13> &grad)
      : model(m), base(w), n(w.rows.size()), omega(M_PI / m.beta), sp(n), ep(n), left(8 * n), right(8 * n),
        rf(n), ef(n) {
    center = grad[12];
    for (int f = 0; f < 8; ++f)
      for (int g = 0; g < 8; ++g) {
        int j = cl.tfl_index[0](g, f), k = cl.bfl_index[0][j];
        coef[f][g] = C(grad[2 * k], cl.conjg[0][j] ? grad[2 * k + 1] : -grad[2 * k + 1]) *
                     double(cl.sign[0][j]) / double(cl.fl_deg[k]);
      }
    require(w.columns.empty(), "IntegratedExchangeSVD requires creation-only marginalization");
    w.invert();
    // Reuse the ordinary dense Green contraction in batched form. left[f,j]
    // is (B s_f)_j; right[f,i] is (h_f^T B)_i with channel coefficients.
    std::vector<double> s(16 * n), h(16 * n), sl(16 * n), hr(16 * n);
    for (int i = 0; i < n; ++i) {
      rf[i] = w.rows[i].flavor;
      sp[i] = w.rows[i].phase(omega);
      ef[i] = w.ends[i].first;
      ep[i] = std::polar(1., omega * w.ends[i].second);
      int k = 2 * rf[i];
      s[i + k * n] = sp[i].real();
      s[i + (k + 1) * n] = sp[i].imag();
      for (int f = 0; f < 8; ++f) {
        auto z = coef[f][ef[i]] * ep[i];
        h[i + 2 * f * n] = z.real();
        h[i + (2 * f + 1) * n] = z.imag();
      }
    }
    const double one = 1., zero = 0.;
    int nc = 16;
    if (n) {
      FNAME(dgemm)("N", "N", &n, &nc, &n, &one, w.inverse.data(), &n, s.data(), &n, &zero, sl.data(), &n);
      FNAME(dgemm)("T", "N", &n, &nc, &n, &one, w.inverse.data(), &n, h.data(), &n, &zero, hr.data(), &n);
    }
    for (int f = 0; f < 8; ++f)
      for (int i = 0; i < n; ++i) {
        left[f * n + i] = {sl[i + 2 * f * n], sl[i + (2 * f + 1) * n]};
        right[f * n + i] = {hr[i + 2 * f * n], hr[i + (2 * f + 1) * n]};
        if (rf[i] == f)
          total += sp[i] * right[f * n + i];
      }
  }
  double residual() const { return base.sign * (-total.real() / model.beta - center); }
  int locate(int f, double t, bool row) const {
    if (row) {
      auto it =
          std::lower_bound(base.rows.begin(), base.rows.end(), Endpoint{f, t},
                           [](const Row &r, const Endpoint &e) { return Endpoint{r.flavor, r.time} < e; });
      require(it != base.rows.end() && it->flavor == f && it->time == t && it->panels.empty(), "row lookup");
      return it - base.rows.begin();
    }
    auto it = std::lower_bound(base.ends.begin(), base.ends.end(), Endpoint{f, t});
    require(it != base.ends.end() && *it == Endpoint{f, t}, "end lookup");
    return it - base.ends.begin();
  }
  // Freeze other, analytically integrated panels when swapping the two
  // explicit endpoints. The resulting two-row/column Woodbury expression
  // is exact for that frozen matrix. The actual partner can have modified
  // panels and an atomic-action change. Exact extended weights are used later.
  ProbeValue predict(const XOrbit &o, int id) const {
    auto arc = o.arcs[id];
    auto a = o.ev[arc.lo], b = o.ev[arc.hi];
    bool rows = a.role;
    int k[2] = {locate(a.f, a.t, rows), locate(b.f, b.t, rows)};
    require(b.role == rows && arc.hi == arc.lo + 1 && a.f != b.f, "two endpoints required");
    int oldf[2] = {a.f, b.f}, newf[2] = {b.f, a.f};
    double sm[2][2] = {{1, 0}, {0, 1}};
    C u[2][8]{}, v[2][8]{};
    C value = total;
    for (int j = 0; j < 2; ++j) {
      if (rows) {
        value += sp[k[j]] * (right[newf[j] * n + k[j]] - right[oldf[j] * n + k[j]]);
        for (int f = 0; f < 8; ++f)
          u[j][f] = right[f * n + k[j]];
      } else {
        for (int f = 0; f < 8; ++f) {
          value += left[f * n + k[j]] * ep[k[j]] * (coef[f][newf[j]] - coef[f][oldf[j]]);
          v[j][f] = left[f * n + k[j]];
        }
      }
    }
    for (int j = 0; j < 2; ++j)
      for (int l = 0; l < n; ++l) {
        double diff;
        if (rows) {
          diff = base.rows[k[j]].entry(model.bath[newf[j] * 8 + ef[l]], base.ends[l].second, model.beta) -
                 base.matrix[k[j] + n * l];
          for (int f = 0; f < 8; ++f)
            v[j][f] += diff * left[f * n + l];
          for (int h = 0; h < 2; ++h) {
            double bc = diff * base.inverse[l + k[h] * n];
            sm[j][h] += bc;
            v[j][newf[h]] += bc * sp[k[h]];
            v[j][oldf[h]] -= bc * sp[k[h]];
          }
        } else {
          diff = base.rows[l].entry(model.bath[rf[l] * 8 + newf[j]], base.ends[k[j]].second, model.beta) -
                 base.matrix[l + n * k[j]];
          for (int f = 0; f < 8; ++f)
            u[j][f] += diff * right[f * n + l];
          for (int h = 0; h < 2; ++h) {
            double bc = base.inverse[k[h] + l * n] * diff;
            sm[h][j] += bc;
            for (int f = 0; f < 8; ++f)
              u[j][f] += bc * ep[k[h]] * (coef[f][newf[h]] - coef[f][oldf[h]]);
          }
        }
      }
    double det = sm[0][0] * sm[1][1] - sm[0][1] * sm[1][0];
    if (!std::isfinite(det) || std::abs(det) < 1.e-12)
      return {-30, 0, 0};
    for (int f = 0; f < 8; ++f)
      value -= (u[0][f] * (sm[1][1] * v[0][f] - sm[0][1] * v[1][f]) +
                u[1][f] * (-sm[1][0] * v[0][f] + sm[0][0] * v[1][f])) /
               det;
    // Canonical order contributes the parity of one row/column permutation.
    int sg = det > 0 ? -base.sign : base.sign;
    return {std::log(std::abs(det)), double(sg), sg * (-value.real() / model.beta - center)};
  }
};
using Label = std::pair<int, int>;
using DysonGradient = std::array<double, 13>; // six complex derivatives followed by their contraction with G_ref
inline std::array<XOrbit, 2> geometry(const Config &c) {
  return {XOrbit(c, ExchangeMap{{{1, 2}}, false}), XOrbit(c, ExchangeMap{{{4, 7}}, false})};
}
inline std::vector<Label> shortlist(const std::array<XOrbit, 2> &axes, std::mt19937_64 &rng) {
  std::vector<Label> labels, selected;
  std::vector<double> lengths;
  for (int l = 0; l < 2; ++l)
    for (size_t k = 0; k < axes[l].arcs.size(); ++k) {
      auto a = axes[l].arcs[k];
      const auto &first = axes[l].ev[a.lo], &last = axes[l].ev[a.hi];
      if (a.hi == a.lo + 1 && first.role == last.role && first.f != last.f) {
        labels.emplace_back(l, k);
        lengths.push_back(last.t - first.t);
      }
    }
  // Sampling by interval length excludes neither sign and is invariant under
  // relabeling the two endpoints. The same shortlist is kept for every member.
  for (int j = 0; j < std::min(int(labels.size()), 20); ++j) {
    int i = std::discrete_distribution<int>(lengths.begin(), lengths.end())(rng);
    lengths[i] = 0.;
    selected.push_back(labels[i]);
  }
  return selected;
}
// Estimate the change in the scalar atomic factor. Between the two explicit
// events the occupations on the exchanged flavors are complementary. Swapping
// them toggles exactly those two bits. A dependent integrated row also needs
// its new gap normalization. Reuse makePanels' mass integral on the old panel
// partition split at the two exchanged times. This is only a proposal score.
inline double exchangeAtomicLogRatio(const Timeline &path, const Model &m, const Weight &w,
                                     const XOrbit &axis, int label) {
  const auto arc = axis.arcs[label];
  const auto &first = axis.ev[arc.lo], &last = axis.ev[arc.hi];
  const double lo = first.t, hi = last.t;
  const int bits = (1 << first.f) | (1 << last.f);
  double change = 0.;
  int pos = int(std::upper_bound(path.t.begin(), path.t.end(), lo) - path.t.begin()) - 1;
  for (; pos < int(path.t.size()) && path.t[pos] < hi; ++pos) {
    double next = pos + 1 < int(path.t.size()) ? path.t[pos + 1] : m.beta;
    double dt = std::min(hi, next) - std::max(lo, path.t[pos]);
    int state = path.mask[pos];
    change += dt * (m.energy[state] - m.energy[state ^ bits]);
  }
  // The constructor restricts this channel to integrated creations. All columns are explicit.
  for (const Row &row : w.rows) {
    if (row.panels.empty() || !(m.dep[row.flavor] & bits)) continue;
    const double left = row.panels.front().l, right = row.panels.back().r;
    if (right <= lo || left >= hi) continue;
    double exponent = 0., atReference = 0., peak = 0., integral = 0.;
    auto integrate = [&](double start, double end) {
      if (end <= start) return;
      int state = path.at(start);
      if (lo <= start && start < hi) state ^= bits;
      double slope = m.slope(row.flavor, state);
      if (start <= row.time && row.time <= end) atReference = exponent + slope * (row.time - start);
      double next = exponent + slope * (end - start), top = std::max(exponent, next);
      if (top > peak) {
        integral *= std::exp(peak - top);
        peak = top;
      }
      integral += mass(end - start, slope) * std::exp(top - peak);
      exponent = next;
    };
    for (const auto &panel : row.panels) {
      double start = panel.l;
      for (double cut : {lo, hi}) {
        if (start < cut && cut < panel.r) {
          integrate(start, cut);
          start = cut;
        }
      }
      integrate(start, panel.r);
    }
    change += peak + std::log(integral) - atReference - std::log(right - left) - row.logCorrection;
  }
  return change;
}

// Each entry is one explicit arc or two disjoint arcs. All are reversible
// for this SAME length-weighted shortlist. Predict their determinant and
// Green changes from single-arc updates, then score the squared change in
// the signed linearized Dyson observable. Only one exact partner is built.
inline std::vector<double> contrastScores(const Config &cfg, Weight &member, const Model &m, const ClusterData &cl,
                                          const DysonGradient &gradient, const std::array<XOrbit, 2> &axes,
                                          const std::vector<Label> &labels, const std::vector<Label> &choices) {
  DysonProbe probe(m, cl, member, gradient);
  const double base = probe.residual(), unsignedBase = member.sign * base;
  struct Prediction { double logRatio, change; int parity; };
  std::vector<Prediction> single;
  Timeline path;
  path.build(cfg, m, (1 << m.nf) - 1, 0.);
  for (auto [lane, arc] : labels) {
    auto v = probe.predict(axes[lane], arc);
    double logRatio = v.logmag + exchangeAtomicLogRatio(path, m, member, axes[lane], arc);
    single.push_back({logRatio, v.sign ? v.sign * v.residual - unsignedBase : 0., int(v.sign) * member.sign});
  }
  std::vector<double> scores;
  for (auto [i, j] : choices) {
    auto prediction = single[i];
    if (j >= 0) {
      prediction.logRatio += single[j].logRatio;
      prediction.change += single[j].change;
      prediction.parity *= single[j].parity;
    }
    double predicted = prediction.parity * member.sign * (unsignedBase + prediction.change);
    double contrast = (predicted - base) / (std::abs(base) + .25);
    double overlap = 1. / (1. + std::exp(std::min(700., -prediction.logRatio)));
    double score = overlap * std::min(25., contrast * contrast);
    // The positive floor retains reverse support. The cap applies only to
    // selection probabilities. The final correction uses the full observable.
    scores.push_back(.001 + (std::isfinite(score) ? score : 0.));
  }
  return scores;
}

} // namespace anomalous_exchange

class ExchangeSvdMeasurement {
  anomalous_exchange::DysonGradient gradient{};
  std::mt19937_64 rng;

public:
  ExchangeSvdMeasurement(const std::string& path, const Model& m, const ClusterData& cl, unsigned seed)
      : rng(seed + 78912344U) {
    require(isSiteNambuPlaquette(m, cl) && m.groups.size() == 1 && m.groups[0] == 105 &&
                !m.annihilationMasks[0],
            "Anomalous exchange needs a site Nambu plaquette and integrated creations 0+,3+,5+,6+");
    // Only the PRIOR first-frequency Green function sets the ranking direction.
    // The ensemble averages below use current-bath weights. A different reference
    // changes efficiency without changing the signed expectations.
    std::ifstream input(path);
    std::string line;
    bool found = false;
    function2D<dcomplex> g(6, 1);
    while (std::getline(input, line)) {
      size_t start = line.find_first_not_of(" \t\r");
      if (start == std::string::npos || line[start] == '#')
        continue;
      std::istringstream row(line);
      double freq, re, im;
      require(bool(row >> freq) && std::isfinite(freq) && freq > 0.,
              "Invalid reference Green-function frequency");
      for (int j = 0; j < 6; ++j) {
        require(bool(row >> re >> im) && std::isfinite(re) && std::isfinite(im),
                "Expected six complex site Nambu reference channels");
        g(j, 0) = dcomplex(re, im);
      }
      std::string extra;
      require(!(row >> extra) || extra[0] == '#', "Unexpected extra reference Green-function columns");
      found = true;
      break;
    }
    require(found, "Could not read anomalous-exchange reference Green function");
    // Differentiate G^{-1} exactly: d(G^{-1}) = -G^{-1} dG G^{-1}.
    // Project the resulting matrix onto the real anomalous X component.
    function2D<dcomplex> mat(8, 8), inv(8, 8);
    for (int i = 0; i < 8; ++i)
      for (int j = 0; j < 8; ++j) {
        int pos = 8 * i + j, fl = cl.bfl_index[0][pos];
        mat(i, j) = (cl.conjg[0][pos] ? g(fl, 0).conj() : g(fl, 0)) * cl.sign[0][pos];
      }
    require(inv.Inverse(mat) == 0, "Singular reference Green function");
    for (int ix = 0; ix < 12; ++ix) {
      int fl = ix / 2;
      double derivative = 0.;
      for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
          int k = 8 * i + j;
          if (cl.bfl_index[0][k] != 3)
            continue;
          for (int a = 0; a < 8; ++a)
            for (int b = 0; b < 8; ++b) {
              int v = 8 * a + b;
              if (cl.bfl_index[0][v] != fl)
                continue;
              auto dg = ix % 2 ? dcomplex(0, cl.conjg[0][v] ? -1. : 1.) : dcomplex(1., 0.);
              derivative -=
                  2. * cl.sign[0][k] * cl.sign[0][v] * (inv(i, a) * dg * inv(b, j)).real() / cl.fl_deg[3];
            }
        }
      require(std::isfinite(derivative), "Nonfinite anomalous Dyson gradient");
      gradient[ix] = derivative;
      gradient[12] += derivative * (ix % 2 ? g(fl, 0).imag() : g(fl, 0).real());
    }
  }

  template<class PartnerMeasurement>
  double measure(const Config& c, Weight& live, const Model& m, const ClusterData& cl,
                 double strength, PartnerMeasurement measurePartner) {
    using namespace anomalous_exchange;
    auto axes = geometry(c);
    const auto labels = shortlist(axes,rng);
    if (labels.empty()) return 0.;
    // Each candidate flips either one interval or two disjoint intervals.
    // Flipping preserves the lengths, order and membership of the shortlist.
    std::vector<Label> choices;
    for (int i = 0; i < int(labels.size()); ++i) {
      choices.emplace_back(i,-1);
      for (int j = 0; j < i; ++j) choices.emplace_back(i,j);
    }
    auto probabilities = [&](const Config& cfg, Weight& w, const std::array<XOrbit,2>& coords) {
      auto scores = contrastScores(cfg,w,m,cl,gradient,coords,labels,choices);
      double norm = std::accumulate(scores.begin(),scores.end(),0.);
      for (double& score : scores) score /= norm;
      return scores;
    };
    const bool hadInverse = !live.inverse.empty();
    auto forward = probabilities(c,live,axes);
    size_t choice = std::discrete_distribution<size_t>(forward.begin(),forward.end())(rng);
    auto [first, second] = choices[choice];
    auto flip = [&](const Config& member, int index) {
      auto [lane, arc] = labels[index];
      return axes[lane].flip(member,arc);
    };
    Config other = flip(c,first);
    if (second >= 0) other = flip(other,second);

    Weight partner(m,other,&live);
    double share = 0.;
    if (partner.sign) {
      if (partner.pending || partner.pendingBorder || partner.pendingGap || partner.pendingBoundary)
        partner.commitUpdate(live);
      const auto reverse = probabilities(other,partner,geometry(other));
      // The scores only propose a partner. Its conditional probability
      // uses both exact absolute weights and the reverse selection probability.
      const double odds = partner.logabs-live.logabs + std::log(reverse[choice])-std::log(forward[choice]);
      share = strength / (1. + std::exp(-odds));
      if (share > 0.) measurePartner(other,partner,share);
    }
    if (!hadInverse) live.inverse.clear();
    return share;
  }
};
} // namespace integrated_segment
