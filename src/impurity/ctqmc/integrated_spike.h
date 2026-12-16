// Conditional Green-function measurements in the partially integrated ensemble.
// This header follows the definitions of Model, Config and Weight.
#pragma once
#include <random>

namespace integrated_segment {
class SpikeMeasurement {
  struct Projection { double real = 0., imag = 0.; };
  struct Axis { int flavor, event; double lo, hi, probability; };
  struct Member { int position; double logMass; Complex signedMonitor; };

  const Model& model;
  double cutoff;
  std::vector<Projection> projection;
  std::mt19937_64 random;
  static constexpr int positions = 64;
  static constexpr int draws = 4;
  long long triggered = 0;
  double largestInput = 0., largestConditional = 0.;

  // Return the unsigned (configuration-level) monitor in physical CIX channel
  // conventions. The inverse carries no partition-function sign. Optionally
  // retain the contribution of each endpoint to choose a useful direction.
  Complex monitor(Weight& w, std::vector<Complex>* rows = nullptr,
                  std::vector<Complex>* ends = nullptr) const {
    int n = w.rows.size();
    if (!n) return {};
    w.invert();
    std::vector<Complex> endPhase(n);
    double omega = M_PI / model.beta;
    for (int j = 0; j < n; ++j)
      endPhase[j] = w.columns.empty() ? std::polar(1., omega * w.ends[j].second)
                                      : std::conj(w.columns[j].phase(omega));
    Complex sum{};
    for (int i = 0; i < n; ++i) {
      Complex phase = w.rows[i].phase(omega);
      int f = w.rows[i].flavor;
      for (int j = 0; j < n; ++j) {
        auto coeff = projection[f * model.nf + w.ends[j].first];
        if (coeff.real == 0. && coeff.imag == 0.) continue;
        Complex value = phase * endPhase[j] * w.inverse[j + n*i];
        Complex term(coeff.real * value.real(), coeff.imag * value.imag());
        sum += term;
        if (rows) { (*rows)[i] += term; (*ends)[j] += term; }
      }
    }
    require(std::isfinite(sum.real()) && std::isfinite(sum.imag()), "nonfinite spike monitor");
    return -sum / model.beta;
  }

  // The label order depends only on flavor and event order. It is therefore
  // the same at every virtual time. An integrated endpoint contributes its
  // score to the retained endpoints bounding its gap.
  std::vector<Axis> axes(const Config& c, Weight& w) const {
    std::vector<Complex> rows(w.rows.size()), ends(w.ends.size());
    monitor(w, &rows, &ends);
    std::vector<Axis> labels;
    int row = 0, end = 0;
    double peak = 0.;
    for (int f = 0; f < model.nf; ++f) {
      const auto& ev = c.events[f];
      int n = ev.size();
      bool selected = model.groups[c.group] & (1 << f);
      bool integratedCreation = !(model.annihilationMasks[c.group] & (1 << f));
      std::vector<double> score(n, 0.);
      for (int j = 0; j < n; ++j) {
        double mag = ev[j].second ? std::abs(rows[row++]) : std::abs(ends[end++]);
        if (selected && ev[j].second == integratedCreation) {
          int neighbors = (j > 0) + (j+1 < n);
          if (j > 0) score[j-1] += mag / neighbors;
          if (j+1 < n) score[j+1] += mag / neighbors;
        } else score[j] += mag;
      }
      for (int j = 0; j < n; ++j) {
        if (selected && ev[j].second == integratedCreation) continue;
        int stride = selected ? 2 : 1;
        double lo = j >= stride ? ev[j-stride].first : 0.;
        double hi = j+stride < n ? ev[j+stride].first : model.beta;
        double leverage = score[j] * std::sqrt(std::min(hi-lo, 2.));
        labels.push_back({f,j,lo,hi,leverage});
        peak = std::max(peak, leverage);
      }
    }
    require(std::isfinite(peak), "nonfinite spike endpoint score");
    double total = 0.;
    if (peak > 0.) {
      for (auto& a : labels) {
        double relative = a.probability / peak;
        a.probability = relative * relative;
        total += a.probability;
      }
    }
    for (auto& a : labels)
      a.probability = (total ? .995 * a.probability / total : .995 / labels.size()) + .005 / labels.size();
    return labels;
  }

  // Translate one retained time on a finite cyclic grid. On a selected
  // flavor, hold the auxiliary times at fixed fractions of their seam-split
  // gaps. The change of coordinates contributes one length ratio per gap.
  double translate(Config& c, const Axis& a, int k) const {
    auto& e = c.events[a.flavor];
    int j = a.event;
    double t = e[j].first, length = a.hi-a.lo;
    double x = a.lo + length * std::fmod((t-a.lo)/length + double(k)/positions, 1.);
    double logJac = 0.;
    if (model.groups[c.group] & (1 << a.flavor)) {
      if (j > 0) {
        double r = (x-a.lo)/(t-a.lo);
        e[j-1].first = a.lo + (e[j-1].first-a.lo)*r;
        logJac += std::log(r);
      }
      if (j+1 < int(e.size())) {
        double r = (a.hi-x)/(a.hi-t);
        e[j+1].first = a.hi - (a.hi-e[j+1].first)*r;
        logJac += std::log(r);
      }
    }
    e[j].first = x;
    return logJac;
  }

  Weight virtualWeight(const Config& c, const Config& trial, Weight& base, int f) const {
    Weight w(model, trial, &base, false, nullptr, 0., f, nullptr, &c);
    if (w.sign && (w.pending || w.pendingGap || w.pendingBoundary || w.pendingBorder))
      w.commitUpdate(base);
    return w;
  }

  template<class Add>
  void integrate(const Config& c, Weight& base, const Axis& a, size_t label,
                 double share, double& baseShare, Complex baseValue, Complex& conditional, Add& add) const {
    // A grid exactly on a gap boundary is a null set in continuous time,
    // but occurs in decimal restart files. Leave this entire orbit alone.
    double t = c.events[a.flavor][a.event].first;
    double h = (a.hi-a.lo)/positions, offset = std::remainder(t-a.lo,h);
    if (std::abs(offset) <= 16.*std::numeric_limits<double>::epsilon()*model.beta) {
      baseShare += share;
      conditional += share * baseValue;
      return;
    }

    // Given that this measurement triggered and label i was drawn, the
    // positive probability of member j is proportional to
    // |W_j| * J_j * p_i(C_j) * 1[|monitor_j| > cutoff]. Including BOTH the
    // trigger and the reverse label probability preserves the joint measure.
    // Moving from any member reconstructs the same 64-point orbit.
    std::vector<Member> members{{0,std::log(a.probability),baseValue}};
    double top = members.front().logMass;
    for (int k = 1; k < positions; ++k) {
      Config trial = c;
      double logJac = translate(trial,a,k);
      auto w = virtualWeight(c,trial,base,a.flavor);
      if (!w.sign) continue;
      Complex g = monitor(w);
      if (std::abs(g) <= cutoff) continue;
      auto other = axes(trial,w);
      double logMass = (w.logabs-base.logabs) + logJac + std::log(other.at(label).probability);
      require(std::isfinite(logMass), "nonfinite spike conditional weight");
      members.push_back({k,logMass,double(w.sign)*g});
      top = std::max(top, logMass);
    }
    double total = 0.;
    for (const auto& m : members) total += std::exp(m.logMass-top);
    // Rebuild only contributing members in a second pass. Space stays
    // bounded by one extra matrix. Each call measures the *full* Green
    // numerator and its sign with the same positive probability.
    for (const auto& m : members) {
      double p = share * std::exp(m.logMass-top)/total;
      conditional += p*m.signedMonitor;
      if (!m.position) baseShare += p;
      else if (p > 0.) {
        Config trial = c;
        translate(trial,a,m.position);
        auto w = virtualWeight(c,trial,base,a.flavor);
        add(w,p);
      }
    }
  }
public:
  SpikeMeasurement(const Model& m, const ClusterData& cl, double threshold,
                   const std::string& channels, unsigned seed)
      : model(m), cutoff(threshold), projection(m.nf*m.nf), random(seed) {
    // Coefficients multiply the signed/conjugated, degeneracy-averaged
    // columns of Gw.dat, in file order. Omitted trailing coefficients are zero.
    std::vector<double> coeff(cl.N_unique_fl, 0.);
    std::istringstream in(channels);
    std::string token;
    size_t count = 0;
    require(!channels.empty() && channels.back()!=',', "empty IntegratedSpikeChannels coefficient");
    while (std::getline(in,token,',')) {
      std::istringstream value(token);
      require(count < coeff.size() && (value >> coeff[count]) && value.eof() && std::isfinite(coeff[count]),
              "invalid IntegratedSpikeChannels coefficient or channel count");
      ++count;
    }
    require(std::any_of(coeff.begin(),coeff.end(),[](double v){return v!=0.;}), "empty spike projection");
    for (int f = 0; f < m.nf; ++f) for (int g = 0; g < m.nf; ++g) {
      int b = m.block[f];
      if (b != m.block[g]) continue;
      int ib = cl.tfl_index[b](m.within[g],m.within[f]), fl = cl.bfl_index[b][ib];
      double v = coeff[fl] * cl.sign[b][ib] / cl.fl_deg[fl];
      projection[f*m.nf+g] = {v,cl.conjg[b][ib] ? -v : v};
    }
  }
  // Inspect the trigger without drawing a label or recording a measurement.
  bool belowCutoff(Weight& w) const { return std::abs(monitor(w)) <= cutoff; }

  template<class Add>
  void measure(const Config& c, Weight& w, Add add) {
    Complex g = monitor(w);
    double magnitude = std::abs(g);
    if (magnitude <= cutoff) { add(w,1.); return; }
    ++triggered;
    largestInput = std::max(largestInput,magnitude);
    auto labels = axes(c,w);
    std::vector<double> p;
    for (const auto& a : labels) p.push_back(a.probability);
    std::discrete_distribution<size_t> choose(p.begin(),p.end());
    std::map<size_t,int> multiplicities;
    for (int r=0;r<draws;++r) ++multiplicities[choose(random)];
    double baseShare = 0.;
    Complex conditional{};
    for (const auto& item : multiplicities)
      integrate(c,w,labels[item.first],item.first,double(item.second)/draws,baseShare,double(w.sign)*g,conditional,add);
    largestConditional = std::max(largestConditional, std::abs(conditional));
    if (baseShare > 0.) add(w,baseShare);
  }
  void report(std::ostream& out) const {
    out << "Integrated spike measurements: triggered=" << triggered
        << " maximum triggered |G(iw0)|=" << largestInput
        << " maximum conditional |signed numerator|=" << largestConditional << std::endl;
  }
};
} // namespace integrated_segment
