// Determine which conditional creation-energy differences are independent.
// All energies passed here are relative to the Fock vacuum.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace integrated_segment {
struct EnergySeparation {
  double scale = 0., cutoff = 0., maxCorrection = 0., maxOmittedMixed = 0., rejectedCorrection = 0.;
  bool retriedStrict = false;

  // Test the mixed finite difference on *every* background. A three-body
  // interaction can vanish on the vacuum yet couple f and g when h is occupied.
  static std::vector<int> dependencies(const std::vector<double> &e, int nf, double bound,
                                       double &maxOmitted) {
    maxOmitted = 0.;
    std::vector<int> graph(nf);
    for (int f = 0; f < nf; ++f)
      for (int g = 0; g < f; ++g) {
        int a = 1 << f, b = 1 << g;
        long double largest = 0.;
        for (int n = 0; n < int(e.size()); ++n) {
          if (n & (a | b))
            continue;
          long double eab = e[n | a | b], ea = e[n | a], eb = e[n | b], e0 = e[n];
          largest =
              std::max(largest, std::max(std::abs((eab - eb) - (ea - e0)), std::abs((eab - ea) - (eb - e0))));
          if (largest > bound) {
            graph[f] |= b;
            graph[g] |= a;
            break;
          }
        }
        if (!(graph[f] & b))
          maxOmitted = std::max(maxOmitted, double(largest));
      }
    return graph;
  }

  // For an absent edge (f,g), impose the zero mixed difference on state n:
  // E(n) = E(n-f) + E(n-g) - E(n-f-g). All three subsets are already built.
  // This recurrence retains all interactions supported on cliques of the
  // candidate graph, including higher-body terms. All singletons are cliques,
  // so even inequivalent one-particle levels are retained exactly.
  static std::vector<double> project(const std::vector<double> &raw, const std::vector<int> &graph) {
    std::vector<double> result(raw);
    for (int n = 1; n < int(raw.size()); ++n) {
      for (int f = 0; f < int(graph.size()); ++f) {
        const int a = 1 << f, missing = (n ^ a) & ~graph[f];
        if (!(n & a) || !missing)
          continue;
        const int b = missing & -missing;
        result[n] = static_cast<long double>(result[n ^ a]) +
                    (static_cast<long double>(result[n ^ b]) - result[n ^ a ^ b]);
        break;
      }
    }
    return result;
  }

  // The row integrator evaluates the addition energy using only graph[f].
  // Independently certify this actual lookup on every occupation, to roundoff
  // even when the USER tolerance for changing the Hamiltonian is much larger.
  static bool validSlopes(const std::vector<double> &e, const std::vector<int> &graph, double roundoff) {
    for (int f = 0; f < int(graph.size()); ++f) {
      int bit = 1 << f;
      for (int n = 0; n < int(e.size()); ++n) {
        if (n & bit)
          continue;
        int local = n & graph[f];
        double difference = (e[n | bit] - e[n]) - (e[local | bit] - e[local]);
        if (!(std::abs(difference) <= roundoff))
          return false;
      }
    }
    return true;
  }

  void configure(std::vector<double> &energy, std::vector<int> &graph, double beta, double relativeTol) {
    const int nf = graph.size();
    for (int f = 0; f < nf; ++f)
      for (int n = 0; n < int(energy.size()); ++n)
        if (!(n & (1 << f)))
          scale = std::max(scale, std::abs(energy[n | (1 << f)] - energy[n]));
    cutoff = relativeTol * scale;
    require(std::isfinite(scale) && std::isfinite(cutoff), "nonfinite local energy scale or tolerance");
    const double roundoff = std::min(32 * nf * std::numeric_limits<double>::epsilon() * scale, 1e-11 / beta);
    // On failure, retry with only numerical roundoff, preserving genuine
    // interactions. Several individually small terms can exceed the user
    // budget in the same state. They may not be silently dropped together.
    for (double bound : {std::max(cutoff, roundoff), roundoff}) {
      graph = dependencies(energy, nf, bound, maxOmittedMixed);
      auto candidate = project(energy, graph);
      double error = 0.;
      for (size_t n = 0; n < energy.size(); ++n) {
        double d = std::abs(candidate[n] - energy[n]);
        if (!std::isfinite(d)) {
          error = std::numeric_limits<double>::infinity();
          break;
        }
        error = std::max(error, d);
      }
      if (error <= bound && validSlopes(candidate, graph, roundoff)) {
        maxCorrection = error;
        energy.swap(candidate);
        return;
      }
      if (bound == roundoff)
        break;
      retriedStrict = true;
      rejectedCorrection = error;
    }
    // Keep the original table. Only omit a dependency if its conditional
    // differences agree in the represented numbers. The all-edges fallback
    // also handles extreme cancellation in a sequence of differences.
    graph = dependencies(energy, nf, 0., maxOmittedMixed);
    if (!validSlopes(energy, graph, 0.))
      for (int f = 0; f < nf; ++f)
        graph[f] = (int(energy.size()) - 1) ^ (1 << f);
  }
};
} // namespace integrated_segment
