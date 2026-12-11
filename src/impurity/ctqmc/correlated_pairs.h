#ifndef CTQMC_CORRELATED_PAIRS_H
#define CTQMC_CORRELATED_PAIRS_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// A strictly positive, normalized density on the imaginary-time circle.
// Five percent uniform support keeps the proposal broad and its discrete
// removal normalizers well conditioned even for widely separated endpoints.
class CorrelatedPairKernel {
  double beta_, width_, uniform_, flat_, norm_, peak_;
public:
  CorrelatedPairKernel(double beta, double width, double uniform_fraction=0.05)
    : beta_(beta), width_(width), uniform_(uniform_fraction), flat_(uniform_fraction/beta),
      norm_(-std::expm1(-beta/width)),
      peak_((1-uniform_fraction)/(2*(width*norm_))) {
    if (!(beta>0 && width>0 && std::isfinite(beta) && std::isfinite(width)
          && uniform_fraction>=0 && uniform_fraction<=1 && std::isfinite(peak_)))
      throw std::runtime_error("Invalid correlated-quartet time density");
  }
  double wrap(double t) const {
    t=std::fmod(t,beta_);
    if (t<0) t+=beta_;
    if (t>=beta_) t=0.; // rounding a tiny negative argument must not produce beta
    return t;
  }
  double density(double difference) const {
    const double d=wrap(difference);
    return flat_+peak_*(std::exp(-d/width_)+std::exp(-(beta_-d)/width_));
  }
  // Inverse sampling of the mixture, using one uniform random variate.
  double offset(double u) const {
    if (uniform_==1) return beta_*u;
    if (u<uniform_) return beta_*(u/uniform_);
    double v=(u-uniform_)/(1-uniform_);
    const bool positive=v<0.5;
    v=positive ? 2*v:2*v-1;
    v=std::min(v,std::nextafter(1.,0.));
    const double x=-width_*std::log1p(-v*norm_);
    return positive ? x:beta_-x;
  }
  // For sorted source/target endpoints, compute each row sum in O(n+m).
  // All exponential arguments are nonpositive; no cancellation of large
  // growing exponentials is used. The periodic image terms are explicit.
  std::vector<double> marginals(const std::vector<double>& source,
                                const std::vector<double>& target) const {
    const int n=source.size(), m=target.size();
    std::vector<double> result(n,0.), prefix(m+1,0.), suffix(m+1,0.);
    for (int j=0;j<m;++j) prefix[j+1]=prefix[j]+std::exp(-target[j]/width_);
    for (int j=m-1;j>=0;--j) suffix[j]=suffix[j+1]+std::exp(-(beta_-target[j])/width_);
    double left=0., previous=0.;
    int j=0;
    for (int i=0;i<n;++i) {
      const double s=source[i];
      while (j<m && target[j]<=s) {
        left=left*std::exp(-(target[j]-previous)/width_)+1.;
        previous=target[j++];
      }
      const double raw=left*std::exp(-(s-previous)/width_)
        +prefix[j]*std::exp(-(beta_-s)/width_)
        +suffix[j]*std::exp(-s/width_);
      result[i]=flat_*m+peak_*raw;
    }
    double right=0.; previous=beta_; j=m-1;
    for (int i=n-1;i>=0;--i) {
      const double s=source[i];
      while (j>=0 && target[j]>s) {
        right=right*std::exp(-(previous-target[j])/width_)+1.;
        previous=target[j--];
      }
      result[i]+=peak_*right*std::exp(-(previous-s)/width_);
    }
    return result;
  }
  double normalizer(const std::vector<double>& source,
                    const std::vector<double>& target) const {
    const std::vector<double> weights=marginals(source,target);
    double sum=0.; for (double w:weights) sum+=w;
    return sum;
  }
  template<class Rand>
  double choose(const std::vector<double>& source,const std::vector<double>& target,
                Rand& rng,int& is,int& ie) const {
    if (source.empty() || target.empty()) return 0.;
    const std::vector<double> weights=marginals(source,target);
    double sum=0.; for (double w:weights) sum+=w;
    if (!(sum>0) || !std::isfinite(sum)) return 0.;
    double coin=rng()*sum, cumulative=0.; is=source.size()-1;
    for (int i=0;i<int(source.size());++i) {
      cumulative+=weights[i];
      if (coin<cumulative) {is=i;break;}
    }
    std::vector<double> conditional(target.size());
    double row_sum=0.;
    for (int j=0;j<int(target.size());++j) {
      conditional[j]=density(target[j]-source[is]); row_sum+=conditional[j];
    }
    if (!(row_sum>0) || !std::isfinite(row_sum)) return 0.;
    coin=rng()*row_sum; cumulative=0.; ie=target.size()-1;
    for (int j=0;j<int(target.size());++j) {
      cumulative+=conditional[j];
      if (coin<cumulative) {ie=j;break;}
    }
    return sum;
  }
};

#endif
