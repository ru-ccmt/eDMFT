#ifndef CTQMC_GAP_PAIRS_H
#define CTQMC_GAP_PAIRS_H
#include <algorithm>
#include <cmath>
#include <vector>

struct GapEndpoint {
  double time;
  int type; // 0 creation, 1 annihilation
  int index; // position in the full bath's ordered list of this type
};
class EventGapProposal {
  double beta_;
  double wrap(double t) const {
    t=std::fmod(t,beta_); if (t<0) t+=beta_; if (t>=beta_) t=0.; return t;
  }
  double length(const std::vector<GapEndpoint>& points,int first,int last) const {
    return first==last ? beta_:wrap(points[last].time-points[first].time);
  }
public:
  explicit EventGapProposal(double beta):beta_(beta) {}
  template<class Rand>
  bool insert(const std::vector<GapEndpoint>& points,Rand& rng,
              double& start,double& end,double& factor) const {
    const int n=points.size();
    double low=0.,width=beta_;
    if (n) {
      const int anchor=std::min(n-1,int(n*rng()));
      low=points[anchor].time; width=length(points,anchor,(anchor+1)%n);
      if (!(width>0)) return false;
    }
    start=wrap(low+width*rng()); end=wrap(low+width*rng());
    factor=n ? width*width*n/(n+2.):beta_*beta_;
    return start!=end;
  }
  template<class Rand>
  bool remove(const std::vector<GapEndpoint>& points,Rand& rng,
              int& start,int& end,double& factor) const {
    const int n=points.size(); if (n<2) return false;
    int first,second,anchor=0;
    if (n==2) {first=0;second=1;}
    else {anchor=std::min(n-1,int(n*rng()));first=(anchor+1)%n;second=(anchor+2)%n;}
    if (points[first].type==points[second].type) return false;
    start=points[first].type==0 ? points[first].index:points[second].index;
    end=points[first].type==1 ? points[first].index:points[second].index;
    const double width=n==2 ? beta_:length(points,anchor,(anchor+3)%n);
    if (!(width>0)) return false;
    factor=n==2 ? 1/(beta_*beta_):n/((n-2.)*width*width);
    return true;
  }
};
#endif
