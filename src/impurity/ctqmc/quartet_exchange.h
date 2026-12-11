// Fixed-order exchanges. A channel names two bath blocks and two endpoint
// classes (start or end and the local flavor in each block).
#ifndef CTQMC_QUARTET_EXCHANGE_H
#define CTQMC_QUARTET_EXCHANGE_H
#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cmath>
struct ExchangeRole { int type, flavor[2]; };
struct ExchangeChannel { int block[2]; ExchangeRole role[2], anchor[2]; bool anchored=false; double cumulative_weight; };

template<class Dimensions>
ExchangeChannel ParseExchangeChannel(std::istream& in, const Dimensions& dim, double previous) {
  ExchangeChannel channel;
  double weight;
  if (!(in >> weight >> channel.block[0] >> channel.block[1]) ||
      !std::isfinite(weight) || weight<=0 || channel.block[0]==channel.block[1])
    throw std::runtime_error("exchange needs a positive weight and two distinct block indices");
  for (int block:channel.block) if (block<0 || block>=dim.size())
    throw std::runtime_error("exchange block outside CIX dimensions");
  auto read_role=[&](ExchangeRole& role) {
    std::string type;
    if (!(in >> type >> role.flavor[0] >> role.flavor[1]) || (type!="start" && type!="end"))
      throw std::runtime_error("expected (start|end flavor-in-first-block flavor-in-second-block) twice");
    role.type=type=="end";
    for (int i=0;i<2;++i) if (role.flavor[i]<0 || role.flavor[i]>=dim[channel.block[i]])
      throw std::runtime_error("exchange flavor outside CIX block");
  };
  for (auto& role:channel.role) read_role(role);
  for (int i=0;i<2;++i)
    if (channel.role[0].type==channel.role[1].type && channel.role[0].flavor[i]==channel.role[1].flavor[i])
      throw std::runtime_error("the two exchange roles must distinguish different endpoints in each block");
  std::string extra;
  if (in>>extra) {
    if (extra!="near") throw std::runtime_error("expected optional near clause");
    channel.anchored=true;
    for (auto& role:channel.anchor) read_role(role);
    // Anchor selection (including its conjugate) must be invariant under
    // replacing any exchange endpoint by its partner from the other block.
    for (auto a:channel.anchor) for (auto r:channel.role)
      if ((a.flavor[0]==r.flavor[0])!=(a.flavor[1]==r.flavor[1]))
        throw std::runtime_error("near and exchange roles map a shared flavor inconsistently");
  }
  channel.cumulative_weight=previous+weight;
  if (in>>extra || !std::isfinite(channel.cumulative_weight) || channel.cumulative_weight<=previous)
    throw std::runtime_error("unexpected extra field or unrepresentable exchange weight");
  return channel;
}

struct ExchangeWeight { int sign=0; double log_abs=0.; };
// Different choices in both roles means exactly four vertices change labels.
// The original and reverse neighborhoods belong to the same fixed window.
inline double ExchangeMass(const ExchangeWeight& a,const ExchangeWeight& b) {
  return a.sign*b.sign==-1 ? std::exp(std::min(0.,b.log_abs-a.log_abs)) : 0.;
}

// Index 0 in each role denotes its current assignment. Looking only at
// neighbors of the current and selected states avoids a second bath search.
template<class Evaluate,class Rand,class Correct>
int ChooseExchangePartner(int rows,int cols,Evaluate evaluate,Rand& random,bool& eligible,Correct correction) {
  const int count=rows*cols;
  std::vector<ExchangeWeight> weights(count);
  weights[0]={1,0.};
  for (int i=1;i<rows;++i)
    for (int j=1;j<cols;++j) weights[i*cols+j]=evaluate(i*cols+j);
  auto mass=[&](int from,int to) {
    if (from/cols==to/cols || from%cols==to%cols) return 0.;
    return ExchangeMass(weights[from],weights[to]);
  };
  double forward=0.;
  for (int j=1;j<count;++j) forward+=mass(0,j);
  eligible=forward>0.;
  if (!eligible) return 0;
  const double draw=random()*forward;
  double sum=0.;
  int chosen=0;
  for (int j=1;j<count;++j) {
    double m=mass(0,j);
    if (m==0.) continue;
    chosen=j;
    sum+=m;
    if (draw<sum) break;
  }
  double reverse=0.;
  for (int j=0;j<count;++j) {
    if (chosen/cols==j/cols || chosen%cols==j%cols) continue;
    if (j>0 && (j<cols || j%cols==0)) weights[j]=evaluate(j);
    reverse+=mass(chosen,j);
  }
  const double first=std::min(1.,forward/reverse);
  const double u=random();
  if (u>=first) return 0;
  // Conditional on reaching the second stage, u/first is uniform. The
  // correction is the true weight ratio divided by the window weight ratio.
  return u<first*correction(chosen,weights[chosen]) ? chosen:0;
}
#endif
