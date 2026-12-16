#ifndef CTQMC_QUARTET_GAPS_H
#define CTQMC_QUARTET_GAPS_H

#include "gap_pairs.h"
#include "quartet_exchange.h"
#include <array>
#include <sstream>
#include <stdexcept>
#include <string>

struct GapQuartetChannel {
  std::array<int,2> block, start, end;
  double cumulative_weight;
};

// Each list is identified by its start and end flavors, possibly in different baths.
// Indices returned by EventGapProposal::remove belong to the corresponding bath.
template<class Interval>
std::vector<GapEndpoint> GapEndpoints(const Interval& starts, int start_flavor,
                                      const Interval& ends, int end_flavor) {
  std::vector<GapEndpoint> points;
  int i=0,j=0;
  const int ns=starts.size()/2, ne=ends.size()/2;
  points.reserve(ns+ne);
  // Starts and ends are individually time ordered. Preserve the original
  // sort for same-type ties, whose endpoint indices affect removal draws.
  bool same_type_tie = false;
  while (i<ns || j<ne) {
    while (i<ns && starts.btype_s(i)!=start_flavor) ++i;
    while (j<ne && ends.btype_e(j)!=end_flavor) ++j;
    if (i==ns && j==ne) break;
    if (i<ns && (j==ne || starts.time_s(i)<=ends.time_e(j))) {
      same_type_tie |= !points.empty() && points.back().type==0 && points.back().time==starts.time_s(i);
      points.push_back({starts.time_s(i),0,i}); ++i;
    } else {
      same_type_tie |= !points.empty() && points.back().type==1 && points.back().time==ends.time_e(j);
      points.push_back({ends.time_e(j),1,j}); ++j;
    }
  }
  if (same_type_tie) {
    points.clear();
    for (int i=0; i<ns; ++i)
      if (starts.btype_s(i)==start_flavor) points.push_back({starts.time_s(i),0,i});
    for (int i=0; i<ne; ++i)
      if (ends.btype_e(i)==end_flavor) points.push_back({ends.time_e(i),1,i});
    std::sort(points.begin(),points.end(),[](const GapEndpoint& a,const GapEndpoint& b){
      return a.time<b.time || (a.time==b.time && a.type<b.type);
    });
  }
  return points;
}

struct GapQuartetTrial {
  std::array<double,2> start_time{}, end_time{};
  std::array<int,2> start_index{}, end_index{};
  double log_ratio=0.;
};

template<class Intervals,class Rand>
bool ProposeGapQuartet(const Intervals& intervals, const GapQuartetChannel& channel,
                       bool crossed, bool insert, double beta, Rand& random, GapQuartetTrial& trial) {
  const EventGapProposal gap(beta);
  trial.log_ratio=0.;
  for (int start=0; start<2; ++start) {
    const int end=crossed ? 1-start : start;
    const auto points=GapEndpoints(intervals[channel.block[start]],channel.start[start],
                                   intervals[channel.block[end]],channel.end[end]);
    double factor;
    bool ok=insert ? gap.insert(points,random,trial.start_time[start],trial.end_time[end],factor)
                   : gap.remove(points,random,trial.start_index[start],trial.end_index[end],factor);
    if (!ok) return false; // A failed component rejects the entire trial.
    trial.log_ratio+=std::log(factor);
  }
  return true;
}

template<class Dimensions>
std::vector<GapQuartetChannel> ReadQuartetChannels(const std::string& text,const Dimensions& dimensions,
    std::vector<ExchangeChannel>* exchanges=nullptr, double* file_rate=nullptr) {
  std::vector<GapQuartetChannel> result;
  std::istringstream input(text);
  std::string line;
  for (int n=1; std::getline(input,line); ++n) {
    std::istringstream fields(line.substr(0,line.find('#')));
    fields>>std::ws;
    if (fields.eof()) continue;
    GapQuartetChannel c;
    double weight;
    std::string extra;
    const auto error=std::string("TwoKinksFile line ")+std::to_string(n);
    std::string kind;
    fields>>kind;
    if (kind=="QuartetExchange") {
      if (!file_rate || *file_rate>=0. || !(fields>>weight) || !(weight>=0. && weight<1.) || fields>>extra)
        throw std::runtime_error(error+": expected a single QuartetExchange probability in [0,1)");
      *file_rate=weight;
      continue;
    }
    if (kind=="exchange") {
      if (!exchanges) throw std::runtime_error(error+": exchange input unsupported here");
      try {
        double previous=exchanges->empty()?0.:exchanges->back().cumulative_weight;
        exchanges->push_back(ParseExchangeChannel(fields,dimensions,previous));
      } catch (const std::exception& e) { throw std::runtime_error(error+": "+e.what()); }
      continue;
    }
    fields.clear(); fields.seekg(0);
    if (!(fields>>weight>>c.block[0]>>c.start[0]>>c.end[0]>>c.block[1]>>c.start[1]>>c.end[1]) || fields>>extra)
      throw std::runtime_error(error+": expected weight followed by two (block start end) triples");
    if (!(weight>0.) || !std::isfinite(weight) || c.block[0]==c.block[1])
      throw std::runtime_error(error+": expected positive finite weight and distinct bath blocks");
    for (int k=0; k<2; ++k) {
      const int b=c.block[k];
      if (b<0 || b>=dimensions.size() || c.start[k]<0 || c.start[k]>=dimensions[b] ||
          c.end[k]<0 || c.end[k]>=dimensions[b])
        throw std::runtime_error(error+": block or flavor outside the CIX dimensions");
    }
    double previous=result.empty() ? 0. : result.back().cumulative_weight;
    c.cumulative_weight=previous+weight;
    if (!std::isfinite(c.cumulative_weight) || c.cumulative_weight<=previous)
      throw std::runtime_error(error+": weights exceed floating-point range");
    result.push_back(c);
  }
  if (result.empty() && (!exchanges || exchanges->empty()) && (!file_rate || *file_rate!=0.)) throw std::runtime_error("TwoKinksFile contains no channels");
  return result;
}
#endif
