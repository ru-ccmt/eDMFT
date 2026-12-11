// Included after CTQMC and the signed trace routines are defined.
struct ExchangeReplacement {
  int type=0, slot=-1, flavor=0;
  double time=0.;
  vector<double> entry, product;
  ExchangeReplacement()=default;
  ExchangeReplacement(int endpoint,int subflavor,double before,double after,MatrixM& bath,
                      const nIntervals& interval,const function2D<double>& inverse)
    :type(endpoint),flavor(subflavor),time(after) {
    const int n=interval.size()/2;
    while (++slot<n && interval.time(type,slot)!=before) {}
    if (slot==n) throw std::logic_error("exchange endpoint missing from its bath");
    entry.resize(n); product.assign(n,0.);
    for (int i=0;i<n;++i)
      entry[i]=type==0 ? bath.Interp_Antiperiodic_Delta(flavor,interval.btype_e(i),after-interval.time_e(i))
                       : bath.Interp_Antiperiodic_Delta(interval.btype_s(i),flavor,interval.time_s(i)-after);
    for (int i=0;i<n;++i)
      for (int j=0;j<n;++j) {
        if (type==0) product[j]+=entry[i]*inverse(i,j);
        else product[i]+=inverse(i,j)*entry[j];
      }
  }
};

// Ratios in the original slot ordering. Sorting signs cancel against the
// chronological operator permutation; each cross-block transposition adds -1.
inline double ExchangeBathRatio(const ExchangeReplacement& a,const ExchangeReplacement& b,
                                const function2D<double>& inverse,MatrixM& bath) {
  if (a.slot<0 && b.slot<0) return 1.;
  if (a.slot<0) return b.product[b.slot];
  if (b.slot<0) return a.product[a.slot];
  if (a.type==b.type)
    return a.product[a.slot]*b.product[b.slot]-a.product[b.slot]*b.product[a.slot];
  const auto& row=a.type==0?a:b;
  const auto& col=a.type==0?b:a;
  double cross=bath.Interp_Antiperiodic_Delta(row.flavor,col.flavor,row.time-col.time);
  for (size_t i=0;i<col.entry.size();++i) cross-=row.product[i]*col.entry[i];
  return row.product[row.slot]*col.product[col.slot]+inverse(col.slot,row.slot)*cross;
}

struct ExchangeSwap {
  int position[2]={-1,-1};
  ExchangeReplacement replacement[2];
  void apply(NOperators& ops) const {
    if (position[0]>=0) ops.ExchangeTwo(position[0],position[1]);
  }
};

// Form the unchanged left and right products once for this conditional window.
// Topology rejects impossible sectors before any matrix multiplication.
class ExchangeTraceWindow {
  struct Ends { NState left,right; };
  vector<Ends> ends;
  int first,last;
  const NOperators& ops;
  const ClusterData& cl;
 public:
  ExchangeTraceWindow(int lo,int hi,const NOperators& operators,const ClusterData& cluster,
                      const function1D<NState>& initial)
      :first(lo),last(hi),ops(operators),cl(cluster) {
    int n=ops.size();
    NState state,evolved;
    for (int sector=0;sector<initial.size();++sector) {
      int l=initial[sector].istate,r=l;
      for (int i=0;i<lo && l;++i) l=cl.Fi(ops.typ(i),l);
      if (!l) continue;
      for (int i=n-1;i>hi && r;--i) r=cl.Fi(ops.typ_transpose(i),r);
      if (!r) continue;
      Ends e;
      state=initial[sector];
      for (int i=0;i<lo;++i) {
        evolved.Evolve(state,cl,ops.exp_(i));
        int op=ops.typ(i); state.apply(cl.FM(op),cl.Fi(op),evolved);
        if (state.empty()) break;
      }
      if (state.empty()) continue;
      e.left=state;
      state=initial[sector];
      for (int i=n-1;i>hi;--i) {
        evolved.Evolve(state,cl,ops.exp_(i+1));
        int op=ops.typ_transpose(i); state.apply(cl.FM(op),cl.Fi(op),evolved);
        if (state.empty()) break;
      }
      if (state.empty()) continue;
      e.right.Evolve(state,cl,ops.exp_(hi+1));
      ends.push_back(e);
    }
  }

  Number trace() const {
    Number total(0.);
    NState state,evolved;
    for (const Ends& e:ends) {
      int s=e.left.istate;
      for (int i=first;i<=last && s;++i) s=cl.Fi(ops.typ(i),s);
      if (s!=e.right.istate) continue;
      state=e.left;
      for (int i=first;i<=last;++i) {
        evolved.Evolve(state,cl,ops.exp_(i));
        int op=ops.typ(i); state.apply(cl.FM(op),cl.Fi(op),evolved);
        if (state.empty()) break;
      }
      if (!state.empty()) total+=state.ScalarProduct(e.right);
    }
    return total;
  }
};

template<class Rand>
void CTQMC<Rand>::ExchangeQuartet(long long step) {
  ++exchange_attempts;
  const int n=Operators.size();
  if (n<4) return;
  const double draw=rand()*exchange_channels.back().cumulative_weight;
  auto channel=std::upper_bound(exchange_channels.begin(),exchange_channels.end(),draw,
    [](double x,const ExchangeChannel& c){return x<c.cumulative_weight;});
  if (channel==exchange_channels.end()) channel=exchange_channels.end()-1;
  int op[2][2];
  for (int r=0;r<2;++r) for (int b=0;b<2;++b)
    op[r][b]=2*cluster.fl_from_ifl[channel->block[b]][channel->role[r].flavor[b]]+channel->role[r].type;

  // The circular window sees the union of each role's two operator labels.
  // All its color assignments therefore choose the same window in reverse.
  int pivot, limit=n;
  bool anchored=channel->anchored;
  if (anchored) {
    int tag[2][2];
    for (int r=0;r<2;++r) for (int b=0;b<2;++b)
      tag[r][b]=2*cluster.fl_from_ifl[channel->block[b]][channel->anchor[r].flavor[b]]+channel->anchor[r].type;
    vector<int> anchors;
    auto is_tag=[&](int actual,int role,int conjugate) {
      int t=actual^conjugate;
      return t==tag[role][0] || t==tag[role][1];
    };
    for (int p=0;p<n;++p) {
      int a=Operators.typ(p), b=Operators.typ((p+1)%n);
      bool match=false;
      for (int conjugate=0;conjugate<2;++conjugate) for (int r=0;r<2;++r)
        match |= is_tag(a,r,conjugate) && is_tag(b,1-r,conjugate);
      if (match) anchors.push_back(p);
    }
    if (anchors.empty()) return;
    pivot=anchors[std::min(int(anchors.size())-1,int(rand()*anchors.size()))];
    if (Operators.iifl(pivot).ifl!=Operators.iifl((pivot+1)%n).ifl) return;
    limit=n-2;
  } else pivot=std::min(n-1,int(rand()*n));
  vector<int> sites[2][2];
  int used[2]={};
  const int offset=anchored ? std::min(3,int(rand()*4)) : 0;
  for (int j=0;j<limit && (used[0]<3 || used[1]<3);++j) {
    int p=(pivot+j)%n;
    if (anchored) {
      // Half the windows straddle the anchor and a quarter use either side.
      bool left=offset==0 || (offset>=2 && (j+offset)%2==0);
      int distance=offset<2 ? j : j/2;
      p=left ? (pivot-1-distance+n)%n : (pivot+2+distance)%n;
    }
    for (int r=0;r<2;++r) if (used[r]<3) for (int b=0;b<2;++b)
      if (Operators.typ(p)==op[r][b]) {sites[r][b].push_back(p); ++used[r];}
  }
  for (const auto& role:sites) if (role[0].empty() || role[1].empty()) return;
  // Among <=3 endpoints every assignment preserving the populations differs
  // from the current one by at most one swap per role (including the identity).
  vector<ExchangeSwap> swaps[2];
  for (int r=0;r<2;++r) {
    swaps[r].emplace_back();
    for (int a:sites[r][0]) for (int b:sites[r][1]) {
      ExchangeSwap s; s.position[0]=a; s.position[1]=b;
      for (int side=0;side<2;++side) {
        int block=channel->block[side];
        s.replacement[side]=ExchangeReplacement(channel->role[r].type,channel->role[r].flavor[side],
          Operators.t(s.position[side]),Operators.t(s.position[1-side]),TMD[block],intervals[block],MD[block]);
      }
      swaps[r].push_back(std::move(s));
    }
  }
  const int cols=swaps[1].size();
  int first=n,last=-1;
  for (const auto& role:sites) for (const auto& side:role) for (int index:side) {
    first=min(first,index);last=max(last,index);
  }
  ExchangeTraceWindow window(first,last,Operators,cluster,npraStates);
  const Number original=window.trace();
  if (!original.mantisa) return; // A zero proposal weight has no incident edges.
  auto evaluate=[&](int k) -> ExchangeWeight {
    const auto& a=swaps[0][k/cols]; const auto& b=swaps[1][k%cols];
    int sign=(k/cols && k%cols)?1:-1;
    double log_bath=0.;
    for (int side=0;side<2;++side) {
      const int block=channel->block[side];
      double ratio=ExchangeBathRatio(a.replacement[side],b.replacement[side],MD[block],TMD[block]);
      if (!std::isfinite(ratio)) throw std::runtime_error("nonfinite quartet exchange determinant ratio");
      if (ratio==0.) {sign=0; break;}
      sign*=ratio>0?1:-1;
      log_bath+=std::log(std::abs(ratio));
    }
    if (!sign) return {};
    a.apply(Operators); b.apply(Operators);
    Number tr=window.trace();
    if (VerifyTwoPairs()) {
      Number ref=ComputeTraceFromScratch(Operators,npraStates,cluster);
      if (ref.mantisa!=0 && ref.exp_dbl()+log_bath>original.exp_dbl()-15 && std::abs(divide(tr,ref)-1.)>1e-7)
        throw std::runtime_error("exchange window disagrees with full local trace");
    }
    a.apply(Operators); b.apply(Operators);
    if (!tr.mantisa) return {};
    return {sign*((tr.mantisa>0)==(original.mantisa>0)?1:-1),
            log_bath+tr.exp_dbl()-original.exp_dbl()};
  };
  bool eligible=false;
  // The two-sided contraction and the native forward trace can truncate tiny
  // intermediate matrices differently at minF. Correct only the selected
  // edge using the native trace in both configurations, after stage one.
  double predicted=0.;
  auto correction=[&](int k,const ExchangeWeight& estimated) {
    const auto& a=swaps[0][k/cols];
    const auto& b=swaps[1][k%cols];
    int bath_sign=1;
    double bath_log=0.;
    for (int side=0;side<2;++side) {
      int block=channel->block[side];
      double d=ExchangeBathRatio(a.replacement[side],b.replacement[side],MD[block],TMD[block]);
      bath_sign*=d>0?1:-1;
      bath_log+=std::log(std::abs(d));
    }
    Number from=ComputeTraceFromScratch(Operators,npraStates,cluster);
    a.apply(Operators); b.apply(Operators);
    Number to=ComputeTraceFromScratch(Operators,npraStates,cluster);
    a.apply(Operators); b.apply(Operators);
    if (!from.mantisa || !to.mantisa || bath_sign*((to.mantisa>0)==(from.mantisa>0)?1:-1)>0)
      return 0.;
    predicted=bath_log+to.exp_dbl()-from.exp_dbl();
    return std::exp(std::min(0.,predicted-estimated.log_abs));
  };
  int k=ChooseExchangePartner(swaps[0].size(),cols,evaluate,rand,eligible,correction);
  if (eligible) ++exchange_candidates;
  if (k==0) return;

  double audit_log=0.;
  if (VerifyTwoPairs()) {
    function2D<double> inverse,scratch;
    for (int block:channel->block)
      audit_log-=TMD[block].RebuildMatrix(inverse,intervals[block].size()/2,intervals[block],scratch).exp_dbl();
    audit_log-=ComputeTraceFromScratch(Operators,npraStates,cluster).exp_dbl();
  }

  // Move existing slots, then rebuild just the two affected inverses. No
  // intermediate one-transposition state needs a nonzero trace or determinant.
  for (const ExchangeSwap* s:{&swaps[0][k/cols],&swaps[1][k%cols]}) {
    for (int side=0;side<2;++side) {
      const auto& rep=s->replacement[side];
      auto& interval=intervals[channel->block[side]];
      int p=s->position[side],typ=rep.type;
      double old=Operators.t(p);
      int i=0; while (i<interval.size()/2 && interval.time(typ,i)!=old) ++i;
      if (i==interval.size()/2) throw std::logic_error("exchange commit lost endpoint");
      int dest=interval.FindIndex_nearby(rep.time,typ,i);
      interval.MoveExponents(typ,old,i,rep.time,dest);
    }
    s->apply(Operators);
  }
  for (int block:channel->block) {
    int order=intervals[block].size()/2;
    Number det=TMD[block].RebuildMatrix(MD[block],order,intervals[block],tMD);
    detD[block]=det.dbl();
    if (VerifyTwoPairs()) audit_log+=det.exp_dbl();
    if (!common::Qsvd) TMD[block].CleanUpdateGf(MD[block],order,intervals[block],Mv,step);
  }
  matrix_element=UpdateStateEvolution(state_evolution_left,state_evolution_right,state_evolution_copy,
    0,n-1,Operators,npraStates,cluster,Trace,Prob,0,0);
  gsign=-gsign;
  if (VerifyTwoPairs() && std::abs(audit_log+matrix_element.exp_dbl()-predicted)>1e-7)
    throw std::runtime_error("quartet exchange weight ratio disagrees with complete determinant and trace");
  ++successful;
  ++exchange_accepted;
  InvalidateAverages();
  if (VerifyTwoPairs()) VerifyTwoPairState(step);
}
