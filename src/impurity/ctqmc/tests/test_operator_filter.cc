// Build like ctqmc, linking SMatrix1.cc. No Monte Carlo input is required.
#define main ctqmc_unused_program_main
#include "../ctqmc.cc"
#undef main
#include <stdexcept>

static void require(bool value, const char* message) {
  if (!value) throw std::runtime_error(message);
}
int main() {
  common::beta=8;
  ClusterData cluster;
  cluster.nsize=6;
  cluster.Enes.resize(1);
  cluster.Enes[0]=0;
  NOperators operators(100,cluster);
  operators.Empty.clear();
  operators.index.resize(6);
  const double times[6]={.1,.2,.2,.4,.8,.9};
  const int types[6]={0,1,0,1,0,1};
  for (int i=0;i<6;++i) {
    operators.index[i]=i;
    operators.time[i]=times[i];
    operators.type[i]=types[i];
  }
  for (double tau: {0.,.1,.15,.2,.25,.9,1.}) {
    int linear=0;
    while (linear<6 && times[linear]<=tau) ++linear;
    require(operators.UpperTime(tau)==linear,"upper bound mismatch");
  }
  require(operators.FindByTimeOrOrdinal(1,.2,0)==1,"coincident-time type fallback");
  require(operators.FindByTimeOrOrdinal(0,.2,1)==2,"coincident-time ordinal fallback");
  require(operators.FindByTimeOrOrdinal(1,.21,1)==3,"missing-time ordinal fallback");
  require(operators.FindByTimeOrOrdinal(0,.8,2)==4,"unique-time fast lookup");

  function2D<NState> left(6,80);
  const int lengths[6]={0,1,4,16,64,80};
  for (int i=0;i<6;++i) {
    left[i].resize(lengths[i]);
    for (int j=0;j<lengths[i];++j) left[i][j].istate=i+1;
  }
  for (int prefix: {0,1,3,4,15,16,63,64,79,80}) {
    int cut=prefix>=64?64:prefix>=16?16:prefix>=4?4:prefix>=1?1:0;
    vector<int> expected;
    for (int i=0;i<6;++i) if (lengths[i]>=cut) expected.push_back(i);
    require(operators.PrefixCandidates(prefix,left)==expected,"prefix sector ordering mismatch");
  }
  left[5].resize(0);
  operators.InvalidatePrefixCandidates();
  require(operators.PrefixCandidates(64,left)==vector<int>{4},"prefix cache invalidation failed");
  left[4][63].istate=0;
  operators.InvalidatePrefixCandidates();
  require(operators.PrefixCandidates(64,left).empty(),"empty shortlist must reject");
  // Cached-state shifts must exchange ownership without losing shape/data.
  NState a(2,3), b(4,1);
  a.istate=7; b.istate=9; a.exponent=1.25; b.exponent=-2.5;
  for (int i=0;i<2;++i) for (int j=0;j<3;++j) a.M(i,j)=10*i+j+.5;
  for (int i=0;i<4;++i) b.M(i,0)=i+20;
  const double* ap=a.M.MemPt(); const double* bp=b.M.MemPt();
  a.Swap(b);
  require(a.M.MemPt()==bp && b.M.MemPt()==ap,"state shift copied matrix storage");
  require(a.istate==9 && b.istate==7 && a.exponent==-2.5 && b.exponent==1.25,"state metadata swap");
  require(a.M.size_N()==4 && a.M.size_Nd()==1 && b.M.size_N()==2 && b.M.size_Nd()==3,"matrix shape swap");
  for (int i=0;i<2;++i) for (int j=0;j<3;++j) require(b.M(i,j)==10*i+j+.5,"swapped matrix data");
  for (int i=0;i<4;++i) require(a.M(i,0)==i+20,"swapped column data");
  NState released;
  released.ReleaseMemory();
  released.Swap(a);
  require(released.M.MemPt()==bp && a.M.size_N()==0,"released storage swap");
  std::cout<<"PASS: owning matrix buffer shifts and released storage\n";
  std::cout<<"PASS: time lookup, coincident-time fallback, ordered prefix candidates, invalidation, empty shortlist\n";
}
