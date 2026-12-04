// Build with the same compiler/libraries as ctqmc, linking SMatrix1.cc.
// Include the production implementation, so these checks exercise its actual
// interpolation, interval ordering, determinant ratios, and inverse updates.
#define main ctqmc_unused_program_main
#include "../ctqmc.cc"
#undef main
#include <random>

static void require(bool condition, const char* message)
{
  if (!condition) throw std::runtime_error(message);
}

static void compare(const function2D<double>& actual,const function2D<double>& expected)
{
  require(actual.size_N()==expected.size_N(),"inverse size mismatch");
  for (int i=0; i<actual.size_N(); ++i)
    for (int j=0; j<actual.size_Nd(); ++j)
      require(fabs(actual(i,j)-expected(i,j))<2e-7*(1+fabs(expected(i,j))),"joint inverse differs from direct LU");
}

int main()
{
  common::beta=8; common::Qsvd=true; common::QHB2=false;
  common::cmp_vertex=false; common::minDeltat=0;
  mesh1D tau,omega,boson;
  tau.MakeEquidistantMesh(401,0.,8.);
  omega.MakeEquidistantMesh(4,M_PI/8,7*M_PI/8);
  boson.MakeEquidistantMesh(3,0.,M_PI/2);
  function2D<spline1D<double> > hybrid(2,2);
  function2D<spline1D<double>* > pointers(2,2);
  function2D<int> index(2,2);
  deque<int> vertex;
  auto set_hybrid=[&](bool singular_intermediate){
    for (int a=0; a<2; ++a)
      for (int b=0; b<2; ++b){
        hybrid(a,b).resize(tau.size());
        for (int i=0; i<tau.size(); ++i){
          double value=0;
          if (singular_intermediate) value=a==b ? 0.:-1.;
          else for (int m=0; m<12; ++m){
            double energy=-1.+.2*m;
            double v0=.2+.017*m, v1=.23+.013*m*(m%2 ? -1:1);
            value-=(a ? v1:v0)*(b ? v1:v0)*exp(-energy*tau[i])/(1+exp(-8*energy));
          }
          hybrid(a,b)[i]=value;
        }
        hybrid(a,b).splineIt(tau);
        pointers(a,b)=&hybrid(a,b); index(a,b)=2*a+b;
      }
  };
  set_hybrid(false);
  std::mt19937 generator(20261203);
  std::uniform_real_distribution<double> uniform(.01,7.99);
  for (int trial=0; trial<120; ++trial){
    MatrixM matrix;
    matrix.SetUp(128,tau,pointers,index,omega,8,vertex,0,0);
    nIntervals intervals;
    intervals.SetUp(128,omega,boson,8,2);
    int k=trial%4;
    auto insert=[&](double ts,int bs,double te,int be){
      int is,ie; intervals.Find_is_ie(ts,is,te,ie);
      intervals.InsertExponents(ts,is,bs,te,ie,be);
    };
    for (int i=0; i<k; ++i) insert(uniform(generator),generator()%2,uniform(generator),generator()%2);
    function2D<double> inverse,scratch,reference;
    Number old_det=matrix.RebuildMatrix(inverse,k,intervals,scratch);
    double ts1=uniform(generator),te1=uniform(generator),ts2=uniform(generator),te2=uniform(generator);
    int bs1=generator()%2,be1=generator()%2,bs2=generator()%2,be2=generator()%2;
    double sorted_ratio;
    require(matrix.AddTwoUpdateMatrix(inverse,k,bs1,ts1,be1,te1,bs2,ts2,be2,te2,intervals,sorted_ratio),"rank-two insertion failed");
    insert(ts1,bs1,te1,be1); insert(ts2,bs2,te2,be2);
    Number new_det=matrix.RebuildMatrix(reference,k+2,intervals,scratch);
    compare(inverse,reference);
    require(fabs(sorted_ratio-divide(new_det,old_det))<2e-7*(1+fabs(sorted_ratio)),"insertion determinant permutation sign");
    int is1=generator()%(k+2),ie1=generator()%(k+2);
    int is2=generator()%(k+1),ie2=generator()%(k+1);
    if (is2>=is1) ++is2;
    if (ie2>=ie1) ++ie2;
    require(matrix.RemoveTwoUpdateMatrix(inverse,k+2,is1,ie1,is2,ie2,sorted_ratio),"rank-two removal failed");
    intervals.RemoveExponents(is1,ie1);
    if (is1<is2) --is2;
    if (ie1<ie2) --ie2;
    intervals.RemoveExponents(is2,ie2);
    Number small_det=matrix.RebuildMatrix(reference,k,intervals,scratch);
    compare(inverse,reference);
    require(fabs(sorted_ratio-divide(small_det,new_det))<2e-7*(1+fabs(sorted_ratio)),"removal determinant permutation sign");
  }
  set_hybrid(true);
  MatrixM matrix;
  matrix.SetUp(32,tau,pointers,index,omega,8,vertex,0,0);
  nIntervals intervals;
  intervals.SetUp(32,omega,boson,8,2);
  function2D<double> inverse;
  inverse.resize(0,0);
  double ratio;
  require(matrix.AddTwoUpdateMatrix(inverse,0,0,.1,0,.3,1,.2,1,.4,intervals,ratio),"singular intermediate rejected");
  require(fabs(ratio+1)<1e-14 && fabs(inverse(0,1)-1)<1e-14,"singular intermediate inverse wrong");
  require(matrix.RemoveTwoUpdateMatrix(inverse,2,0,0,1,1,ratio),"singular intermediate removal failed");
  require(inverse.size_N()==0 && fabs(ratio+1)<1e-14,"removal to empty failed");
  ClusterData cluster;
  cluster.Enes.resize(1); cluster.Enes[0]=0;
  NOperators operators(7,cluster);
  require(!operators.full() && operators.full_for_trial(4),"four-operator capacity guard");
  operators.Resize(8);
  require(!operators.full_for_trial(4),"eight scratch slots should suffice");
  operators.Try_Add_2_Cd_2_C(0,.1,0,.2,1,.3,1,.4);
  std::cout<<"PASS: 120 native rank-two insertion/removal cases, singular intermediates, empty configuration, scratch capacity\n";
}
