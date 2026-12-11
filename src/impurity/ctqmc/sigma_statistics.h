#ifndef CTQMC_SIGMA_STATISTICS_H
#define CTQMC_SIGMA_STATISTICS_H

// In a Nambu bath the F rows still carry their insertion roles.
static void InsertionSelfEnergy(function2D<dcomplex>& sigma, const function2D<dcomplex>& g,
                                const function2D<dcomplex>& f, const ClusterData& cluster,
                                int first, int end)
{
  function1D<dcomplex> gf(g.size_N()), ff(f.size_N()), result(g.size_N());
  for (int im=first; im<end; ++im) {
    for (int fl=0; fl<gf.size(); ++fl) gf[fl] = g(fl,im);
    for (int fl=0; fl<ff.size(); ++fl) ff[fl] = f(fl,im);
    SelfEnergyFromInsertion(result, ff, gf, cluster);
    for (int fl=0; fl<gf.size(); ++fl) sigma(fl,im) = result[fl];
  }
}

static void DysonSelfEnergy(function2D<dcomplex>& sigma, const function2D<dcomplex>& g,
                            const ClusterData& cluster, const mesh1D& omega,
                            const function2D<dcomplex>& delta, double mu, int end,
                            function1D<bool>& nonzero, function1D<bool>& nonzerou)
{
  for (int ifl=0; ifl<cluster.N_ifl; ++ifl)
    nonzero[ifl] = Qnonzero(g[cluster.bfl_index[ifl][0]]);
  for (int fl=0; fl<g.size_N(); ++fl) nonzerou[fl] = Qnonzero(g[fl]);
  function2D<dcomplex> inverse(g.size_N(),end);
  inverse = 0.;
  for (int im=0; im<end; ++im) {
    for (int ifl=0; ifl<cluster.N_ifl; ++ifl)
      if (nonzero[ifl])
        Inverse_Gf(cluster.ifl_dim[ifl], cluster.N_unique_fl, cluster.bfl_index[ifl],
                   cluster.sign[ifl], cluster.conjg[ifl], im, g, inverse);
    for (int fl=0; fl<g.size_N(); ++fl) {
      sigma(fl,im) = nonzerou[fl]
        ? (dcomplex(0,omega[im])+mu)*cluster.Id.at(fl) - cluster.epsk[fl]
            - inverse(fl,im)/cluster.fl_deg[fl] - delta(fl,im)
        : dcomplex(0.);
    }
  }
}

#ifdef _MPI
// Compress communication to the measured representation (SVD coefficients
// or frequency samples). Each process computes just its own deleted estimate.
template<class T>
static void OtherRankSums(function2D<T>& others, const function2D<T>& local)
{
  others.resize(local.size_N(), local.size_Nd());
  for (int i=0; i<local.size_N(); ++i)
    for (int j=0; j<local.size_Nd(); ++j) others(i,j) = local(i,j);
  MPI_Allreduce(MPI_IN_PLACE, others.MemPt(), others.fullsize2()*(sizeof(T)/sizeof(double)),
                MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (int i=0; i<local.size_N(); ++i)
    for (int j=0; j<local.size_Nd(); ++j) others(i,j) -= local(i,j);
}

static void OtherRankSpectrum(function2D<dcomplex>& spectrum, SVDFunc& svd,
                              const function2D<dcomplex>& local_freq, const function2D<double>& local_coeff,
                              const vector<double>& sign, int nfreq)
{
  if (common::Qsvd) {
    function2D<double> coeff;
    OtherRankSums(coeff, local_coeff);
    spectrum.resize(coeff.size_N(),nfreq);
    for (int fl=0; fl<coeff.size_N(); ++fl) {
      spline1D<double> spline;
      svd.CreateSplineFromCoeff(spline, coeff[fl]);
      svd.MatsubaraFrequency(spectrum[fl], spline, nfreq);
    }
  } else {
    OtherRankSums(spectrum, local_freq);
  }
  for (int fl=0; fl<spectrum.size_N(); ++fl) {
    const double weight = sign[fl];
    if (weight!=0.) spectrum[fl] *= 1./weight;
  }
}

// Every row corresponds to Sig.outD, independent of the cutoff used for Sig.out.
static vector<double> DysonJackknife(const ClusterData& cluster, SVDFunc& svd, const mesh1D& omega,
                                     const function2D<dcomplex>& delta, double mu, int nom,
                                     const function2D<dcomplex>& local_g, const function2D<double>& coeff_g,
                                     const vector<double>& local_sign, const vector<double>& total_sign, int ranks)
{
  const int nfl = cluster.N_unique_fl;
  vector<double> sign(nfl+1);
  for (int i=0; i<=nfl; ++i) sign[i] = total_sign[i]-local_sign[i];
  function2D<dcomplex> g;
  // Qnonzero inspects up to ten frequencies of the original G spectrum.
  OtherRankSpectrum(g, svd, local_g, coeff_g, sign, min(omega.size(),max(10,nom)));

  vector<double> sample(2*nfl*nom, numeric_limits<double>::quiet_NaN());
  if (find(sign.begin(),sign.end(),0.)==sign.end()) {
    function2D<dcomplex> sigma(nfl,nom);
    function1D<bool> nonzero(cluster.N_ifl), nonzerou(nfl);
    DysonSelfEnergy(sigma,g,cluster,omega,delta,mu,nom,nonzero,nonzerou);
    for (int im=0; im<nom; ++im)
      for (int fl=0; fl<nfl; ++fl) {
        const int j = 2*(im*nfl+fl);
        sample[j] = sigma(fl,im).real();
        sample[j+1] = sigma(fl,im).imag();
      }
  }

  vector<double> mean(sample.size());
  MPI_Allreduce(sample.data(), mean.data(), sample.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (size_t j=0; j<sample.size(); ++j) sample[j] = sqr(sample[j]-mean[j]/ranks);
  MPI_Allreduce(MPI_IN_PLACE, sample.data(), sample.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (double& x : sample) x = sqrt(x*((ranks-1.)/ranks));
  return sample;
}
#endif
#endif
