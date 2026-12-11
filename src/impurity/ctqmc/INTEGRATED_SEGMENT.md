# Integrating segment endpoint times in CT-HYB

Use this mode for a density-density impurity when the hybridization determinant changes sign as an operator time moves. It sums the signed contributions on each selected time interval before taking their absolute value for Metropolis sampling. An individual inverse hybridization matrix can develop a pole at a determinant zero. The signed Green-function numerator involves a cofactor and stays finite there.

## Signed CIX endpoints

`IntegratedFlavors 0+,3+,5-,6-` integrates the creation times of CIX
flavors 0 and 3 and the annihilation times of flavors 5 and 6. A bare
index means creation, so existing inputs remain valid. Each occurrence
is integrated between its surrounding same-flavor endpoints, with the
usual split at the thermal seam. Groups separated by `|` may choose
different roles. Each flavor may appear once per group and the selected
flavors must satisfy the existing local-energy independence test.

The signs refer to operators in the supplied CIX. For the site Emery
normal electron CIX the example integrates physical down annihilations.
For the superconducting Nambu CIX the same physical endpoints are
`0+,3+,5+,6+` because creating a down hole removes a down electron.

For a marginalized column the code reverses the bath lag and the atomic
slope. If both ends of a matrix entry move, their independent atomic
weights give a convolution in the relative time. The code integrates its
piecewise smooth density across the spline knots and the fermionic wrap.
The same two-endpoint density enters the SVD projection. Direct Matsubara
measurement factors into the two averaged Fourier phases.

With `iterate_pd.py` the signed list can be the value of `--segment-sampling`
itself. The legacy `--integrated-endpoints mixed` still generates the
normal down-hole CIX, so signed indices supplied with that switch are read
in that down-hole basis.

## Running the Emery plaquette

Add `--segment-sampling integrated` to the usual `iterate_pd.py normal` or `iterate_pd.py sc` command. This selects the real-space Cu basis and the GH Dyson estimator. The default integrated flavors are `0,3,5,6`. In the superconducting CIX these are the up particles on sites 0 and 3 and the down holes on sites 1 and 2. This selects one member of the onsite interaction on each Cu. The ordinary sampler is the default.

For direct CTQMC runs, use the following entries in PARAMS.

```text
mode GH
Segment 1
SegmentSampling integrated
IntegratedFlavors 0,3,5,6
```

The flavor numbers are zero-based indices in the CIX. A complete occupation basis with one state per atomic block is required. The solver checks the creation/annihilation algebra and the dependence of the atomic energies on the selected occupations. Two flavors can share a group if their mixed energy difference vanishes for every configuration of the other occupations. Off-diagonal bath elements, including anomalous Nambu elements represented by the CIX, are retained.

A single fixed group suffices to sample the partition function. To sample alternative integration choices as an additional Monte Carlo variable, supply groups separated by a vertical bar, for example `--integrated-flavors '0,3,5,6|1,2,4,7'`. Every group must satisfy the independence condition. The single checkerboard group above was used in the plaquette tests.

## Weight and Green-function estimator

For the creation-only choice, at fixed annihilation times and thermal-boundary occupations, each selected creation time lies between neighboring annihilations of its flavor. Intervals that meet the thermal boundary are split at zero or beta to keep the boundary occupation fixed. On each interval, the time-dependent part of the local weight is a piecewise exponential. Breakpoints occur when the occupation of an interacting flavor changes. Independence makes these factors separable for all selected rows.

For a factor with integral Z_i and normalized density p_i(t), the solver replaces determinant row i by

    Dbar[i,j] = integral dt p_i(t) D[i,j](t).

The determinant is multilinear in its rows. Multiplying det(Dbar) by the local normalization factors therefore gives the signed integral of the original weight. The solver retains a uniform auxiliary start in each interval of length L_i, which accounts for the factor 1/L_i in its sampling density. This lets the birth, death and shift proposals operate on an ordinary segment configuration. The checkpoint records the occupations at the time boundary, including full and empty flavors that have no operators.

In the Green-function numerator the cofactor associated with a start is independent of that row. Thus the ordinary creation phase is replaced by its average over p_i, and the estimator uses the inverse of Dbar. The bath and phase integrals use the solver's imaginary-time cubic spline, the fermionic boundary condition, and the local exponential on each panel. A near-singular low-rank determinant update falls back to a fresh factorization. Set `CTQMC_VERIFY_INTEGRATED=1` in a short diagnostic run to check updated weights and inverses against full rebuilds.

The solver caches the exponentially weighted spline primitive for each local energy slope. For a partial cell of width h it evaluates a Taylor expansion when |slope| h ≤ 1 and uses the analytic exponential moment elsewhere. A uniform lookup table locates the original spline knots, including crossings of the diagonal causality floor. Local proposals copy contiguous runs of unchanged matrix elements and evaluate the changed rows and columns. Exactly zero bath channels bypass this evaluation. These optimizations apply automatically in integrated mode.

For a whole atomic panel, the width and atomic energy slope are fixed as
the bath time argument shifts. Inside a single spline cell the solver
reuses four exponential moments, one for each cubic coefficient. Across
cells it reuses the full-panel exponential decay. Partial panels and panels
straddling the fermionic wrap use the corresponding subinterval integrals.
Each walker recycles one dense trial buffer after the Metropolis decision.

## Rejecting an integrated proposal before building its matrix

Both tests run automatically with `SegmentSampling integrated`. Set
`IntegratedEarlyReject 0` in `PARAMS` to evaluate the determinant ratio
for every valid proposal. The default is `1`. The switch applies only to the
integrated sampler. Both settings use the same bath spline, local exponential
integrals, proposals, estimators and Metropolis acceptance rule.

### The decision that can be made early

Write the absolute extended weight as `L |det D|`, where `L > 0` includes the
atomic path weight, integrated row masses and uniform auxiliary-start
factors. Rows of `D` correspond to creations, columns to annihilations.
Given a proposed configuration, compute its local factor and draw one
uniform number `u`. With `q = q(reverse)/q(forward)`, Metropolis accepts if

    R = |det D_new / det D_old| > T = u L_old / (q L_new).

If an upper bound on `R` is strictly below `T`, we can reject before allocating
the new matrix. If the comparison is inconclusive, the solver builds the
trial and compares its weight with the **same** `u`. Drawing a second random
number would change the transition probabilities. The sign of an accepted
configuration still comes from its signed determinant and local fermion sign.

### 1. Removal joining two neighboring integration intervals

Suppose removing an annihilation at column `j` joins two adjacent intervals
of its own flavor into one. Call their old rows `Lrow` and `Rrow`. Removing
an event of this flavor leaves its own local energy slope unchanged, because
that slope depends only on the *other* flavors. Restrict the normalized
density of the joined interval to each old interval and integrate it. The
two probabilities `pL, pR` sum to one. On every surviving column,

    joined row = pL Lrow + pR Rrow.

The determinant is linear in this row. Keeping the left child removes the
right row and column `j`. Keeping the right child removes the left row and
the same column. Since the two rows are adjacent their cofactors have
opposite signs. For `B = inverse(D_old)` this gives

    R = |pL B[j,right] - pR B[j,left]|.

Only two cached inverse entries and two atomic masses are needed. The
minus sign matters precisely when these terms nearly cancel. The code
checks the flavor, both outer endpoints, the common boundary, and the
normalization. A gap that crosses the thermal seam without this exact
tiling takes the ordinary path. The same row identity saves integrals
when the trial needs its matrix. On the reverse insertion the code
integrates the lighter child and recovers the heavier by subtraction and
division by its mass, which is at least one half up to roundoff. It directly
integrates entries on the newly inserted column. After eight successive
reconstructions in a row's ancestry it refreshes the changed row directly
from the spline to limit accumulated subtraction error.

#### Determinant and accepted inverse for a tiling

For adjacent children at rows `L,R` with masses `u,v`, temporarily
replace the two rows by `u*L + v*R` and `R - L`. Moving the difference
row and boundary column `b` to the end leaves the smaller matrix `D`
as the upper-left block. Denote its inverse by `B`. For insertion the
new border consists of column `z`, row `w^T`, and corner `d`. The
signed insertion ratio is

    (-1)^(R+b) * (d - w^T B z) / (u+v).

The reverse removal uses the two inverse entries in the merge formula
above, with the same parity. An accepted insertion uses the bordered
inverse formula. An accepted removal eliminates the difference column
and boundary row of the transformed inverse with a single outer product.
The inverse still costs quadratic work. The proposal probabilities,
integration weights and sampling measure are unchanged.

This specialization is automatic when the intervals tile, the cached
inverse is available, and the inverse-error and pivot checks pass.
Other cases use the general low-rank update or full factorization. The
limit on consecutive updates and the reconstruction-depth limit still
apply. `IntegratedEarlyReject` controls the optional rejection bounds
independently of the inverse update.

#### Shifting the shared boundary at fixed order

Suppose an interior end moves while the outer endpoints of its two neighboring
integrated rows stay fixed. On every surviving column, both partitions
integrate the same normalized parent row:

    P = u L + v R = u' L' + v' R'.

Continuity at the cut gives `u p_L(cut) = v p_R(cut)`, with `u+v=1`.
Evaluate the lighter trial child directly and obtain the heavier one from
this identity. Compute the entire moved column directly, since its
annihilation time has changed.

For the determinant and inverse, add `(v-v') (R-L)` to both old rows.
This shear has determinant one. The remaining two independent changes are
the child difference row and the moved boundary column. The determinant
lemma reduces their ratio to a 2-by-2 determinant. On acceptance a rank-two
Woodbury update constructs the inverse. In the following formulas, each
matrix row is indexed by a creation interval and column b by the moved end.
Let A be the sheared old matrix and C its inverse. Write the exact trial as

    D' = A + d w^T + z e_b^T,   d = -v' e_L + u' e_R.

On surviving columns, w is the change in the difference R-L. Set w[b]=0
and take z as the entire difference between trial and sheared boundary
columns so their intersection is counted once. With U=[d,z] and
V=[w,e_b], the signed ratio and accepted inverse are

    K = I_2 + V^T C U,
    det(D') / det(D_old) = det(K),
    B' = C - (C U) K^(-1) (V^T C).

The shear changes only two inverse columns. The implementation constructs
their corrections inside the final inverse update and avoids materializing C.

The solver checks that the two
adjacent rows tile the same interval, that the other indices stay aligned,
and that their reconstruction depth is below eight. A small or uncertain
2-by-2 determinant uses the general update. A seam change, additional
changed rows, or a scheduled dense refresh follows the ordinary assembly
path. The method is independent of flavor names and proposal probabilities.

### 2. Bounding a cofactor expansion

When a proposal changes one row at fixed order, let `i` be the *old* row
being replaced, and `v[j]` the trial entries in old column order. Up to a
common sign from reordering, its determinant ratio is `sum_j v[j] B[j,i]`.
A single-column replacement uses the transpose of this contraction. A plain
deletion of row `i` and column `j` has ratio `|B[j,i]|`.

A deletion can also rewrite one surviving row. Let `a,b` label the two
unmatched old rows, `j` the deleted column, and `v[k]` the replacement row
on surviving old columns `k`. Expanding along the replacement leaves a
two-row, two-column minor of the old matrix. Jacobi's complementary-minor
identity gives

    R = |sum_{k != j} v[k] (B[j,a] B[k,b] - B[j,b] B[k,a])|.

The relative signs are fixed **before** bounding the sum. Each integrated
`v[k]` is an average of a bath spline against a positive, normalized local
density. Thus the range of the bath on its time interval encloses `v[k]`.
When the interval crosses the annihilation time, take the union of the
ordinary positive-time range and the **negated** range of the wrapped
negative-time piece. A point row can simply use its exact bath value.

For a cubic spline cell `c0 + c1 t + c2 t² + c3 t³` of width `h`,
the four Bernstein coefficients are `c0`, `c0+h c1/3`,
`c0+(2h c1+h² c2)/3`, and the value at `h`. The cubic stays between
the smallest and largest of these numbers. Its knot values alone could
miss an interior extremum. The solver tabulates unions of these ranges
over 128 time bins after applying the diagonal bath floor. Including a
whole cell at a bin boundary can only widen the bound.

Multiply each entry interval by its signed cofactor (reverse the endpoints
for a negative coefficient) and add them to get `[lo,hi]`. If
`max(|lo|,|hi|)` is below the cutoff with numerical slack, reject. Otherwise
evaluate up to eight entries exactly, widest weighted intervals first,
and retest after each. Eight limits the work spent trying to prove a
rejection. It is independent of the accuracy of the eventual integral.
For example, if the signed cofactor sum lies in `[-0.03, 0.07]`
and the draw requires `R > 0.10`, the entire interval can be rejected
provided the numerical margin is smaller than 0.03. At a threshold of
0.05 the same interval allows acceptance and needs further evaluation.
Trials outside these geometries use the ordinary determinant calculation.

### Numerical checks and reading the log

The identities and range enclosures hold in exact arithmetic. With a
floating-point updated inverse, the implementation adds a safety margin
before rejecting. It accounts for the sizes of both terms of a subtractive
minor, estimates inverse error from the matrix and inverse 1-norms and
the age of the inverse, and falls back on nonfinite or poorly conditioned
cases. The allowance on the cached inverse is an error estimate. The
independent rebuild check below can test it on a saved configuration.
Screening uses an already available inverse at old order 48 or above,
with fewer than 64 successive low-rank updates. If the inverse is absent,
the solver proceeds directly to the ordinary trial.

The per-rank progress line reports `gap merge=rejected/tested` and
`cofactor=rejected/tested` for the current sampling phase.
`after refinement` is the subset of cofactor rejections that required
one or more exact entries. Each proposal is tested by at most one
mechanism, so the two rejection counts may be added. Divide that sum by
the number of Monte Carlo proposals to get the fraction of all steps
that skipped trial matrix construction.

For a short audit, run with `CTQMC_VERIFY_INTEGRATED=1` in the environment.
Each early rejection is checked against independently rebuilt old and
trial matrices at the original draw. For the other proposals the
existing full-rebuild checks compare signs, log weights, and accepted
low-rank inverses. Disable the audit for timing runs.


## Exact updates after a change of expansion order

A segment insertion or removal changes one annihilation column. It can also change the normalized creation rows of other flavors. On retained columns, collect the old rows that are still identical into a set `I`, the other old rows into `J`, and the replacement rows of the new matrix into `K`. Let `B` be the old inverse. The common equations already fix the corresponding coordinates and can be eliminated before taking a determinant.

For a removal, pad the replacement rows with zeros in the deleted column `b` to obtain `R`. Stack `R B[:,J]` above `B[b,J]` to form a square matrix `S`. Its last equation enforces a zero solution coordinate at the deleted column. For an insertion, let `R` contain the replacement rows restricted to the old columns. Write the added column as `z` on the common rows and `d` on the new rows. Form `S` from the columns of `R B[:,J]` followed by `d - R B[:,I] z`. In both directions the ratio is `det(S)` times the row and column permutation signs. For an accepted move the same small system gives the trial inverse, with one unit right-hand side per column. See `integrated_border_update.h` for both constructions. This uses only matrix identities and applies to off-diagonal baths. Large borders, uncertain inverse updates and periodic refreshes use the existing fallback paths.

## Atomic-energy tolerance and verified updates

`IntegratedEnergyRelTol` is a dimensionless input for the integrated sampler.
It defaults to `1e-6`. Use `1e-7` for a tighter energy tolerance or `0` for
roundoff-only detection. The solver measures the scale in the input energy
units, using the largest absolute energy change on adding a single flavor to
any occupation. This includes the chemical-potential term and is invariant
under a common shift of all atomic energies. A scale of 10 eV and a relative
tolerance of 1e-6 give an absolute cutoff of 0.00001 eV (0.01 meV).

For each pair of flavors the solver checks its mixed energy difference on
every background occupation, including occupied backgrounds where three-body
and higher interactions can appear. For a candidate independent pair it
constructs an energy table satisfying
`E(n+f+g) = E(n+f) + E(n+g) - E(n)`. It preserves every one-flavor energy,
including inequivalent onsite levels. A table is accepted only if the
maximum change of **any** Fock-state energy is within the cutoff (with a
roundoff allowance). The solver also verifies the reduced lookup of every
addition energy against this table to numerical roundoff. If the proposed
projection fails either check, it retries at roundoff precision. This avoids
accumulating several individually tolerable errors into a large energy shift.

A nonzero correction samples a slightly different Hamiltonian. Cold starts,
cached and fully rebuilt weights, measurements of the atomic energy, and the
mapped states of the Hubbard-I tail all use the accepted corrections. The
CIX on disk is unchanged. At initialization the log gives the energy scale,
cutoff, maximum state-energy correction, largest mixed difference omitted,
and beta times the maximum correction. The last quantity bounds the change
of the *bare atomic log weight* along an occupation path. The bound does
not extend to the relative error of a signed observable.

For a further speedup the code checks whether the table separates into disjoint
flavor groups. It reconstructs every state from the connected components
to roundoff before reusing the other components' atomic actions. The log
lists the verified components or reports `Integrated atomic action: full
timeline`. Independent simultaneous creation-time integrations may also
exist within one connected component; the selected flavors must pass their
own pair-independence checks. The full bath matrix still contains its
off-diagonal hybridizations.

The relative cutoff applies only to atomic energies. The remaining shortcuts
have independent conditions:

- A spectator row may be reused when its auxiliary time and gap boundaries
  agree and the occupations affecting its slope agree over that interval,
  including the thermal seam. The additional checks start at order 48.
- A split, merge or shifted boundary reconstructs a row only when a
  single-flavor move tiles the required intervals and its row/column matches
  pass. The retained rows of a bordered update must match in order and the
  added/deleted column must align. Ill-conditioned updates or periodic
  refreshes use the normal fallback. No flavor equivalence enters these
  determinant identities.
- Cached bath integrals use the actual panel width and slope. The SVD projection
  integrates the supplied basis splines. BLAS multiplies the same matrices as
  the scalar loops. None of these operations compares two orbitals' energies.
- Early rejection uses cofactor or gap bounds and an allowance for error in
  the cached inverse. The range identities are exact in real arithmetic;
  the floating-point inverse allowance is an estimate. A diagnostic replay
  with `CTQMC_VERIFY_INTEGRATED=1` independently rebuilds trial weights.

## Measurements and restarts

### SVD projection and direct-frequency check

For a p–d run, `--segment-sampling integrated` uses 30 SVD modes and a
spectral cutoff of 14 by default. Choose the rank with `--svd-lmax`
and the energy cutoff with `--svd-cutoff`. Set `--svd-lmax 0` for
the direct Matsubara estimator. The integration of the partition function
and the saved segment configurations are common to both measurements.

For direct CTQMC invocation, add the following to the integrated GH
`PARAMS`. Omitting `svd_lmax` or setting it to zero selects direct measurement.

```text
svd_lmax 30
svd_L 14
IntegratedCheckNom 4
```

In SVD mode `Gcoeff.dat` holds the signed, MPI-pooled orthonormal
coefficients and `Gw.dat` their reconstruction on the first `nom`
Matsubara frequencies. The same projected Green function feeds the Dyson
self-energy and the rank jackknife in `Sig.outD.error`. The latter
estimates statistical error at fixed rank. Vary the SVD rank to check
truncation error. The optional `Gw.direct.dat` contains the direct
Fourier estimator on the same configurations and measurement schedule,
with the same channel compression and signed normalization. The default
is the first four frequencies, capped at `nom`. Set `IntegratedCheckNom 0`
or `--integrated-check-nom 0` to skip the additional measurement. The
p–d driver archives each check as `imp/Gw.direct.dat.N` alongside `Gw.dat.N`.

For start row `i` and end `j`, the spline is evaluated at the lag
`x = t_end[j] - t_start[i]`. For a negative lag, use `x + beta` and
reverse the sign. A point row deposits its inverse-matrix weight at that
lag. In an integrated row, each atomic panel has density proportional
to `exp(a t_start)`. In lag coordinates its slope is therefore `-a`.
The solver splits any panel at the fermionic wrap and accumulates

    integral dx p(x) [1, u, u^2, u^3],    u = (x - knot) / cell_width

in each intersected spline cell, multiplied by the signed inverse-matrix
entry and the usual factor `-1/beta`. These four moments suffice for
every SVD mode because every basis function is cubic on that cell.
For whole cells both the moments and the exponential decay are cached for
each encountered atomic slope. Partial cells use analytic exponential
moments, with a Taylor expansion near zero slope. After sampling, one
contraction with each mode's cubic coefficients produces the projections.
The projection uses the same splines as ordinary CTQMC. Finite SVD rank
is the controllable approximation in the measurement.



The integrated chain uses segment insertions and removals, endpoint shifts, and flips of empty/full occupations. `PChangeOrder` controls insert/remove versus endpoint-shift proposals after the boundary-occupation and optional group moves. Keep it strictly between zero and one for sampling with all three proposals. Ordinary quartet and exchange proposals belong to the ordinary chain.

The integrated chain writes the first `nom` Matsubara frequencies to `Gw.dat` using the selected Green-function estimator. It uses the usual pooled signed MPI average, GH self-energy and high-frequency completion. With more than ten ranks it writes Dyson errors on the measured mesh to `Sig.outD.error`. Dynamic vertex, dynamic susceptibility, and Bulla insertion measurements require the ordinary solver. The usual `tsample` and `tsampleFast` control full Green-function and equal-time measurements, respectively.

At each `Ncout` interval, at the end of warmup, and at the last step, the sampler reports progress to the rank log (in MPI, `nohup_imp.out.000` for rank zero). The timing table resets after warmup. Each proposal row includes selecting the move, evaluating the trial, and committing it if accepted. The equal-time and Green-function rows give the cost of `tsampleFast` and `tsample`, including calls on rejected configurations. The rows show call count, calls as a percentage of phase steps, acceptance within each proposal, elapsed seconds, percentage of phase wall time, and mean microseconds per call. The residual wall time includes histogram and reporting overhead. Measurement calls can occur on the same step as a proposal.

Production reports include cumulative signed density per impurity site (`n_imp/site`, Cu `n_d` for the Emery driver), spin per site, the solver's `chiS0` and `chiD`, signed mean expansion order and its kinetic energy estimate per cluster. `<s>` and `<s>_G` use their respective measurement schedules. These live estimates describe the reporting rank. The final solver outputs pool signed measurements across MPI ranks.

Ordinary segment checkpoints with the same CIX and beta can initialize this mode. Integrated checkpoints use the same endpoint format with an additional line for the thermal-boundary occupations and group. The ordinary solver reads the endpoints when switching back. Allow equilibration when changing the sampling distribution.

## Validation

`tests/test_integrated_segment.py` compares the measured impurity density and Green function with a finite Anderson model solved by exact diagonalization. It also reconstructs an off-diagonal hybridization determinant and Matsubara Green function from a saved configuration. Run it with the Python interpreter that has NumPy installed.

For the beta=60 superconducting Emery baths from iterations 51 and 52, eight short replicas per bath gave mean signs of 0.52 and 0.47 with the single checkerboard group, compared with 0.11 and 0.14 with ordinary sampling. The corresponding integrated-to-ordinary standard-error ratios for the real anomalous Dyson self-energy at the first Matsubara point, projected to equal wall time, were 0.27 and 0.84. For the imaginary normal X self-energy the ratios were 0.34 and 1.67. These are pilot measurements. Judge efficiency by the uncertainty of the observable of interest at fixed wall time.

### Rare Green-function spikes

To enable conditional measurements at the existing `tsample` interval, add
the following to `PARAMS`. The example monitors the physical onsite minus
opposite-corner channel of a real-space Cu plaquette at the lowest positive
Matsubara frequency. The p–d driver sets both entries with
`--integrated-spike-cutoff 20`.

```text
IntegratedSpikeCutoff 20
IntegratedSpikeChannels 1,0,-1
```

The default cutoff of zero disables the option. The cutoff is an absolute
Green-function magnitude (inverse energy). Choose it for the observable
and energy units of the calculation. The comma-separated real coefficients
multiply the physical channels in `Gw.dat` order after the CIX sign,
conjugation and degeneracy average. The default projection is the first
channel, and omitted trailing coefficients are zero. The same threshold
and projection apply throughout a run.

Only a scheduled observation with `abs(g) > cutoff` triggers, where `g`
is the projected single-configuration Green function. The solver draws a
retained endpoint label with probability p_i(C) using its contributions
to g. It averages four independent label draws, combining repeats. For
each label it shifts the retained time around a cyclic 64-position grid
inside its allowed interval. Previously integrated times remain integrated.
Moving their interval boundary transports their auxiliary time coordinates
at fixed fractional positions. This contributes a Jacobian J equal to the
product of the changed auxiliary gap-length ratios.

The conditional distribution at position j is proportional to

    abs(W_j) * J_j * p_i(C_j) * indicator(abs(g_j) > cutoff).

This is the joint distribution of a triggered observation and its chosen
label, conditioned on the fixed coordinates and the grid offset. Every
member gives the same orbit, including the original point. Restricting
virtual members to the triggering region preserves its probability mass.
Recomputing the label probability accounts for the adaptive endpoint
selection. Using these probabilities for both the signed Green numerator
and its signed count preserves the original expectation, even with a
finite grid. The pooled ratio retains its usual finite-sample uncertainty.
The measured conditional contribution can exceed the threshold.

The same probabilities weight every channel and measured frequency or SVD
coefficient, including the paired direct-frequency check. Equal-time
observables retain their own sampling schedule and signed count. A
separate random stream supplies the measurement draws. The final rank log
reports the trigger count, largest triggering magnitude and largest
conditional signed numerator magnitude in the monitored projection.

## Paired Dyson estimate for successive baths

In integrated GH mode, `PairedBath` gives the fraction of the paired estimate
in the published self-energy. Zero (the solver default) uses ordinary Dyson
and skips the reference measurement. For a positive weight, put the completed reference
solve's `PARAMS.previous`, `Delta.inp.previous` and `Sig.out.previous` in the
working directory. The p–d driver prepares these inputs when a compatible reference is available.
Use the same CIX, temperature, integrated endpoint groups and measurement
basis. The chemical potential and hybridization may change between solves.

Bath B drives the usual walk. At each full Green-function measurement, the
solver also evaluates the same configuration under bath A. The reference
Green function uses a signed numerator and denominator, each weighted by
`abs(W_A/W_B)`. Signed sums are pooled over MPI ranks before inversion.
For overlapping measured frequencies, `Sig.out.paired` contains the saved
reference self-energy plus the correlated Dyson difference B minus A. The
remaining rows come from the current ordinary GH estimate. The result inherits
any error in the saved reference self-energy.

The `PairedBath` line in `ctqmc.log` gives both signs and the fraction
`(sum r)^2 / (N sum r^2)`, where `r = abs(W_A/W_B)`. A small fraction
indicates that a few configurations dominate the reference measurement.
This overlap diagnostic does not include autocorrelation or sign cancellation.

The p–d driver accepts `--paired-bath [WEIGHT]` (alias `--paired-feedback`).
The bare switch chooses 0.5. An explicit weight must be between 0 and 1.
With a compatible reference and a positive weight, CTQMC writes the ordinary
GH estimate to `Sig.outD` and the correlated estimate to `Sig.out.paired`.
The measured rows of `Sig.out` are
`(1 - WEIGHT) * Sig.outD + WEIGHT * Sig.out.paired`. The remaining rows use
the ordinary tail. The next lattice bath and the next paired reference both
use this published `Sig.out`. The former integer feedback setting
`PairedBath 2` must be replaced by a weight. The former comparison setting
`PairedBath 1` now publishes the fully paired estimate.
To start feedback from the last completed comparison run's paired output, add
`--initial imp/Sig.out.paired` once. The driver uses the matching archived
bath and self-energy as the first reference. A subsequent launch can continue
from `imp/Sig.out`. The driver archives the paired and ordinary spectra with
the same iteration suffix.
A first solve without a reference or an unavailable paired estimate uses the
ordinary estimate for that iteration. The history records which estimate was
used. `Gw.dat` is the measured Green function. `Gf.out` is reconstructed from
the selected self-energy. `Sig.outD.error` describes the measured Dyson points.
After n weighted updates, the directly inherited contribution of the initial
reference error is multiplied by WEIGHT^n. New statistical errors enter at
each iteration. At weight one the initial error persists.
