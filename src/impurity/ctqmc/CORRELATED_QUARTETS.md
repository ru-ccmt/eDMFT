# Correlated quartet proposal (experimental)

Developed in an isolated local copy. Do not overwrite a checkout being ported
without checking that the earlier source snapshot still matches.

This adds a new proposal kernel on top of the existing signed joint two-pair
updates. The old single-pair, time-shift, uniform-quartet, determinant, trace,
Bulla, and restart algorithms remain in use. Correlated proposals are enabled
by default with `TwoKinks=0.1` and `TwoKinksCorrelated=0.9`.

Example native PARAMS entries for the supplied Fe test:

```
TwoKinks 0.1
TwoKinksCorrelated 0.8
TwoKinksWidth 0.1
```

`TwoKinks` retains its previous meaning. `TwoKinksCorrelated` is the fraction of
quartet attempts using the spin-partner move and defaults to `0.9`.
When using listed channels, choose `TwoKinksCorrelated + TwoKinksTargeted < 1`.
The remaining quartet attempts use uniform proposals. `TwoKinksWidth` is a
positive time scale in the same units as beta, default `0.1`. All four
proposal defaults are defined in the solver's `main()` and can be overridden
by native `PARAMS` entries (or `iparams` entries through the Python driver).

## Partner flavors and times

Partner bath blocks come from the CIX global-flip groups. Corresponding
subflavors of each partner block give a fixed, configuration-independent list
of candidate flavor pairs (a,b). This list is printed at startup. In the Fe
case it is (0,5), (1,6), (2,7), (3,8), (4,9), the spin partners of each orbital.
The kernel also supports multidimensional partner blocks. Within each block
it adds a diagonal solver-flavor pair. A partner declaration need not be an
exact symmetry: acceptance uses the actual determinants and local trace.

If no partners are declared, enabling this kernel is rejected with an error.
For those CIX files, explicitly write `TwoKinksCorrelated 0` in native `PARAMS`.
The physical spin-exchange interpretation applies when these CIX partners are
opposite spins. In a general solver basis the move is a correlated quartet of
the declared flavors; it does not assume a physical spin label or SU(2).

For the selected a,b, choose creation times s_a and s_b independently and
uniformly over the imaginary-time circle. Propose annihilation times

```
e_b = (s_a + epsilon_1) mod beta
e_a = (s_b + epsilon_2) mod beta
```

The two offsets are independent draws from the normalized periodic density

```
h(d) = eta/beta + (1-eta) [exp(-d/w) + exp(-(beta-d)/w)]
                          / [2*w*(1-exp(-beta/w))],  0 <= d < beta.
```

Here w is TwoKinksWidth and eta=0.05. The uniform component gives strictly
positive support over the whole circle and prevents underflow in removal
normalizers. Both signs of a short offset are sampled, allowing particle and
hole orientations. All four endpoints must be distinct from one another and
from existing endpoints; collisions reject the attempt without resampling.

For spin partners this favors two short charge-changing excursions separated
by a potentially long spin-rearranged interval. It changes how configurations
are proposed, not their physical weights. Intermediate one-pair weights are
never used to accept or reject the joint update.

## Reverse proposal and detailed balance

For the CURRENT configuration C define

```
Z_ab(C) = sum_{s in creation(a), e in annihilation(b)} h(e-s)
Z_ba(C) = sum_{s in creation(b), e in annihilation(a)} h(e-s).
```

Removal independently chooses one crossed endpoint pair from each pool with
probability proportional to h. Their endpoints have different flavors and
operator types, so they cannot select the same operator twice. Missing
endpoint pools reject the attempt; they do not trigger partner resampling.
The subset positions are mapped back to the full time-ordered bath indices.

For a specified proposed quartet Q:

```
q_insert(Q) = h(e_b-s_a)*h(e_a-s_b) / beta^2
q_remove(Q | C) = h(e_b-s_a)*h(e_a-s_b) / [Z_ab(C)*Z_ba(C)].
```

Partner selection, kernel selection, and equal insert/remove probabilities
cancel between each forward/reverse pair. Consequently the Hastings factors
multiplying the final absolute physical-weight ratio are

```
insert C -> C': beta^2 / [Z_ab(C')*Z_ba(C')]
remove C -> C': Z_ab(C)*Z_ba(C) / beta^2.
```

There is no extra beta^4, bath-dimension, or k^4 factor in this kernel: those
factors are already represented by the endpoint sums and the two uniform
creation times. The uniform kernel continues to use its original factors.
Both kernels individually satisfy detailed balance, so their fixed mixture
also does. Changing their fractions adaptively during measured sampling is
not part of this implementation.

## Linear-cost normalizers

`correlated_pairs.h` computes the row sums of the wrapped exponential kernel
with left/right sweeps and periodic-image prefix/suffix sums. All exponential
arguments are nonpositive. This costs O(n+m), rather than evaluating all n*m
pairs. Removal then samples a source from its row sum and a target from its
conditional density. The exact all-pairs normalizer is retained.

## Checks

`tests/correlated_pair_kernel.cc` independently checks analytic versus direct
all-pairs row sums across wide time scales, endpoint boundaries, periodicity,
Fourier moments of the continuous sampler, discrete removal frequencies,
forward/reverse Hastings flux, and the uniform-density limit.

`tests/test_correlated_quartets.py` checks scalar and multidimensional baths,
signed trace/inverse consistency after accepted moves, restarts, SVD/HB2,
assumed-sign behavior on its supported sign-free fixture, invalid parameters,
disabled-option replay, and probabilities/low-frequency G against exact
diagonalization of a finite-bath Anderson model. Existing joint-move and
segment suites remain applicable. Use CTQMC_VERIFY_TWO_PAIRS=1 for expensive
independent checks; disable it for performance measurements.

Build both MPI variants with the usual configuration. Only the Makefile's
header dependency list changes; no compiler/library settings change.

The separate time-series diagnostic builds used for autocorrelation studies
are test instrumentation, not part of the proposed production patch. Raw
acceptance improvements do not establish improved error per CPU second.

## Percentage summary

The end-of-run `MC proposal statistics` table reports insertion and removal
separately. `%all` is `100 * category_attempts / all_MC_steps`, including
warmup. Scheduled global flips are extra updates and are not included in
this denominator. `%accept` is `100 * accepted / category_attempts`; `--`
means no attempts. Counters are local to the reporting MPI rank.

The output uses the input names:

- `Original single-pair`: the previous single-pair proposal, including its
  existing `PlocalMoves` choice or the segment kernel when selected. These
  are actual counted attempts and acceptances, excluding `GapMoves`.
- `GapMoves`: interval-based single-pair insertion/removal.
- `TwoKinksCorrelated`: correlated spin-partner quartet proposals.
- `TwoKinks-uncorrelated`: all uniform two-pair proposals, combining the
  same-block and cross-block cases. This is an output label, not a new
  input parameter; its fraction within `TwoKinks` is `1-TwoKinksCorrelated`.
- `TwoKinks (subtotal)`: the sum of the preceding two two-pair categories.
  It should not be added to those rows.

The settings reminder prints the conditional input fractions and the
effective correlated fraction of order-changing attempts. For example,
`TwoKinks=0.1` and `TwoKinksCorrelated=0.8` mean 80% of two-pair proposals,
or 8% of order-changing proposals. `GapMoves=0.1` means 10% of single-pair
proposals. `TwoKinksWidth` is a time scale and is not itself a proposal
probability. Unlisted MC steps are fixed-order time/displacement/exchange
proposals. The empty-configuration percentage uses accepted two-pair
removals as its denominator. The final MPI summary is explicitly flushed.
