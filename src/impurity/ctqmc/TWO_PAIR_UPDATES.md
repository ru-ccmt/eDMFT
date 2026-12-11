# Joint two-pair updates

`TwoKinks` is the probability of proposing **two hybridization pairs** during an
order-changing Monte Carlo attempt. Each such proposal adds or removes four
solver operators. In a Nambu representation, a solver creation/annihilation pair
can represent two physical creations or two physical annihilations.

For example, add this to `PARAMS`:

```text
TwoKinks 0.1
```

The default in `main()` is `0.1`. Set `TwoKinks=0` and
`TwoKinksCorrelated=0` to disable two-pair proposals. The dispatch consumes no
additional random numbers when it is zero. The permitted interval is
`0 <= TwoKinks < 1`: single-pair updates must retain nonzero probability,
including transitions between even
and odd total expansion orders. Enabling the option selects `Segment=0`,
including when the scalar segment algorithm would otherwise be selected
automatically. The existing single-pair, displacement, and global-flip moves
remain available.

## Proposal probabilities

The two bath blocks are sampled independently from the fixed `BathP`
distribution. They can coincide. Insertion and removal are attempted equally
often. For uncorrelated proposals all four times are uniform in `[0,beta)`,
and each creation/annihilation subflavor is independently uniform over the
selected block. Exact time
collisions are rejected without modifying the proposed times.

Removal selects creation and annihilation indices uniformly over each whole
block, without replacement if both pairs are in the same block. Insufficient
order rejects the attempt; it does not trigger resampling of the blocks.

For two pairs in one block of dimension `d` and order `k`, the insertion
proposal factor is `(beta*d)^4 / ((k+1)*(k+2))^2`. The removal factor is
`(k*(k-1))^2 / (beta*d)^4`. These factors refer to selection over whole bath
blocks, rather than separate lists for each subflavor.

For different blocks, the insertion factor is
`(beta*d1)^2*(beta*d2)^2 / ((k1+1)*(k2+1))^2`. The reverse removal factor uses
`k1^2*k2^2` in the numerator. The fixed bath-selection probabilities cancel.
Acceptance is evaluated in logarithms, using the final absolute trace and
determinant ratios; no intermediate trace cutoff is applied.

## Matrix, trace, and sign updates

For a same-block insertion, the appended matrix is `[[D,B],[C,A]]` and
`S=A-C*inverse(D)*B` is a 2 by 2 Schur complement. The determinant ratio is
`det(S)` and the complete block-inverse formula updates the inverse in
quadratic time. The small inverse is scaled and does not divide by its first
diagonal element. Thus `[[0,b],[c,0]]` is supported. Joint removal uses the
selected 2 by 2 minor `J` of the current inverse; the retained inverse is
`E-F*inverse(J)*G`. Sorting permutations are applied to both inverse indices
and the stored determinant ratio. A nonrepresentable small inverse falls
back to direct LU of the final matrix.

Different bath blocks use independent rank-one bath updates. The local
operator list, trace, probability normalization, and sign are still updated
only after all four operators have been committed. In particular, a
zero-weight one-pair intermediate does not reject a finite-weight joint move.

`ComputeTrace` returns an absolute trace for acceptance.
`UpdateStateEvolution` rebuilds the final signed trace and evolution caches.
The sign combines that trace ratio, the bath ratio before row/column sorting,
and the product of both operator-permutation signs. The final inverse is
used directly by SVD estimators. Matsubara Green-function, HB2, and vertex
caches are rebuilt for affected blocks after an accepted joint move.

The trial initially covers the complete final list. This includes an empty
list on removal; it avoids the old `maxi()-2` bound for four deletions. Four
trial insertions reserve eight scratch slots. The physical operator records
may be inserted or removed in two bookkeeping calls, with no intervening
trace normalization or matrix inversion.

Checkpoint restoration likewise loads all records first, then reconstructs
the complete bath matrices and signed local trace. Its permutation sign is
computed from the full operator ordering. This permits checkpoints whose
one-pair intermediates have zero trace or singular bath matrices.

Two pre-existing boundary errors exposed by the regression checks are also
corrected: a segment exchange attempt with no eligible flavor pairs now
rejects immediately, and Hubbard-I tail matching returns immediately when
`nom` already covers the complete supplied frequency mesh. The latter
previously accessed `iom[nom]` beyond the last element.

## Verification and tests

For an expensive diagnostic run, set:

```sh
export CTQMC_VERIFY_TWO_PAIRS=1
```

After each accepted joint move, the solver checks the signed local trace,
each bath inverse, and the total configuration sign against independent
full recomputation. Restored checkpoints are checked too. It also counts
accepted insertions whose first pair alone had zero local trace. This mode
does not alter acceptance probabilities or consume additional random
numbers. Unset the variable for production runs.

`tests/two_pair_matrices.cc` includes the production implementation and tests
120 insertion/removal cases against direct LU, arbitrary time/selection
ordering, singular first intermediates, removal to empty, and scratch
capacity. Compile it with the same include paths and libraries as `ctqmc`,
linking `SMatrix1.cc`. For example, on a Homebrew installation:

```sh
clang++ -std=c++17 -O1 -g -fsanitize=address,undefined \
  -fno-omit-frame-pointer -Wno-vla-cxx-extension \
  -I/opt/homebrew/opt/gsl/include tests/two_pair_matrices.cc SMatrix1.cc \
  -L/opt/homebrew/opt/gsl/lib -lgsl -lgslcblas \
  -L/opt/homebrew/opt/openblas/lib -lopenblas -o two_pair_matrices
./two_pair_matrices
```

`tests/test_two_pair_updates.py` requires NumPy and a built solver. It checks
same/cross-block moves, SVD and Matsubara estimators, removal to empty,
half-filled noninteracting probabilities, input validation, and restart of
a coupled-block quartet whose individual pairs have zero local trace. The
quartet fixture measures the entire supplied frequency grid, so its assertions
do not depend on a fitted noisy Hubbard-I tail. Run:

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/test_two_pair_updates.py -v
OPENBLAS_NUM_THREADS=1 python3 tests/test_segment_updates.py -v
```

`CTQMC_EXE` and `CTQMC_MATRIX_TEST_EXE` can identify binaries built elsewhere.
`CTQMC_BASELINE_EXE` compares the disabled option with a pre-change solver on
a fixed general-trace trajectory. Checkpoints, histograms, and probabilities
must match byte for byte; Green functions and self-energies allow last-bit
differences between sanitizer and optimized builds. Solver tests
use temporary directories. Larger physical cluster benchmarks and acceptance
rate tuning remain case-dependent; the default has not been enabled globally.

`ctqmcf` is the existing `-DAS` build: `sigP<0>` deliberately returns one,
discarding negative configuration weights. This convention is preserved for
its intended sign-free problems. Use the ordinary `ctqmc` binary for a cluster
with a sign problem. Verification computes the physical sign independently
of the `AS` specialization and reports a specific error if `ctqmcf` encounters
a negative weight.

Validation on December 3, 2026: 13 solver/update tests passed in optimized
and AddressSanitizer/UndefinedBehaviorSanitizer builds; the native matrix
regression passed its 120 cases; the existing five Python checkpoint-archive
tests passed. Two-process MPI smoke tests passed for `ctqmc` on the coupled
quartet model and for `ctqmcf` on a sign-free model. These are numerical and
small-model checks, not a long production superconducting-plaquette benchmark.

## Correlated and interval proposals

`TwoKinksCorrelated` enables a separate, reversible correlated time proposal.
It defaults to `0.9`; see [CORRELATED_QUARTETS.md](CORRELATED_QUARTETS.md) for
its CIX partner requirements, time density and exact removal normalizers.

A separate single-pair proposal is documented in
[EVENT_GAP_MOVES.md](EVENT_GAP_MOVES.md). Its `GapMoves` parameter defaults to `0.1`.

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
