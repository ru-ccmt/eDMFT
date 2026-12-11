# Event-gap insertion and removal

`GapMoves` (default `0.1` in `main()`) is the fraction of **single-pair**
insertion/removal attempts using the event-gap kernel. Valid values are
`0 <= GapMoves < 1`.
The remaining single-pair attempts keep the original proposal, including its
`PlocalMoves` selection. GapMoves is independent of the TwoKinks selection.
It forces the general matrix trace (`Segment=0`). It does not require CIX
spin-partner metadata and supports off-diagonal hybridization blocks. For CIX
files without spin partners, write `TwoKinksCorrelated 0` in native `PARAMS`
to disable
the separate correlated two-pair proposal, which is now enabled by default.

Example, for testing rather than a universal optimum:

```
GapMoves 0.5
TwoKinks 0.1
TwoKinksCorrelated 0.8
TwoKinksWidth 0.1
```

The idea is to insert a creation/annihilation pair into one existing gap in
its selected endpoint sequences, rather than propose two unrelated times
anywhere in [0,beta). This favors short updates while retaining unrestricted
moves to change long-time configurations. A high acceptance probability alone
does not demonstrate a shorter autocorrelation time.

## Proposal and detailed balance

Select a bath block as usual. Select a creation subflavor and annihilation
subflavor independently, uniformly from that block; these can be different.
Form the cyclic, time-ordered union of creation endpoints of the first flavor
and annihilation endpoints of the second. Its length is n; it need not be
alternating and the two subflavor counts need not be equal.

For insertion with n>0, select one of the n endpoints uniformly as an anchor.
Let L be the forward distance to the next endpoint in this union (L=beta for
a singleton). Place a new creation and annihilation independently and
uniformly in that gap. Either ordering of the two new times is allowed. The
inverse removal chooses an anchor uniformly from n+2 endpoints and removes
the two immediately following endpoints when they have opposite types.
There is one valid anchor for this particular inserted pair, hence

```
q_insert = 1/(n L^2)
q_remove = 1/(n+2)
H_insert = q_remove/q_insert = n L^2/(n+2).
```

For a current configuration of n>2 endpoints, removal chooses an anchor among
all n endpoints, tests the next two endpoints for opposite types, and removes
them if so. L is now the distance from the anchor to the endpoint after the
removed pair. For n=3 the merged gap is the whole circle (L=beta). Its factor
is

```
H_remove = n/((n-2) L^2).
```

The special empty/two-endpoint transitions use independent uniform insertion
on the full circle and deterministic removal of the opposite-type pair:
H_insert=beta^2 and H_remove=1/beta^2. A two-endpoint pool of equal types cannot
be removed by this subkernel. Invalid choices are rejected, never resampled.
The bath/subflavor choices and fixed mixture/add-remove probabilities cancel
between a move and its reverse. There are no additional block-dimension or
total-expansion-order factors.

The Hastings factor multiplies the existing absolute determinant ratio;
the existing full/lazy atomic trace, sign accounting, inverse updates,
measurements, restart and Bulla estimators are reused. Coincident times are
rejected without nudging or conditional resampling. A positive fraction of the original proposal is enforced because gap-only
moves need not be ergodic. Keep PlocalMoves below one (normally zero) to retain
unrestricted time proposals in that original fraction.

## Validation

- `tests/gap_pair_kernel.cc` checks 10,000 randomly generated forward/reverse
  density ratios by explicitly enumerating anchors, including empty and
  singleton pools, unequal flavor counts, nonalternating words and the
  periodic boundary.
- `tests/test_gap_moves.py` checks empty/restarted scalar configurations,
  multidimensional/off-diagonal baths, SVD and HB2, simultaneous correlated
  quartets, invalid parameters, and the assumed-sign variant on a sign-free
  fixture. Scalar and coupled finite-bath equilibrium probabilities are
  compared with independent exact diagonalization; the scalar low-frequency
  Green function is checked as well.
- With GapMoves=0, no additional random number is drawn and the old trajectory
  and output are preserved. Both sampling features are disabled by default.

The `GapMoves` summary row reports insertion/removal attempt
shares and acceptance percentages.
The pooled list is constructed only for proposed gap moves; the interval and
operator storage are unchanged. This implementation intentionally does not
add a skip-list or change the trace backend.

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
  input parameter; its fraction within `TwoKinks` is `1-TwoKinksCorrelated-TwoKinksTargeted`.
- `TwoKinksTargeted within-block` and `TwoKinksTargeted crossed` give the two time groupings described below.
- `TwoKinks (subtotal)`: the sum of the two-pair categories.
  It should not be added to those rows.

The settings reminder prints the conditional input fractions and the
effective correlated and targeted fractions of order-changing attempts. For example,
`TwoKinks=0.1` and `TwoKinksCorrelated=0.8` mean 80% of two-pair proposals,
or 8% of order-changing proposals. `GapMoves=0.1` means 10% of single-pair
proposals. `TwoKinksWidth` is a time scale and is not itself a proposal
probability. Unlisted MC steps are fixed-order time/displacement/exchange
proposals. The empty-configuration percentage uses accepted two-pair
removals as its denominator. The final MPI summary is explicitly flushed.

## Targeted quartets

The following PARAMS example uses 35% quartet proposals among order changes.
Half of those target the listed processes. The other half use uniform quartets.

```text
TwoKinks           0.35
TwoKinksCorrelated 0
TwoKinksTargeted   0.5
TwoKinksFile       quartets.dat
```

Each row in `quartets.dat` contains a positive relative weight and two
zero-based CIX triples. Each triple gives the bath block, start flavor, and
end flavor. The two blocks must be distinct. The solver chooses the row by
weight and chooses either it or its Hermitian conjugate with equal probability.

```text
# weight   block start end   block start end
1          2     0     1     3     1     0
```

For the plaquette Nambu CIX, this row creates up and down electrons at X
and annihilates down and up electrons at Y. Label their times 1, 2, 3, 4
in that order. Each targeted attempt independently chooses one time grouping
with a fair coin, including on removal.

- Within-block grouping uses the event rings (1,2) and (3,4).
- Crossed grouping uses the event rings (1,4) and (2,3).

Each ring contains only the two specified endpoint types. Both times are
drawn in the same circular gap of that ring, with independent gap choices
for the two rings. On removal each ring uses the reverse event-gap proposal.
A failed draw rejects the whole trial. The signed trace and both bath
determinants are evaluated for the joint quartet. For Metropolis sampling
of the absolute configuration weight, multiply the two Hastings factors of
the selected grouping. Both insertion and removal select that grouping with
the same state-independent probability. The two grouping kernels each obey
detailed balance, including when their supports overlap.

`TwoKinksTargeted` defaults to zero. Its sum with `TwoKinksCorrelated`
must be below one so a uniform quartet proposal remains available.
Supplying `TwoKinksFile` with zero targeted probability enables counts of
matches from other quartet proposals. The summary counts accepted listed
quartets in either orientation, including the uniform branch. The last
diagnostic reports the fraction of the two within-block time separations per
accepted targeted insertion whose shortest circular distance exceeds beta/4.
