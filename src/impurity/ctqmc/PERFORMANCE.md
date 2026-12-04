# CTQMC performance changes, 3 December 2026

These changes preserve proposals, random-number draws, acceptance arithmetic,
estimators, measurement schedules, and the left/right states used by Bulla's
estimator. No new input option is needed. TwoKinks remains off by default.

## Trial checks and measurement work

- `operators.h`: binary searches locate trial insertion positions. Removals
  use the endpoint time/type with the original ordinal fallback for coincident
  or inconsistent times. Ordered candidate lists for prefix lengths 1, 4, 16,
  and 64 skip sectors already annihilated by an unchanged operator prefix.
  `InvalidateAverages` invalidates these lists after every accepted edit.
- `local.h`: trace-bound calculations read existing states by const reference
  rather than making matrix copies.
- `ctqmc.cc` and `local.h`: precise probabilities are computed on demand before
  fast measurements. This retains the precise estimator; it does not replace
  it with a cheaper estimator or change sampling intervals.

The previously reported 13% reduction was the combined result of this first
set, not the gain from one change. Separate short tests put binary searches
near 7%, with smaller and less reliably timed gains from the other changes.
Timings vary with the sampled configuration, run length and host scheduling.

## Reusing propagation storage

`state.h`, `stateim.h`, `sfunction.h`, and `local.h` add ownership swaps for
cached matrices. An accepted insertion/removal shifts existing state buffers
instead of reallocating and copying each matrix. Newly computed states are
handed to their cache slots; the next propagation reads that slot directly.
The final trace is read from the final cached state. Removed, inactive suffix
entries are not copied. Proportional-tail arithmetic and its tolerance remain
unchanged.

`NState::istate` now starts at zero, so spare cache slots have defined metadata
when their storage is exchanged. `function2D::Swap` exchanges owning matrices;
it must not be used on `function2DProxy` views. Empty owning matrices have
initialized pointers. The trace projection methods are const-qualified
because they only read the source state.

The swaps preserve numerical contents and dimensions; they do not create
shared ownership of buffers. Bulla insertions and precise probabilities still
have access to the full left/right histories.

## Detailed timing on macOS

`timer.h` uses `CLOCK_UPTIME_RAW` when it is available on macOS. Other platforms
retain `CLOCK_MONOTONIC`; `CTQMC_CPU_TIMERS` is unchanged. The macOS clock
measures awake elapsed time, excluding time while the machine sleeps.
The detailed phase clocks remain enabled. Their clock readings are independent
of Monte Carlo choices and observables.

## Evidence and limits

The supplied Fe case has beta=38.7, 10 baths, 352 atomic sectors, and maximum
atomic block dimension 10. Tests used one solver process and one BLAS thread
on an Apple M3 Pro. All versions used the same Apple Clang O3 flags.

Six matched comparisons (three saved configurations, two million updates each,
two repetitions) gave mean sampling times per two million updates:

| Version | Seconds | Throughput relative to original |
|---|---:|---:|
| Original source | 7.178 | 1.00 |
| First trial-check/probability patch | 6.419 | 1.12 |
| Also reuse buffers when shifting caches | 5.671 | 1.27 |
| Also use the cheaper macOS timing clock | 5.555 | 1.29 |
| Also hand computed states to their caches | 5.277 | 1.36 |

The total reduction was approximately 26% of sampling time. These are
same-trajectory CPU benchmarks, not a claim of twice as many independent
samples. Absolute times and incremental gains should be remeasured on a cluster
with its compiler and libraries. The macOS clock change does not affect Linux.

All paired native Fe runs matched status.000, Probability.dat, histogram.dat, Gf.out,
and Sig.out byte for byte. Additional tests exercised two-pair moves, frequent
global flips, and generic, segment, SVD, HB2 and vertex paths. Address and
undefined-behavior sanitizers checked the buffer changes. Leak detection was
disabled for existing container lifetime behavior. In the O1 sanitized Fe
stress test, the checkpoint, probabilities and histogram were byte-identical;
maximum Green-function and self-energy differences from O3 were 2.2e-15 and
2.9e-14, respectively. The focused native test
checks ownership, shape, data, released storage, candidate invalidation,
empty candidate lists, and coincident-time fallbacks.

A further prototype cached spline coefficients when endpoint times were
unchanged. Its speed gain was not reliable; it is intentionally not included.

## Verification and portability

Configure the project normally and build both `ctqmc` and `ctqmcf`. The latter
is the existing assumed-sign variant; it is not a substitute for `ctqmc` in a
sign-problem calculation. No Makefile or configuration change is required.

Run the native tests with the appropriate Python environment:

```
CTQMC_EXE=/absolute/path/ctqmc \
CTQMC_BASELINE_EXE=/absolute/path/reference/ctqmc \
CTQMC_AS_EXE=/absolute/path/ctqmcf \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python -m unittest discover -s tests -p 'test_two_pair_updates.py'
```

Build `tests/test_operator_filter.cc` like ctqmc, linking `SMatrix1.cc`, GSL and
BLAS, then execute it. Existing `tests/test_segment_updates.py` and native
matrix tests remain applicable. Use isolated case copies for comparisons.
When porting a patch to another checkout, inspect the diff and use a dry check
before applying; do not overwrite unrelated local changes.
