# Fixed-order quartet exchange in CTQMC

`QuartetExchange` is the probability, per Monte Carlo step including warmup, of trying to exchange the labels of four existing bath endpoints. Its default is zero. The move samples the ordinary absolute configuration weight and selects opposite-sign partners. It targets the autocorrelation of signed measurements. Expansion order and all four times are preserved. The usual insertion, removal and time-shift moves continue on the remaining steps.

Use the signed `ctqmc` executable. The assumed-sign build `ctqmcf` rejects a positive exchange probability. Select the channel file in `PARAMS`

```text
TwoKinksFile quartets.dat
```

In `quartets.dat`, add `QuartetExchange 0.02` on its own line for a two-percent attempt rate. Keep any existing numeric rows for `TwoKinksTargeted` and add one or more exchange channels. The two features have independent switches. An exchange-only input file also works with `TwoKinksTargeted 0`. An explicit `QuartetExchange` in `PARAMS` overrides the file rate, including an explicit zero. Removing the rate from both places restores the disabled default.

## Choosing the operators

For example, this line exchanges the orbital labels of two starts and two ends, all with local flavor 0, between bath blocks 2 and 3.

```text
#        weight  blockA blockB   role1 Afl Bfl   role2 Afl Bfl
exchange 3       2      3        start 0   0     end   0   0
```

The solver selects one endpoint of each role in each block. For each role, the endpoint in A acquires the label it would have in B and vice versa. Block and flavor indices are zero-based CIX indices. A start is the creation slot and an end is the annihilation slot in the solver basis. A hole component of a Nambu spinor reverses their physical dagger interpretation. Each role uses the same slot type in both blocks. Two roles can both be starts, or both ends, if their local flavors differ in each block. The two blocks can have different dimensions and different local flavor numbers.

For the superconducting plaquette example, blocks 2 and 3 are X and Y. Local flavors 0 and 1 are the up-electron and down-hole components. These four lines try same-spin spectator exchanges 75% of the time and mixed-spin exchanges 25% of the time. This fraction applies among exchange attempts. It is independent of the weights on numeric insertion rows.

```text
QuartetExchange 0.02
exchange 3 2 3 start 0 0 end   0 0
exchange 3 2 3 start 1 1 end   1 1
exchange 1 2 3 start 0 0 start 1 1
exchange 1 2 3 end   0 0 end   1 1
```

An optional `near` clause guides the search toward a pair of adjacent operators. The following line requires a start of flavor 0 and an end of flavor 1 in the same block. The solver includes either time order and their joint conjugate. In this plaquette these are precisely the physical pair-addition and pair-removal patterns. The anchor itself stays in the string. The exchange acts on nearby spectator operators.

```text
exchange 3 2 3 start 0 0 end 0 0 near start 0 0 end 1 1
```

Use a separate `near` clause on each line you want to guide. Both roles in the clause give the local flavors in block A and B in that order. A flavor shared with an exchange role must have the same A-to-B correspondence. No atomic-state labels are required. Multiple channel definitions form a fixed mixture with probabilities proportional to their positive weights.

## Proposal and checks

The solver chooses a circular window using the union of the two block labels for each role. It takes up to three endpoints of each role. Without a guide the window starts at a uniformly chosen operator. With a guide, it chooses an adjacent pair from the block-label-independent list, checks the same-block condition, then looks on one or both sides. The anchor and all choices defining the window remain reproducible under reversal.

At fixed counts, at most three assignments exist per role. A proposed transition changes both roles, hence exactly four operators. The code computes rank-one or rank-two determinant ratios, and shares the unchanged left and right local-trace products across assignments. For each eligible partner D of C, its proposal weight is m(C,D) = min(1, |w_window(D)/w_window(C)|). With S(C) the sum of these weights, the candidate is drawn with probability m(C,D)/S(C). The first acceptance probability is min(1, S(C)/S(D)). The reverse sum uses the same small window.

A final Metropolis correction uses the solver’s full forward trace at the two endpoints. It accounts for differences caused by numerical truncation of intermediate atomic matrices. The correction also checks that the full signs are opposite. A successful move rebuilds the two affected bath inverses, local evolution, and any frequency-domain bath estimators used by the chosen solver mode.

The rank-local `QuartetExchange` statistics give attempts, trials with an eligible partner, accepted sign changes, attempted percentage of all steps and acceptance percentage among attempts. Compare errors on the observable of interest at equal CPU time. The population mean sign is fixed by the original absolute-weight ensemble.

The native integration tests use a small normal-state CIX with different local flavor maps. They check the full signed trace, bath determinant ratio, rebuilt inverses and sign on accepted moves. A separate finite-window test integrates the forward and reverse probabilities for all states of a nine-state example, including a zero-weight state and unequal approximate and exact weights.

```sh
python3 -m unittest discover -s tests -p test_quartet_exchange.py
c++ -std=c++17 -O2 tests/quartet_exchange_kernel.cc -o /tmp/quartet_exchange_kernel
/tmp/quartet_exchange_kernel
```
