# Pooling signed CTQMC measurements

For equal-length MPI chains, let `A_r` be rank r's sum of signed measurements and `S_r` its signed measurement count. The solver uses `sum(A_r) / sum(S_r)`. A rank with negative or zero signed count still contributes its full numerator. Fast measurements such as the density and atomic probabilities use the sign counted at their own sampling cadence. The direct-frequency noise filter counts only retained symmetry copies in the Green function and insertion normalization.

The solver forms the measured self-energy from pooled G and F. It uses Dyson on the first `min(nomD, nom)` frequencies and the equation-of-motion estimator on the remaining measured points in S mode. Superconducting baths retain the distinct Nambu insertion rows until the matrix solve. A zero pooled denominator makes the corresponding normalized estimate undefined. The solver reports this and stops after its usual checkpoint save.

## Sig.outD.error

With **11 or more MPI ranks**, CTQMC automatically writes `Sig.outD.error` beside the default `Sig.out`. A custom `Sig` filename produces `<Sig filename>D.error`. Each of the `nom` measured rows has the Matsubara frequency followed by a real-part standard error and an imaginary-part standard error for the Dyson self-energy in each channel, in the same order as `Sig.out`. These errors cover the Dyson estimator on all measured points, including those where the `nomD` cutoff selects the insertion estimator for `Sig.out`. The fitted high-frequency tail has no rows. A successful run with ten or fewer ranks removes a previous solver-generated error file.

Each rank serves as one block. For each omission r, CTQMC recomputes G from the remaining signed sums and repeats the matrix Dyson inversion. For each real or imaginary component x, the reported one-standard-error estimate is

    sqrt((P-1)/P * sum_r (x_without_r - mean(x_without_r))^2)

where P is the rank count. This propagates the covariance of the measured Green-function elements and their common signed normalization. An undefined sign normalization in a rank deletion yields NaN error bars while preserving the full-sample estimate. The interpretation assumes equilibrated, independently sampled rank chains. Small signed denominators can make the estimate and its error unstable.
