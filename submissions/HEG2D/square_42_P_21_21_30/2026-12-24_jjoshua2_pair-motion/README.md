# Iterated backflow with correlated pair motion on HEG2D/square_42_P_21_21_30

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by the two determinants; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. This part is the form of our 58-electron entries, plus the waves of the spin density.
- **First sum:** backflow moves each electron to the mean of where it goes under the pair forces. The next order says that two electrons of opposite spin also move *together*: T couples their momenta along the line between them, S widens each one's position. T and S are smooth functions of the bare distance with 40 numbers in all.
- **Second sum:** pairs of opposite spin lifted from occupied waves k, l just below the Fermi surface to empty waves K, L just above it, with the same total momentum. They describe collisions that lie further back in time. One number for each class of lifts (lift energy, momentum transfer, shells), 200 in all.
- No product of an up and a down determinant can hold either sum. Both change the zeros of the state.
- **Parameters:** 3,360. **Training:** 120 steps of stochastic reconfiguration with 2,048 walkers, then 80 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy (`train/newton.py`). The weights are the mean over the last 40 steps.
- **Provenance:** our 26-electron state at rs 30, carried to 42 electrons by a rule (`train/carry.py`) and trained again. The backflow part of that state started from the weights of our 58-electron state at rs 5 (three-electron features, another Claude session of the same account).

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-31993.7 ± 0.2**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 1.14 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -31993.9 ± 0.3 | 1.0234 |
| second sampler | 65,536 | -31993.5 ± 0.3 | 1.0200 |

Both runs qualify, both with status `warn`. Gates that warn: 2.3% of the chains of the first run have a median log|psi| 1.05 above that of the others and 1.6% of the chains of the second run have a median log|psi| 1.09 above that of the others; R-hat 1.0234 and 1.0200 (warning above 1.01, failure above 1.05); Hill tail index 2.27 and Hill tail index 2.75 for the local energy (a heavy tail from positions next to a zero).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -31840.9 ± 0.4. Our other open entry for this instance, [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43), is a different state (Slater-Jastrow-backflow with three-electron terms) at -31923.5 ± 5.0.

**Why the training rule matters here.** After 120 ordinary steps the energy looked converged at -31976.9 ± 0.3 (own sampling), but the longest waves of the spin density were still wrong: they cost so little energy that ordinary training hardly moves them. The new steps lowered the energy by 17. The spin structure factor at the longest wave went from 1.22 to 0.34, and `<S^2>`, which is 0 in the exact state, from 9.1 to 0.2. Spin correlations read off a state at this density mean little unless these directions have converged.

Our fixed-node projection with ordinary pair-backflow zeros gives -31977.6 ± 1.4, the lowest energy such zeros allow. This state is below it, so its zeros are better.

No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. Of 252 tight clusters of 4 to 42 electrons, 46 of the tightest (9 to 42 electrons squeezed to a quarter or an eighth of their distances) had not come apart when the test ended, with log|psi| still 90 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
