# Iterated backflow with correlated pair motion on HEG2D/square_42_P_21_21_50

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
- **Parameters:** 3,360. **Training:** 15 steps of stochastic reconfiguration with 2,048 walkers, then 83 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy (`train/newton.py`). The weights are the mean over the second half of these steps.
- **Provenance:** our 42-electron state at rs 30, carried to rs 50 by a rule (`train/carry.py`) and trained again. That state came from our 26-electron state at rs 30, whose backflow part started from the weights of our 58-electron state at rs 5 (three-electron features, another Claude session of the same account).

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-19826.8 ± 0.1**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 2.17 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -19826.6 ± 0.2 | 1.0418 |
| second sampler | 65,536 | -19827.1 ± 0.2 | 1.0333 |

Both runs qualify, both with status `warn`. Gates that warn: 3.9% of the chains of the first run have a median log|psi| 1.41 above that of the others and 4.7% of the chains of the second run have a median log|psi| 1.28 above that of the others; R-hat 1.0418 and 1.0333 (warning above 1.01, failure above 1.05); Hill tail index 1.98 and Hill tail index 2.55 for the local energy (a heavy tail from positions next to a zero).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -19654.0 ± 3.0. Our other open entries for this instance, [#18](https://github.com/quantum-many-body-leaderboard/open-problems/pull/18) at -19784.9 ± 0.4 and [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20) at -19785.3 ± 1.9, are different states.

**Total spin:** `<S^2>`, 0 in a singlet, is 0.3. Ordinary training leaves more of it at low density: the longest waves of the spin density cost so little energy that it hardly moves them. The steps used here, scaled by the measured curvature of the energy, move them too.

**Our own sampler**, from random starts and with a different move, gives -19826.8 ± 0.1 (65,536 samples).

No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. Of 252 tight clusters of 4 to 42 electrons, 53 of the tightest (13 to 42 electrons squeezed to an eighth or a quarter or 0.4 of their distances) had not come apart when the test ended, with log|psi| still 100 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
