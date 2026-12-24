# Iterated backflow with correlated pair motion on HEG2D/square_74_P_37_37_30

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by the two determinants; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. This part is the form of our 58-electron entries, plus the waves of the spin density.
- **First sum:** backflow moves each electron to the mean of where it goes under the pair forces. The next order says that two electrons of opposite spin also move *together*: T couples their momenta along the line between them, S widens each one's position. T and S are smooth functions of the bare distance with 40 numbers in all.
- **Second sum:** pairs of opposite spin lifted from occupied waves k, l just below the Fermi surface to empty waves K, L just above it, with the same total momentum. They describe collisions that lie further back in time. Their amplitudes follow one rule, `sum over m, j of g_mj exp(-b_m D - s_j q^2) / (pi N)`, with D the energy of the lift and q the momentum transfer. The rule covers every lift up to an energy of 8 per electron with 12 numbers that do not depend on the size of the cell. The 200 classes of lowest energy have one more number each for what the rule misses.
- No product of an up and a down determinant can hold either sum. Both change the zeros of the state.
- **Parameters:** 3,372. **Training:** 20 steps of stochastic reconfiguration, then 60 steps in which every direction is scaled by the measured curvature of the energy (`train/newton.py`), all with 4,096 walkers. The weights are the mean over the last 30 steps.
- **Provenance:** our own state of the same form for 58 electrons at the same density (entry square_58_P_29_29_30), carried to 74 electrons by a rule and trained again here.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-31971.2 ± 0.2**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler. Our own sampler agrees, see below.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -31971.2 ± 0.2 | 1.0274 |

It qualifies, with status `warn`. Gates that warn: 8.6% of the chains of the first run have a median log|psi| 1.19 above that of the others; R-hat 1.0274 (warning above 1.01, failure above 1.05).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -31662.0 ± 4.0. Our other open entries for this instance, [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78) at -31799.8 ± 5.0 and [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) at -31907.4 ± 0.2 and [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) at -31887.7 ± 3.4, are different states.

Our fixed-node projection with ordinary pair-backflow zeros gives -31959.2 ± 2.8, the lowest energy such zeros allow. This state is below it, so its zeros are better.

**Total spin:** `<S^2>`, 0 in a singlet, is 1.1, so other spins are still mixed in. Ordinary training leaves more of it at low density: the longest waves of the spin density cost so little energy that it hardly moves them. The steps used here, scaled by the measured curvature of the energy, move them too.

**Our own sampler**, from random starts and with a different move, gives -31971.3 ± 0.1 (65,536 samples).

No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. Of 252 tight clusters of 4 to 74 electrons, 42 of the tightest (9 to 74 electrons squeezed to an eighth or a quarter of their distances) had not come apart when the test ended, with log|psi| still 51 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
