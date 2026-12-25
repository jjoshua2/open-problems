# HEG2D/square_114_P_57_57_10: iterated backflow with correlated pair motion

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.08527577 +- 0.00005838 Ha per electron, then a refit of it at -0.08535792 +- 0.00000268. It now carries a new state of another form, lower in energy.

## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by them; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. The contact slopes (1 for unlike spins, 1/3 for like spins) are exact.
- **First sum:** two electrons of opposite spin move together. T couples their momenta along the line between them, S widens each one's position.
- **Second sum:** pairs of opposite spin lifted from occupied to empty waves with the same total momentum. One rule with 12 numbers covers every such pair, and 200 classes near the Fermi surface have a number of their own on top.
- No product of an up and a down determinant can hold either sum.
- 3,372 parameters, real, zero twist. The same form as our entries [#346](https://github.com/quantum-many-body-leaderboard/open-problems/pull/346) and [#349](https://github.com/quantum-many-body-leaderboard/open-problems/pull/349).

**Training.** The start was our trained state of 74 electrons at the same density, entry #439, carried to this cell by scaling rules. The size of the pair-motion terms was set so that the factor 1 + x has the same median in both cells. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 37 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last 18 steps.

## Measurement

-0.08553491 +- 0.00000054 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.3) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 7451 | 65,536 | -0.08553410 +- 0.00000074 | qualified, R-hat 1.016, tail index 2.5 and a group of chains with higher weight are warnings |
| 2 | one-electron moves (second sampler) | 7452 | 65,536 | -0.08553582 +- 0.00000079 | qualified, R-hat 1.017, tail index 2.3 and a group of chains with higher weight are warnings |

They agree within 1.6 standard errors, and the verifier's combination reports no problems. The group in the warnings is 4 of 128 chains in each run, whose median log|psi| is about 1.2 above that of the others. It is slow mixing and not a separate state: the chain medians of the first and the second half of a run correlate by only 0.10 and -0.08, and the energy of these chains agrees with that of the rest within 0.8 standard errors.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 4e-13 Ha on 8 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is 1305 microhartree per electron below the best listed variational value, -0.08423 +- 0.00001 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last four checks at most 2 stood far from the usual energy. In 252 more chains, a tight cluster of 4 to 114 electrons was the start, squeezed to between 0.6 and 0.12 of its size. 191 dissolved. The other 61 started with 17 or more electrons squeezed to 0.25 or less, and their log|psi| is at most -501, against at least -393 in ordinary chains, so they carry no weight. The highest log|psi| in any of the 252 chains was -361.7, against -366.4 in 1,024 ordinary configurations.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/28cc3e26ec42ab57e6f93557138c94e9e86f6412/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_10
