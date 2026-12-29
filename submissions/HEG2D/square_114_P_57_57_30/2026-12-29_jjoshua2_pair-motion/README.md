# HEG2D/square_114_P_57_57_30: iterated backflow with correlated pair motion

**New entry, not an update.** This cell also has our open entries #141, #146 and #538, which hold older states of another form, a Slater-Jastrow-backflow state with crowding terms. The best of them, #538, gives -0.03189484 +- 0.00000041 Ha per electron. The state here is lower. Those entries are not changed.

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

**Training.** The start was our trained state of 74 electrons at the same density, entry #349, carried to this cell by scaling rules. The size of the pair-motion terms was set so that the factor 1 + x has the same median in both cells. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 36 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last 18 steps.

## Measurement

-0.03195984 +- 0.00000012 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, statistics and gate code of the verifier (v1.14.3) with our own compiled energy code, on our own machine:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 7471 | 65,536 | -0.03195983 +- 0.00000017 | qualified, R-hat 1.035, tail index 2.4 and a group of chains with higher weight are warnings |
| 2 | one-electron moves (second sampler) | 7472 | 65,536 | -0.03195986 +- 0.00000016 | qualified, R-hat 1.029 and a group of chains with higher weight are warnings |

They agree within 0.1 standard errors, and the verifier's combination reports no problems. The group in the warnings is 7 of 128 chains in run 1 and 14 in run 2, whose median log|psi| is about 1.2 above that of the others. It is slow mixing and not a separate state: the chain medians of the first and the second half of a run correlate by only 0.18 and -0.03, and the energy of these chains agrees with that of the rest. In run 1 the mean log|psi| still rises by about 2 during the first quarter of the samples, because the warm-up of that sampler is short for this density. The energy shows no such drift, and run 2, which moves one electron at a time and settles faster, gives the same energy.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 1e-13 Ha on 8 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. The research verifier of our fork (research-stable 2.7.1, `compare-evaluators`) compared that compiled code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 6e-12, the sign everywhere and the kinetic energy to 1e-11 Ha. The compiled code is `engine.cpp` at [c43c0cf5](https://github.com/jjoshua2/open-problems/blob/c43c0cf500b5a6953587616e3f836947b48a5a0b/research/heg2d-ladder/claude-pair-motion/train/engine.cpp). **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is 313 microhartree per electron below the best listed variational value, -0.03164650 +- 0.00000400 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last four checks at most 1 stood far from the usual energy. In 252 more chains, a tight cluster of 4 to 114 electrons was the start, squeezed to between 0.6 and 0.12 of its size. 198 dissolved. The other 54 started with 17 or more electrons squeezed to 0.25 or less, and their log|psi| is at most -1469, against at least -1065 in ordinary chains, so they carry no weight. The highest log|psi| in any of the 252 chains was -1028.1, against -1033.7 in 1,024 ordinary configurations.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/5aef84627d11da2e50ba2d58fe15a060e13ce378/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30
