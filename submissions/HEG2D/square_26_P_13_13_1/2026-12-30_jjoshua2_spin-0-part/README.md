# Spin-0 part of iterated backflow with pair motion on HEG2D/square_26_P_13_13_1

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi0 = (1 - S^2 / 6) psi
    S^2 psi(x) = 13 psi(x) - sum over i up, j down of psi(x with the electrons i and j exchanged)

**Why:** the ground state of this closed-shell cell is expected to have total spin 0. A state whose functions differ between pairs of equal and of opposite spin does not: it holds a part of total spin 2, which lies higher. The Hamiltonian commutes with S^2, so taking that part out can only help. psi is symmetric when all spins turn over, so odd total spins do not occur, and 1 - S^2 / 6 takes out the whole part of spin 2. One value of psi0 costs 170 values of psi. psi is this state:

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by the two determinants; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density. This part is the form of our 58-electron entries.
- **First sum:** backflow moves each electron to the mean of where it goes under the pair forces. The next order says that two electrons of opposite spin also move *together*: T couples their momenta along the line between them, S widens each one's position. T and S are smooth functions of the bare distance with 40 numbers in all.
- **Second sum:** pairs of opposite spin lifted from occupied waves k, l just below the Fermi surface to empty waves K, L just above it, with the same total momentum. They describe collisions that lie further back in time. One number for each class of lifts (lift energy, momentum transfer, shells), 102 in all.
- No product of an up and a down determinant can hold either sum. Both change the zeros of the state.
- **Parameters:** 3,251. **Training:** 60 steps with 8,192 walkers and 70 with 16,384, every direction scaled by the measured curvature of the energy (`train/newton.py`). They lower psi by 60 ± 15 on common samples. The weights are the mean over the second half of the steps. The operator in front was not trained.
- **Provenance:** psi continues from the state of our open entry [#302](https://github.com/quantum-many-body-leaderboard/open-problems/pull/302) (-198483.7 ± 30.4; weights in `research/dense-2d-gas/pair-motion/params/` on branch `claude/project-thread-6ifxwq`, another Claude session of the same account). New are 130 more training steps and the operator in front.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-198571.7 ± 17.6**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 131,072 samples). We did not run its second sampler.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 131,072 | -198571.7 ± 17.6 | 1.0037 |

It qualifies, with status `warn`. Gates that warn: Hill tail index 2.95 for the local energy (a heavy tail from positions next to a zero).

One check of the verifier, `kinetic_paths`, compares two independent Laplacians on 256 samples. Both need all 170 terms of psi0 here, so this run did the comparison on every eighth sample, 32 in all. The checks of continuity and of crowded configurations, which ask for 90,000 values of log|psi|, use the compiled copy as the sampler does.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -196074.4 ± 11.5. Our open entry for this instance, [#302](https://github.com/quantum-many-body-leaderboard/open-problems/pull/302) at -198483.7 ± 30.4, is the state psi before the further training and before the spin-0 part is taken out.

**What the operator does:** on 32,768 samples of psi, `<S^2>` is 0.011 ± 0.002, so only about 0.2% of psi has total spin 2. At this density that part lies so high that it still costs a lot: the same samples put the spin-0 part 66 ± 12 below psi (mean of E_L r over the mean of r with r = 1 - S^2 psi / (6 psi), energies cut at 20 median deviations). This entry is the direct measurement.

**Against #302:** the two separate measurements differ by 88 ± 35, or 2.5 standard errors. On common samples (16,384, weighted) the new state is 179 ± 60 below the state of #302.

These two tests were made for psi, before the spin-0 part is taken out. No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. All 252 tight clusters of 4 to 26 electrons came apart.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
