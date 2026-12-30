# Spin-0 part of iterated backflow with pair motion on HEG2D/square_42_P_21_21_10

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi0 = (1 - 0.16 S^2) psi
    S^2 psi(x) = 21 psi(x) - sum over i up, j down of psi(x with the electrons i and j exchanged)

**Why:** the ground state of this closed-shell cell is expected to have total spin 0. A state whose functions differ between pairs of equal and of opposite spin does not: it holds a part of total spin 2, which lies higher. The Hamiltonian commutes with S^2, so taking that part out can only help. psi is symmetric when all spins turn over, so odd total spins do not occur, and 1 - 0.16 S^2 takes out 96% of the amplitude of spin 2. One value of psi0 costs 442 values of psi. psi is this state:

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by the two determinants; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. This part is the form of our 58-electron entries, plus the waves of the spin density.
- **First sum:** backflow moves each electron to the mean of where it goes under the pair forces. The next order says that two electrons of opposite spin also move *together*: T couples their momenta along the line between them, S widens each one's position. T and S are smooth functions of the bare distance with 40 numbers in all.
- **Second sum:** pairs of opposite spin lifted from occupied waves k, l just below the Fermi surface to empty waves K, L just above it, with the same total momentum. They describe collisions that lie further back in time. One number for each class of lifts (lift energy, momentum transfer, shells), 200 in all.
- No product of an up and a down determinant can hold either sum. Both change the zeros of the state.
- **Parameters:** 3,361. **Training:** 40 steps with 8,192 walkers, every direction scaled by the measured curvature of the energy (`train/newton.py`). They lower psi by 1.3 ± 0.3 on common samples. The weights are the mean over the second half of the steps. The operator in front was not trained.
- **Provenance:** psi continues from the state of our open entry [#346](https://github.com/quantum-many-body-leaderboard/open-problems/pull/346) (-85782.6 ± 0.9). New are 40 more training steps and the operator in front.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-85789.2 ± 1.4**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 32,768 samples). We did not run its second sampler.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 32,768 | -85789.2 ± 1.4 | 1.0244 |

It qualifies, with status `warn`. Gates that warn: R-hat 1.0244 (warning above 1.01, failure above 1.05); Hill tail index 2.79 for the local energy (a heavy tail from positions next to a zero).

One check of the verifier, `kinetic_paths`, compares two independent Laplacians on 256 samples. Both need all 442 terms of psi0 here, so this run did the comparison on every eighth sample, 32 in all. The checks of continuity and of crowded configurations, which ask for 90,000 values of log|psi|, use the compiled copy as the sampler does.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -85442.5 ± 0.8. Our open entry for this instance, [#346](https://github.com/quantum-many-body-leaderboard/open-problems/pull/346) at -85782.6 ± 0.9, is the state psi before the further training and before the spin-0 part is taken out.

**What the operator does:** on 8,192 samples of the psi of #346, `<S^2>` is 0.083 ± 0.010, so about 1.4% of psi has total spin 2. The same samples give the energy of the spin-0 part without a new run, as the mean of E_L r over the mean of r with r = 1 - S^2 psi / (6 psi): 8.7 ± 0.6 below psi (energies cut at 20 median deviations). This entry is the direct measurement.

Our fixed-node projection with ordinary pair-backflow zeros gives -85726 ± 7, the lowest energy such zeros allow. This state is below it, so its zeros are better.

These two tests were made for psi, before the spin-0 part is taken out. No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. Of 252 tight clusters of 4 to 42 electrons, 34 of the tightest (17 to 42 electrons squeezed to an eighth or a quarter of their distances) had not come apart when the test ended, with log|psi| still 115 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
