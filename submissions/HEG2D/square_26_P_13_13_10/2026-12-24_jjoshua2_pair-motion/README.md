# Iterated backflow with correlated pair motion on HEG2D/square_26_P_13_13_10

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by the two determinants; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density. This part is the form of our 58-electron entries, plus the waves of the spin density.
- **First sum:** backflow moves each electron to the mean of where it goes under the pair forces. The next order says that two electrons of opposite spin also move *together*: T couples their momenta along the line between them, S widens each one's position. T and S are smooth functions of the bare distance with 40 numbers in all.
- **Second sum:** pairs of opposite spin lifted from occupied waves k, l just below the Fermi surface to empty waves K, L just above it, with the same total momentum. They describe collisions that lie further back in time. One number for each class of lifts (lift energy, momentum transfer, shells), 102 in all.
- No product of an up and a down determinant can hold either sum. Both change the zeros of the state.
- **Parameters:** 3,262. **Training:** stochastic reconfiguration with 2,048 walkers on 4 CPU cores, 145 steps at this density: 40 for the backflow part, 52 with the first sum, 37 with both sums, 16 with the waves of the spin density. The numbers of the second sum take damped Newton steps, because ordinary steps move them only 2% of the way.
- **Provenance:** the backflow part starts from the weights of our 58-electron state at rs 5 (three-electron features, another Claude session of the same account), carried to 26 electrons by a rule and trained again. The rest is new here.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-85728.8 ± 1.5**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 0.44 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -85728.2 ± 2.2 | 1.0100 |
| second sampler | 65,536 | -85729.5 ± 2.2 | 1.0121 |

Both runs qualify, with status `warn` and `warn`. Gates that warn: R-hat 1.0100 and 1.0121 (warning above 1.01, failure above 1.05); Hill tail index 2.49 and Hill tail index 2.08 for the local energy (a heavy tail from positions next to a zero).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -85336.2 ± 1.4. Our other open entry for this instance, [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45), is a different state at -85481.6 ± 3.6.

**What the terms are worth** (own sampling, end of training): -85649 ± 4 with the backflow part alone, -85680 ± 1.5 with the first sum, -85724 ± 2 with both sums, -85726.5 ± 1.8 with the waves of the spin density. On 10,240 shared samples the first sum lowered the energy by 33.6 ± 5.0. Our fixed-node projection with ordinary pair-backflow zeros gives -85653 ± 5, the lowest energy such zeros allow. This state is below it, so its zeros are better.

A fixed-node projection that starts from this state (before the waves of the spin density) reaches -85743 ± 2, so its own zeros allow about 17 less than its energy.

No electron stays trapped: 2,048 uniform random starts and 252 tight clusters of 4 to 26 electrons all came back to the usual energies.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
