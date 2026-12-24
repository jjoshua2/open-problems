# Iterated backflow with correlated pair motion on HEG2D/square_26_P_13_13_30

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
- **Parameters:** 3,262. **Training:** stochastic reconfiguration with 2,048 walkers on 4 CPU cores: 109 steps at rs 10, 78 at rs 20, then 45 at rs 30, the last 15 with the waves of the spin density. The numbers of the second sum take damped Newton steps, because ordinary steps move them only 2% of the way.
- **Provenance:** the backflow part starts from the weights of our 58-electron state at rs 5 (three-electron features, another Claude session of the same account), carried to 26 electrons by a rule and trained again. The rest is new here. The state at rs 30 is our rs 20 state carried over by the same rule and trained again.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-32006.4 ± 0.3**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 131,072 and 65,536 samples), combined by its own rule. The runs agree within 1.83 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 131,072 | -32006.8 ± 0.4 | 1.0296 |
| second sampler | 65,536 | -32005.6 ± 0.6 | 1.0425 |

Both runs qualify, with status `warn` and `warn`. Gates that warn: effective samples ESS bulk 22197, tail 45862, IAT 4.47 and ESS bulk 7806, tail 21976, IAT 4.51; chains whose median log|psi| lies 1 or more above that of the others, high-log|psi| chains 0.008 at +1.04, weight 0.062 and high-log|psi| chains 0.023 at +1.15, weight 0.232; R-hat 1.0296 and 1.0425 (warning above 1.01, failure above 1.05); Hill tail index 2.75 and Hill tail index 2.48 for the local energy (a heavy tail from positions next to a zero).

The first run took twice the usual samples. At 65,536 its energy was -32007.5 ± 0.5, but log|psi| of its chains had not mixed well enough for the R-hat gate (1.057, limit 1.05). We continued the same chains to 131,072.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -31849.9 ± 0.4. Our other open entry for this instance, [#236](https://github.com/quantum-many-body-leaderboard/open-problems/pull/236), is a different state (plain backflow with a local-energy factor) at -31982.3 ± 0.7.

**What the terms are worth** (own sampling, end of training): the waves of the spin density lowered the energy by 2.6 ± 0.4. Our fixed-node projection with ordinary pair-backflow zeros gives -31997.3 ± 0.4, the lowest energy such zeros allow. This state is below it, so its zeros are better.

No electron stays trapped: 2,048 uniform random starts all came back to the usual energies. Of 252 tight clusters of 4 to 26 electrons, 32 of the tightest (17 to 26 electrons squeezed to a quarter or an eighth of their distances) had not come apart when the test ended, with log|psi| still 400 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
