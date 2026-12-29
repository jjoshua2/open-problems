# HEG2D/square_57_P_57_0_75: floating crystal with one extra electron

**New entry, not an update.** Energies are microhartree per electron, lengths are in units of rs. The best open entry for this cell, [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177), holds a liquid state of ours at -13471.52 ± 0.15. The state here is another form and lies 19 lower. That entry is not changed.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant, all spins are alike

The triangular lattice that fits this square cell best has 56 sites. 56 electrons form that crystal and the 57th runs through it.

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Orbitals.** 56 are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The last one is a single plane wave.
- **The crystal knows its order.** The strength Q of the lattice's density waves enters U and the moves as a polynomial.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so nothing is lost by pinning it.
- **Ramp towards order.** A term set by hand drives random starts to the crystal: U gets -A N (1 - Q/b)^3 for Q < b, with A = 0.43 and b = 0.393. It costs 0.46 ± 0.09 in the crystal at rest.
- 545 trained numbers. The same form as our entry [#445](https://github.com/quantum-many-body-leaderboard/open-problems/pull/445) for 69 electrons.

**Training.** The start was the state of #445, carried to this cell by scaling rules, with the value of the last pair function at zero distance repaired. Then 2 steps that only measured and 23 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores.

## Measurement

**-13490.65 ± 0.06**, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, warm-up, statistics and gate code of our fork's research verifier (research 2.9.1, based on QMBL v1.14.3) with our own compiled code for the state:

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---:|---:|---:|---|
| 1 | all-electron moves | 7571 | 65,536 | -13490.61 ± 0.07 | qualified, warnings: R-hat 1.0212, tail index 1.52, a group of chains with higher weight |
| 2 | one-electron moves (second sampler) | 7572 | 65,536 | -13490.75 ± 0.11 | qualified, warnings: R-hat 1.0205, tail index 1.39, a group of chains with higher weight |

They agree within 1.1 standard errors, and the combination rule of verifier v1.14.3 reports no problems. Our own sampler, with moves along the drift, gives -13490.64 ± 0.07 on 65,536 other samples. **The tail warnings mean that the stated errors can be too small:** rare configurations close to a zero of psi have extreme local energies.

**Warm-up.** The research verifier makes the warm-up longer when the steps are short: 5,500 moves in run 1. After 2,000 moves from random starts, the shortest warm-up, 96 % of 256 chains of our own were ordered, and their energy was within 1 of the crystal at rest.

**Two parts were replaced** to make the runs possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 5e-14 Ha on samples of each run. The samplers' log|psi| comes from a compiled copy of `state.py`, which agrees to 1e-9 on 64 random configurations. The research verifier's `compare-evaluators` compared this code with the published state on 20 configurations: log|psi| to 2e-10. **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

This is 63 below the listed variational value, -13427.5 ± 0.5 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 128 samples of run 1 each got a cluster of 4 to 57 electrons squeezed to 0.6 to 0.12 of its size and walked on for 1,750 moves. 89 clusters dissolved. The other 39 have a log|psi| of at most -173, against -142 ± 4 in ordinary configurations, so they carry no weight.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/0383551771a399b7b2c84608837307b304582a44/research/heg2d-ladder/claude-crystal/square_57_P_57_0_75
