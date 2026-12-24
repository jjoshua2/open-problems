# HEG2D/square_74_P_37_37_5: repeated backflow with three-electron terms

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.14918147 +- 0.00010125 Ha per electron. It now carries a new, lower state.

**State.** The same form as our entry for 58 electrons at rs 5: plane-wave determinants of electron positions that are moved in three stages. Each stage sums learned scalar, vector and quadrupole functions over the other electrons, with even radial weights that vanish at half the cell. A layer of 12 tanh units per electron turns the rotation invariants of these sums into a bounded amplitude and into the size of the next move. No stage moves an electron by more than 0.9 rs. Pair terms, and plane-wave pair and backflow terms over six shells, complete it. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,216 parameters, real, zero twist.

**Training.** The weights of our 58-electron state at rs 5 were carried over: each radial function as the same function of r / rs in this cell, and the plane-wave terms as functions of the wave number. That alone gave about -0.15008. Then stochastic reconfiguration on 4 CPU cores, 14 and 32 steps with 2,048 samples each. In the second part, extra walkers started from crowded positions.

## Measurement

-0.15011164 +- 0.00000252 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.3) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 7401 | 65,536 | -0.15011217 +- 0.00000345 | qualified, R-hat 1.012, tail index 2.7 and a group of chains with higher weight are warnings |
| 2 | one-electron moves (second sampler) | 7402 | 65,536 | -0.15011103 +- 0.00000369 | qualified, R-hat 1.013 and tail index 2.7 are warnings |

They agree within 0.2 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 1e-14 Ha on 64 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

This is 2762 microhartree per electron below the best listed variational value, -0.14735 +- 0.00005 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last checks at most 1 stood far from the usual energy. In 252 more chains, a tight cluster of 4 to 74 electrons was the start. 245 dissolved. The other 7 started with every electron or nearly every one squeezed together, and their log|psi| is at most -4240, against at least 46 in ordinary chains, so they carry no weight. The highest log|psi| in any of them was 69.2, against 66.5 in 1,024 ordinary configurations.

**Cost for the verifier.** Its generic Laplacian needed about 0.25 GB per sample at 58 electrons, and more here.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/74e28cba0373db201abbe9be54cc9a3f231e5788/research/heg2d-ladder/claude-iterated-backflow/square_74_P_37_37_5
