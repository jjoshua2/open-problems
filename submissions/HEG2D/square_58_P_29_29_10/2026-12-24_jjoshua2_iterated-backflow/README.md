# HEG2D/square_58_P_29_29_10: repeated backflow with three-electron terms

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.08525378 +- 0.00001537 Ha per electron, then a refit of it with a capped three-body term, made by Muse, at -0.08538238 +- 0.00001743 by its own sampling. It now carries a new, lower state.

**State.** The same form as our entry for this cell at rs 5: plane-wave determinants of electron positions that are moved in three stages. Each stage sums learned scalar, vector and quadrupole functions over the other electrons, with even radial weights that vanish at half the cell. A layer of 12 tanh units per electron turns the rotation invariants of these sums into a bounded amplitude and into the size of the next move. No stage moves an electron by more than 0.9 rs. Pair terms, and plane-wave pair and backflow terms over six shells, complete it. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,108 parameters, real, zero twist.

**Training.** The weights of the rs 5 state were carried over in units of rs, with the pair terms scaled by the square root of the density ratio, which already gave about -0.08544. Then stochastic reconfiguration on 4 CPU cores: 30 steps with 2,048 samples and 32 with 4,096. Extra walkers started from crowded positions, and any that got stuck were pushed out.

## Measurement

-0.08551945 +- 0.00000113 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 310529 | 65,536 | -0.08552049 +- 0.00000161 | qualified, R-hat 1.011 and tail index 2.3 are warnings |
| 2 | one-electron moves (second sampler) | 746203 | 65,536 | -0.08551844 +- 0.00000158 | qualified, R-hat 1.012 and tail index 2.7 are warnings |

They agree within 0.9 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 3e-15 Ha on 64 samples of each run. In run 2, the sampler's log|psi| came from a compiled copy of the state, which equals state.py to 1e-12 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

**Compared with listed values** (Ha per electron):

| Value | Source |
|---|---|
| -0.08500(1) | best listed variational value, with backflow, Kwon, Ceperley and Martin 1993 |
| -0.085430(5) | fixed-node diffusion with backflow nodes, same paper |
| -0.085525(40) | fixed-node diffusion with plane-wave nodes, Tanatar and Ceperley 1989 |
| **-0.08551945(113)** | this entry, variational |

The state is below the 1993 fixed-node value with the better nodes, and level with the 1989 one within its error.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, a tight cluster of 4 to 58 electrons dissolved unless 45 or more electrons were squeezed to a quarter or an eighth of their size. Of those 21 chains, 14 were still packed at the end, but their log|psi| is thousands below ordinary, so they carry no weight.

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/663b050231d64c3755e9269e0dfe9ee562e42860/qmbl-heg2d-iterated-backflow/square_58_P_29_29_10
