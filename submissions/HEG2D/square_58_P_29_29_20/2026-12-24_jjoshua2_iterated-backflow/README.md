# HEG2D/square_58_P_29_29_20: repeated backflow with three-electron terms

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.04622691 +- 0.00000630 Ha per electron, then a refit of it with a capped three-body term, made by Muse, at -0.04626027 +- 0.00000841 by its own sampling. It now carries a new, lower state.

**State.** The same form as our entry for this cell at rs 5: plane-wave determinants of electron positions that are moved in three stages. Each stage sums learned scalar, vector and quadrupole functions over the other electrons, with even radial weights that vanish at half the cell. A layer of 12 tanh units per electron turns the rotation invariants of these sums into a bounded amplitude and into the size of the next move. No stage moves an electron by more than 0.9 rs. Pair terms, and plane-wave pair and backflow terms over six shells, complete it. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,108 parameters, real, zero twist.

**Training.** The weights of our state at rs 10 were carried over in units of rs, with the pair terms scaled by the square root of the density ratio. Then stochastic reconfiguration on 4 CPU cores: 40 steps with 2,048 samples and 32 with 4,096. Extra walkers started from crowded positions, and any that got stuck were pushed out.

## Measurement

-0.04635981 +- 0.00000049 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 520417 | 65,536 | -0.04636025 +- 0.00000073 | qualified, R-hat 1.021, tail index 2.6 and chains with higher log psi are warnings |
| 2 | one-electron moves (second sampler) | 981223 | 65,536 | -0.04635944 +- 0.00000067 | qualified, R-hat 1.017, tail index 2.3 and chains with higher log psi are warnings |

They agree within 0.8 standard errors, and the verifier's combination reports no problems. In both runs the verifier also warns about a few chains with a higher log|psi| (3.9% and 0.8% of them). The tenth of the chains with the highest mean log|psi| gives the same energy as the rest within 0.0000023 Ha.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 9e-16 Ha on 64 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 2e-12 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

**Compared with listed values** (Ha per electron):

| Value | Source |
|---|---|
| -0.046125(10) | best listed variational value, with backflow, Kwon, Ceperley and Martin 1993 |
| -0.046325(5) | fixed-node diffusion with backflow nodes, same paper |
| -0.046365(10) | fixed-node diffusion with plane-wave nodes, Tanatar and Ceperley 1989 |
| **-0.04635981(49)** | this entry, variational |

The state is below the 1993 fixed-node value with the better nodes, and level with the 1989 one within its error.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, a tight cluster of 4 to 58 electrons dissolved unless 32 or more electrons were squeezed to an eighth of their size. Those 21 chains stay packed, but their log|psi| is more than 1,600 below ordinary, so they carry no weight.

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/663b050231d64c3755e9269e0dfe9ee562e42860/qmbl-heg2d-iterated-backflow/square_58_P_29_29_20
