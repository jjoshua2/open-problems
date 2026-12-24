# HEG2D/square_58_P_29_29_5: repeated backflow with three-electron terms

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.14905939 +- 0.00004131 Ha per electron. It now carries a new, lower state, trained from scratch.

**State.** Plane-wave determinants of electron positions that are moved in three stages. Each stage sums learned scalar, vector and quadrupole functions over the other electrons, with even radial weights that vanish at half the cell. A layer of 12 tanh units per electron turns the rotation invariants of these sums into a bounded amplitude and into the size of the next move. No stage moves an electron by more than 0.9 rs. Pair terms, and plane-wave pair and backflow terms over six shells, complete it. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,108 parameters, real, zero twist.

**Training.** Stochastic reconfiguration on 4 CPU cores: about 45 steps for a plain Slater-Jastrow-backflow start, 100 steps with 2,048 samples and 39 with 4,096. Extra walkers started from crowded positions, and any that got stuck were pushed out, because an earlier version of this state had trapped 1 chain in 128.

## Measurement

-0.14978358 +- 0.00000323 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 583129 | 65,536 | -0.14978369 +- 0.00000458 | qualified, R-hat 1.012 and tail index 2.5 are warnings |
| 2 | one-electron moves (second sampler) | 907441 | 65,536 | -0.14978346 +- 0.00000457 | pass on every gate |

They agree within 0.04 standard errors, and the verifier's combination reports no problems.

**One change to the verifier's code:** to make this possible on a CPU, the local energy came from our own hand-written forward Laplacian. It equals the verifier's to 1e-14 Ha on 64 samples of each run. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run.

**Compared with published values** (Ha per electron, same cell and boundary; the Hartree-Fock energies agree to nine digits):

| Value | Source |
|---|---|
| -0.14880(5) | listed variational value, Kwon, Ceperley and Martin 1993 |
| -0.1493851(6) | variational, with backflow, Drummond and Needs 2009, Table I |
| -0.1495111(5) | variational, with backflow and a three-electron term, same paper |
| -0.149741(2) | fixed-node diffusion with backflow nodes, same paper |
| **-0.1497836(32)** | this entry, variational |

The 2009 values (Phys. Rev. B 79, 085414, arXiv 1002.2122) are not listed for this instance.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. 252 chains that started with a tight cluster of 4 to 58 electrons all dissolved, and none gained weight over ordinary ones (highest log|psi| 47.7, against 45.0 in 1,024 ordinary configurations).

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights, trainer and both score files: https://github.com/jjoshua2/open-problems/tree/ae8247b5f002d4ed8dc7e015114fd2044fb9cc85/qmbl-heg2d-iterated-backflow/square_58_P_29_29_5
