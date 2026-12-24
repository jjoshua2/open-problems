# HEG2D/square_58_P_29_29_1: repeated backflow with pair excitations

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.20436466 +- 0.00021740 Ha per electron. It now carries a new, lower state.

**State.** Plane-wave determinants times pair excitations. The electron positions are moved in three stages, as in our entry for this cell at rs 5: each stage sums learned scalar, vector and quadrupole functions over the other electrons, turns their rotation invariants into 12 tanh features per electron, and moves the electron by at most 0.9 rs. At this density two things are new. The orbitals depend on momentum: the amplitude and phase of plane wave k at electron i are linear in the features, vector sums and quadrupole sums of all stages, with weights that differ between shells of k. And the determinants are multiplied by 1 plus a sum over excitations that lift one up and one down electron into the next four shells and conserve momentum, with one number for each of 176 symmetry classes. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,680 parameters, real, zero twist.

**Credit.** Without the two additions the state levels off near -0.2052. Momentum-dependent orbitals and pair excitations are also in entry [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) for this cell by O. Spjeldnas, whose public code we read before adding ours. Our forms and code are our own.

**Training.** The weights of the rs 5 state were carried over in units of rs. Then 40 steps of stochastic reconfiguration on 4 CPU cores with 2,048 samples, followed by 12 steps without and 41 with the additions, using averaged Gauss-Newton steps: the curvature is half the mean product of the gradients of the log-derivatives, and the gradients of earlier samples are carried along with it. Extra walkers started from crowded positions.

## Measurement

-0.20562147 +- 0.00002192 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 118807 | 65,536 | -0.20562941 +- 0.00003027 | qualified, tail index 2.5 is a warning |
| 2 | one-electron moves (second sampler) | 663901 | 65,536 | -0.20561272 +- 0.00003179 | qualified, tail index 2.7 is a warning |

They agree within 0.4 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 9e-13 Ha on 64 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 2e-12 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

**Compared with listed values** (Ha per electron):

| Value | Source |
|---|---|
| -0.20145(25) | best listed variational value, with backflow, Kwon, Ceperley and Martin 1993 |
| -0.20435(10) | fixed-node diffusion with backflow nodes, same paper |
| -0.20460(30) | fixed-node diffusion with plane-wave nodes, Tanatar and Ceperley 1989 |
| -0.205367(28) | open entry #210, variational, as stated there |
| **-0.20562147(2192)** | this entry, variational |

The state is below every listed value, the fixed-node ones included, and 0.00025(4) below #210.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, every tight cluster of 4 to 58 electrons dissolved except 7 in which all 58 electrons were squeezed to an eighth of their size. Those were still loosening at the end, with a log|psi| more than 150 below ordinary, so they carry no weight.

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/3798af5224f0dc6ac4afe02b40467461cd643e24/qmbl-heg2d-iterated-backflow/square_58_P_29_29_1
