# HEG2D/square_58_P_29_29_20: repeated backflow with pair excitations

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.04622691 +- 0.00000630 Ha per electron, then a refit of it with a capped three-body term, made by Muse, at -0.04626027 +- 0.00000841 by its own sampling, then our repeated-backflow state without pair excitations at -0.04635981 +- 0.00000049. It now carries a new, lower state.

**State.** Plane-wave determinants times pair excitations. The electron positions are moved in three stages, as before: each stage sums learned scalar, vector and quadrupole functions over the other electrons, turns their rotation invariants into 12 tanh features per electron, and moves the electron by at most 0.9 rs. Two things are new. The orbitals depend on momentum: the amplitude and phase of plane wave k at electron i are linear in the features, vector sums and quadrupole sums of all stages, with weights that differ between shells of k. And the determinants are multiplied by 1 plus a sum over excitations that lift one up and one down electron into the next four shells and conserve momentum, with one number for each of 176 symmetry classes. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,680 parameters, real, zero twist.

**Credit.** We first added momentum-dependent orbitals and pair excitations at rs 1, after reading the public code of entry [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) by O. Spjeldnas, which has both. Our forms and code are our own.

**Training.** The previous state of this entry was trained further on 4 CPU cores: 40 averaged Gauss-Newton steps with 2,048 samples each. The curvature is half the mean product of the gradients of the log-derivatives, and the gradients of earlier samples are carried along with it. The two additions started at zero. Extra walkers started from crowded positions.

## Measurement

-0.04637130 +- 0.00000037 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 447811 | 65,536 | -0.04637105 +- 0.00000053 | qualified, R-hat 1.013, tail index 2.0 and chains with higher log psi are warnings |
| 2 | one-electron moves (second sampler) | 930557 | 65,536 | -0.04637155 +- 0.00000053 | qualified, R-hat 1.015 and tail index 2.0 are warnings |

They agree within 0.7 standard errors, and the verifier's combination reports no problems. The tail index is the point to know about this state. It lies at 2.0, where the verifier warns that an error bar becomes unreliable. The rare large samples barely matter here: without the 50 largest of each run the means are -0.04637033 and -0.04637077, and resampling whole chains gives an error bar of 0.00000035 per run, below the one stated.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 4e-16 Ha on 64 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 2e-12 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

**Compared with listed values** (Ha per electron):

| Value | Source |
|---|---|
| -0.046125(10) | best listed variational value, with backflow, Kwon, Ceperley and Martin 1993 |
| -0.046325(5) | fixed-node diffusion with backflow nodes, same paper |
| -0.046365(10) | fixed-node diffusion with plane-wave nodes, Tanatar and Ceperley 1989 |
| -0.04635981(49) | this entry before the update |
| **-0.04637130(37)** | this entry, variational |

The state is below every listed value. The 1989 fixed-node value agrees with it within its own error.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, a tight cluster of 4 to 58 electrons dissolved unless 23 or more electrons were squeezed to an eighth of their size, or 45 to a quarter. Of these, 29 chains stay packed, but their log|psi| is more than 170 below ordinary, so they carry no weight.

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/2c52ee85445f4da53c391af0c3e9b7576b5409d2/qmbl-heg2d-iterated-backflow/square_58_P_29_29_20
