# HEG2D/square_58_P_29_29_5: repeated backflow with pair excitations

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.14905939 +- 0.00004131 Ha per electron, then our repeated-backflow state without pair excitations at -0.14978358 +- 0.00000323. It now carries a new, lower state.

**State.** Plane-wave determinants times pair excitations. The electron positions are moved in three stages, as before: each stage sums learned scalar, vector and quadrupole functions over the other electrons, turns their rotation invariants into 12 tanh features per electron, and moves the electron by at most 0.9 rs. Two things are new. The orbitals depend on momentum: the amplitude and phase of plane wave k at electron i are linear in the features, vector sums and quadrupole sums of all stages, with weights that differ between shells of k. And the determinants are multiplied by 1 plus a sum over excitations that lift one up and one down electron into the next four shells and conserve momentum, with one number for each of 176 symmetry classes. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,680 parameters, real, zero twist.

**Credit.** We first added momentum-dependent orbitals and pair excitations at rs 1, after reading the public code of entry [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) by O. Spjeldnas, which has both. Our forms and code are our own.

**Training.** The previous state of this entry was trained further on 4 CPU cores: 50 averaged Gauss-Newton steps with 2,048 samples each. The curvature is half the mean product of the gradients of the log-derivatives, and the gradients of earlier samples are carried along with it. The two additions started at zero. Extra walkers started from crowded positions.

## Measurement

-0.14987805 +- 0.00000240 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 271931 | 65,536 | -0.14987874 +- 0.00000335 | qualified, R-hat 1.011 and tail index 2.6 are warnings |
| 2 | one-electron moves (second sampler) | 804417 | 65,536 | -0.14987732 +- 0.00000343 | qualified, R-hat 1.011, warm-up and tail index 2.7 are warnings |

They agree within 0.3 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 3e-14 Ha on 64 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 8e-12 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

**Compared with published values** (Ha per electron):

| Value | Source |
|---|---|
| -0.14880(5) | listed variational value, Kwon, Ceperley and Martin 1993 |
| -0.1495111(5) | variational, with backflow and a three-electron term, Drummond and Needs 2009 |
| -0.149741(2) | fixed-node diffusion with backflow nodes, same paper |
| -0.1497836(32) | this entry before the update |
| **-0.14987805(240)** | this entry, variational |

The 2009 values (Phys. Rev. B 79, 085414, arXiv 1002.2122) are not listed for this instance. Cell and boundary are the same, and the Hartree-Fock energies agree to nine digits.

**Crowded configurations.** Of 2,048 chains from uniform random positions, all reached ordinary configurations. One of them showed an energy far from the rest in the last snapshot, with an ordinary log|psi|. 252 chains that started with a tight cluster of 4 to 58 electrons all dissolved, and none gained weight over ordinary ones.

**Cost for the verifier.** Its generic Laplacian needs about 0.25 GB per sample, so a chunk of 64 takes about 16 GB.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/db0dbc2a21dc10ba3ab168242230edc390391e14/qmbl-heg2d-iterated-backflow/square_58_P_29_29_5
