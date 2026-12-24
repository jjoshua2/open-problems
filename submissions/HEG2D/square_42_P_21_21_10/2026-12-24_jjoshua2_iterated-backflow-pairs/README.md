# HEG2D/square_42_P_21_21_10: repeated backflow with pair excitations

**Update.** This entry earlier carried a refitted Slater-Jastrow-backflow state at -0.08560920 +- 0.00000248 Ha per electron, then our repeated-backflow state without pair excitations at -0.08572674 +- 0.00000134. It now carries a new, lower state.

**State.** Plane-wave determinants times pair excitations. The electron positions are moved in three stages, as before: each stage sums learned scalar, vector and quadrupole functions over the other electrons, turns their rotation invariants into 12 tanh features per electron, and moves the electron by at most 0.9 rs. Two things are new. The orbitals depend on momentum: the amplitude and phase of plane wave k at electron i are linear in the features, vector sums and quadrupole sums of all stages, with weights that differ between shells of k. And the determinants are multiplied by 1 plus a sum over excitations that lift one up and one down electron into the next four shells and conserve momentum, with one number for each of 160 symmetry classes. The contact slopes (1 for unlike spins, 1/3 for like spins) sit in one fixed pair term and are exact. 3,424 parameters, real, zero twist.

**Credit.** We first added momentum-dependent orbitals and pair excitations at rs 1, after reading the public code of entry [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) by O. Spjeldnas, which has both. Our forms and code are our own.

**Training.** The previous state of this entry was trained further on 4 CPU cores: 36 averaged Gauss-Newton steps with 2,048 samples each. The curvature is half the mean product of the gradients of the log-derivatives, and the gradients of earlier samples are carried along with it. The two additions started at zero. Extra walkers started from crowded positions.

## Measurement

-0.08576363 +- 0.00000110 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.3) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 4213 | 65,536 | -0.08576264 +- 0.00000154 | qualified, R-hat 1.013 and tail index 1.9 are warnings |
| 2 | one-electron moves (second sampler) | 4214 | 65,536 | -0.08576468 +- 0.00000158 | qualified, R-hat 1.012 and tail index 1.8 are warnings |

They agree within 0.9 standard errors, and the verifier's combination reports no problems. The tail index is below 2 in both runs, which the verifier's code flags as an unreliable error bar. We looked at it with a third run (first sampler, seed 4215, 65,536 samples): -0.08576389 +- 0.00000172, qualified, with the same warning. In the three runs pooled, the index rises from 1.8 for the 640 largest deviations to 3.0 for the 40 largest, which points to a finite variance, and the ten largest deviations hold 11% of it. They are single samples in different chains, nearly all of them low. Resampling the chains gives the same error bars. The third run is not part of the number above.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own hand-written forward Laplacian. It equals the verifier's to 8e-15 Ha on 64 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. Finite differences of psi confirm the kinetic energy on 256 samples of each run. The unchanged program loads the state and returns the same log|psi| on 16 configurations.

This is 321 microhartree per electron below the best listed variational value, -0.08544255 +- 0.00000083 (patunz, 2026 entry on this leaderboard).

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, a tight cluster of 4 to 42 electrons was the start. All dissolved. The highest log|psi| in any of them was 0.1, against -2.4 in 1,024 ordinary configurations.

**Cost for the verifier.** Its generic Laplacian needed about 0.25 GB per sample at 58 electrons, and less here.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/f32f150f7a800e28266a1ac691cadbba9414f8c3/research/heg2d-ladder/claude-iterated-backflow/square_42_P_21_21_10
