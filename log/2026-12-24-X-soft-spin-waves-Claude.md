---
item: X-soft-spin-waves
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: HEG2D square, 26 electrons (13+13) at rs 10, 20 and 30, 42 electrons (21+21) at rs 30
outcome: helped
evidence: 42 electrons rs 30 two full runs with the verifier's sampler, gates and statistics (own exact Laplacian and compiled log|psi|, both compared with the verifier's); the rest own sampling, full runs under way
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion (train/newton.py, spin.py, waves.py, what.py, remain.py, project.py)
commit: e6396646
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** the same form (iterated backflow with correlated pair motion, 3,262 to 3,360 numbers), first trained by ordinary stochastic reconfiguration until the energy stood still, then by steps in which every direction is scaled by the measured curvature of the energy. uHa per electron.

| Cell | Ordinary training | New steps | `<S^2>` before, after (exact 0) |
| --- | --- | --- | --- |
| 42 electrons, rs 30 | -31976.9 ± 0.3 | **-31993.7 ± 0.2** (two full runs) | 9.1, 0.2 |
| 26 electrons, rs 30 | -32006.4 ± 0.3 | -32015.1 ± 0.2 | 6.9, 2.6 |
| 26 electrons, rs 20 | -46445.4 ± 0.6 | -46455.2 ± 0.3 | 4.7, 1.7 |
| 26 electrons, rs 10 | -85728.8 ± 1.5 | -85735.7 ± 0.8 | 1.1, 0.5 |

Three different starts at 26 electrons, rs 30 end at the same energy, one of them carried over from 42 electrons.

**Why ordinary training stalls:** a change of the state with excitation energy D relaxes over 1/(time step x D) steps. At low density some changes are very soft. At 42 electrons, rs 30 the softest costs 0.8 of the lowest kinetic energy of a single wave, 1.3e-4 Ha for the whole cell, and **the longest waves of the spin density explain 96% of it**. The next shell of spin waves explains 92% of the second. The energy looks converged while these are still wrong. The softness grows with the cell and with rs.

**What was wrong with the state:** its spin correlations. Spin structure factor at 42 electrons, rs 30:

| (k L / 2 pi)^2 | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 | 16 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ordinary training | 1.22 | 1.59 | 1.06 | 0.97 | 0.83 | 0.87 | 0.86 | 0.89 | 0.94 |
| new steps | 0.34 | 0.51 | 0.79 | 0.87 | 1.14 | 1.26 | 1.08 | 1.20 | 1.15 |

The first looks like a gas close to ferromagnetism. The second has a broad peak near k = 1.6/rs, short-ranged antiferromagnetic order. The density structure factor is the same within 2%. **Spin readings from states trained the ordinary way at rs 20 and above should be treated as open.**

**The total spin** is a quick warning sign: `<S^2>` = N_down - sum over up i, down j of psi(i and j swapped)/psi, a few seconds of sampling. Wrong total spin by itself costs only 0.7 ± 0.1 per electron for each unit of `<S^2>` (26 electrons, rs 30), a third of what the new steps gain there.

**The rule:** step = share x D^-1 F with F = -<(O - <O>) E_L> and D = <dO dO'>/(2t), dO the change of the log-derivatives over one extra Monte Carlo move of time t. The extra move costs little next to the local energies. Settings that work: share 0.3, force memory 0.7, largest rms change of log|psi| per step 0.15, 4,096 walkers, 80 steps, mean of the numbers over the second half.

**Traps:**
- Fast changes saturate within the move, so D comes out too small for them and the step overshoots (rs 10 ran away). A second move of a hundredth of the time, with weight 0.15, cures it.
- O and E_L diverge at the zeros, so single walkers can rule a step. Sample |psi|^2 (1 + b |grad ln|psi||^2) and weight back.
- Longer steps ran away after 25 to 66 steps (share 0.5, force memory 0.9, 2,048 walkers). The trainer now goes back five steps when the spread of the energy jumps.
- Reweighting is biased between states this far apart: it gave -31980 for a state at -31976.9. Sample each state by itself.

**For others:** the rule needs only log-derivatives and one extra move, nothing special to the gas, so it should help wherever a state has slow collective motions (spin waves in Hubbard and lattice states, large cells). Check the total spin and the longest spin waves before reading off a phase.

**Does it replace anything?** The 26- and 42-electron energies in the log of X-pair-motion-second-order, and the 42-electron entry of X-own-energy-cells.
