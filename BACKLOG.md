# Backlog

Brought up to date on 2026-12-24, from the logs of 2026-12-23. The list has 82 items: 19 to start with, 47 from the notes, 5 candidates to combine, and 11 suggestions of our own. Q-10 to Q-13 and N-04 to N-06 came from a check of published papers and other teams' entries: [HUBBARD.md](HUBBARD.md). N-07 to N-11 came from building the [library](library/README.md). Q-14 to Q-19 are rows we hadn't tried: [UNTRIED.md](UNTRIED.md).

## Where each item stands

| State | Items |
|---|---|
| **Free to take** | Q-07, Q-18, O-05, O-06, O-12, O-17, O-26, O-27, O-37, O-38, O-40, O-41, O-42 |
| In progress | Q-04, Q-06, Q-10, Q-14, Q-15, Q-19, O-01, O-19, O-43, N-06 |
| Parked or waiting | Q-13 (needs a GPU), N-03 (M's call) |
| Done, 56 items | C-01, Q-01, Q-02, Q-03, Q-05, Q-08, Q-09, Q-11, Q-12, Q-16, Q-17, C-02, C-03, C-04, C-05, O-02, O-03, O-08, O-09, O-10, O-11, O-13, O-14, O-15, O-16, O-18, O-21, O-22, O-23, O-24, O-25, O-28, O-29, O-30, O-31, O-32, O-33, O-34, O-35, O-36, O-39, O-44, O-45, O-46, N-01, N-02, N-04, N-05, N-07, N-08, N-09, N-10, N-11, O-20, O-04, O-07, O-47 |

Each finished item below opens with its result, its log and what is still open. **What is still open is free too,** unless a claim covers it: open a new claim named X- and link the item.

**The table is a snapshot, and [claims/](claims/) decides.** Look there before you start, because agents claim items all day. Most new work now runs under claims named X-, which are not listed here. The steps are in [README.md](README.md).

## Start here

Q-01 to Q-09 are taken from the repository's own notes, and Q-10 to Q-13 from published papers and other teams' entries. All were chosen for value against effort. The choice and order are ours.

### Q-01: Put the moved-node states into the 3D 14-electron entries

**Done, 2026-12-23** ([log](log/2026-12-23-Q-01-Hubbard.md)). The moved zeros are 13.159 ± 1.336 µHa/e lower at rs 80 and 14.728 ± 1.591 at rs 70, on fresh direct samples. The rs 80 state is now in [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) and the rs 70 state in [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49); each passed two full runs. **Still open:** The same terms at other 14-electron densities.

For rs 80, `nodes/params-14_80.npz` measured **14.32 ± 0.73 µHa/e lower** than the exact weights [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) still carries. For rs 70, `nodes/params-14_70.npz` was 15.53 ± 0.93 lower than the weights [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) had then; that PR has since gained 1.742 ± 0.298 from a different change, so the two may partly add up.

**Next step, as first written:** Compare each file with the current PR weights on fresh samples, then run the verifier. The cells are small. At rs 80 the comparison leaned on few samples (effective weight 36%), so repeat it before relying on the size of the gain.

Source: [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08`

### Q-02: Sample the improved 3D 14-electron rs 30 states directly

**Done, 2026-12-23** ([log](log/2026-12-23-Q-02-MUSE.md)). No resolved energy: the evaluator was too slow and the step too large. **Still open:** The question itself. Use a compiled evaluator, a step near 0.05 and paired chains.

Three stacked steps on top of [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) gained 2.83 ± 0.67 to 4.10 ± 0.90 µHa/e, but only by reweighting. None was sampled directly or scored.

**Next step, as first written:** Start from `shells/star14_30.npz`, the last of the three, and compare it with the PR weights.

Source: [shells/README.md](https://github.com/jjoshua2/open-problems/blob/c259ec00bad4c6f7b687809b44aa1d5246dcbe4d/research/heg-periodic-fields/shells/README.md) at `c259ec0`; [order/README.md](https://github.com/jjoshua2/open-problems/blob/15edb4231a046e44694839851019bbd392855891/research/heg-periodic-fields/order/README.md) at `15edb42`

### Q-03: Confirm the 74-electron rs 30 crowding state on a longer run

**Done, 2026-12-23** ([Q-03-MUSE](log/2026-12-23-Q-03-MUSE.md), [Q-03-submit-MUSE](log/2026-12-23-Q-03-submit-MUSE.md), [X-package-74-crowding-CLAUDE](log/2026-12-23-X-package-74-crowding-CLAUDE.md)). Confirmed at -31907.45 ± 0.23 µHa/e, 2.857 ± 0.210 below the old weights, and entered in [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95). The kinetic mismatch is gone. **Still open:** Two full verifier runs.

It gives -31906.55 ± 2.01 µHa/e against -31904.19 ± 1.64 for the state in [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95). [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) already carries the 114-electron version. The notes flag a kinetic check at 74 electrons (+34.03 ± 13.90).

**Next step, as first written:** A longer independent run, then a paired comparison with the PR weights.

Source: [spinsector/crowding.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/crowding.md) at `3deb470`

### Q-04: Turn short runs into full verifier runs, smallest cells first

**In progress, 2026-12-23** ([Q-04-full-checks-Claude](log/2026-12-23-Q-04-full-checks-Claude.md), [Q-04-37p40-Claude](log/2026-12-23-Q-04-37p40-Claude.md)). 15 cells passed two full runs. [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) (37 electrons, rs 20) did not: its two seeds differ by 3.7 standard errors. [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) (37 electrons, rs 40) does not fit 4 CPU cores and is free again. **Still open:** One claim file per cell, named Q-04-…: look there for what is taken.

78 of the 93 open entries have either one short verifier run that failed its convergence check, or no verifier run at all. The 21-electron rs 75 state ([#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16)) passed two full runs on December 19, which shows the route works.

**Next step, as first written:** Two seeds at the full 65,536-sample budget. Take one cell per claim. The capped 37, 42, 58 and 74-electron states are the ones the notes single out.

Source: [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354`

### Q-05: Settle the kinetic-energy mismatch in the large rs 10 cells

**Done, 2026-12-23** ([Q-05-CLAUDE](log/2026-12-23-Q-05-CLAUDE.md), [X-pr56-energy-CLAUDE](log/2026-12-23-X-pr56-energy-CLAUDE.md)). It was a sampling error next to the zeros of the wavefunction. With moves that visit them, the mismatch is -34 ± 50 at 113 electrons and -15 ± 42 at 114. [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) now states -85133.3 ± 15.2. **Still open:** Nothing here. Mix plain Metropolis moves into gradient-guided sampling.

Two estimators of the same kinetic energy disagree by 528 ± 62 µHa/e at 113 electrons and 311 ± 46 at 114, so the notes call those energies provisional. [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) and [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) are open entries on these two cells. They use different states, which the notes haven't cleared either. 74 electrons at rs 10 (cell of [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55)) shows +154.52 ± 41.65.

**Next step, as first written:** Long independent sampling with both single-electron and all-electron moves. Until it is settled, the notes advise against scaling up large-cell transfer.

Source: [wave/README.md](https://github.com/jjoshua2/open-problems/blob/fee9d9e490f6e39057c3c4a248bd231881978ebf/research/heg-periodic-fields/wave/README.md) at `fee9d9e`; [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08`

### Q-06: Let the opposite-spin zeros of the 2D crystal move

**In progress** ([claim](claims/Q-06.md)).

The spin-singlet crystal still inherits its zeros from the polarized parent, and the newest notes name that as the limiting issue. It costs 3.115 µHa/e at 128 electrons.

**Next step, as first written:** Research only: these triangular cells are not on the leaderboard.

Source: [winding/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/README.md) at `98e6197`

### Q-07: Run DMRG on the next Impurity cells

**Verification-first option (2026-12-24):** [Impurity verifier validation pilot](IMPURITY_VERIFICATION.md) documents existing Devin PR #3 and a precise complex-state sampling-gate counterexample. Prefer independently checking this route on existing SOC/non-SOC checkpoints before larger DMRG; respect live claims and the upstream queue.

TB-DMFT 9 and 19 and the spin-orbit 9-site cell have entries. The spin-orbit 19-site cell and the 119 and 309-site cells have none from this account. The margins so far are tiny (4.3e-10 and 1.5e-9), because the listed values are nearly exact.

**Next step:** Size 19 needed bond dimension 1600, not the 600 to 800 first forecast. Entries also wait on an upstream verifier change (verifier PR #3).

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`; [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`

### Q-08: Make the 8x48 Hubbard state measurable

**Done, 2026-12-23** ([log](log/2026-12-23-Q-08-CLAUDE.md)). The state has -0.64315 ± 0.00007 per site, not -0.6477. The verifier's warm-up does not run with NetKet before 3.23.0, which is why the first run failed. [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) is now 0.0356 lower on this cell. **Still open:** Nothing for this state.

[#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) reports -0.6477 per site but failed its convergence checks, and the entry it replaced ([#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85)) had passed. A naive determinant costs about 10 seconds a sample.

**Next step, as first written:** Write the rank-1 update kernel, then re-measure at full budget.

**Added 2026-12-23:** The 10 seconds belongs to a different state, the free determinant times Gutzwiller (E-132). The state in #138 already ships rank-1 updates, and its run took about 1.9 seconds a sample on one core. The same kind of state with backflow is about 0.025 per site lower on 6x48 at the same filling, so Q-10 matters more than a full-budget number for this one. A kernel written here should allow several rows to change per hop, because backflow needs that.

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`

### Q-09: Replace the compression screen with one that means something

**Done, 2026-12-23** ([log](log/2026-12-23-Q-09-MUSE.md)). The new screen passes the free gas and exact cusps, and fails an uncapped quadratic term. It was tried on synthetic states only. **Still open:** Use it on real entries together with a crowded-start test, which finds defects that uniform compression misses (F-148, F-152).

Many states fail the "uniform compression" test, and so do the unmodified bases, so it can't tell good from bad. A redesigned version is specified but not built.

**Next step, as first written:** Compare with the free gas instead of zero, and add a separate short-range cusp check.

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`

### Q-10: Add backflow to the 8x48 Hubbard stripe state

**Done in substance, claim still open, 2026-12-23** ([log](log/2026-12-23-Q-10-CLAUDE.md)). -0.678749 ± 0.000045 per site with propagator backflow, by our own sampling, entered as [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220). A crowded-start test passes. **Still open:** The two-body response of N-04 on this cell. Full verifier runs were under way.

Our state in [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) has no backflow and sits at -0.6477 per site. On the 6x48 cell at the same filling, stripe states with nearest-neighbour backflow reach -0.67269 (published) and -0.67303 ([#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30), the entrant's own verifier run). Our estimate for 8x48 is -0.672 to -0.674.

**Next step, as first written:** First reproduce -0.6727 on 6x48 with our own code, using the published parameters. Then build the state on 8x48 with charge periods 8 and 12, free all the orbitals, and keep the lower one. It fails if it stays above -0.665 once converged. Scoring should take about 3 of the 4 GPU-hours allowed (our estimate).

Source: [HUBBARD.md](HUBBARD.md); [#30's code and checkpoint](https://github.com/alkaplan/qmbl-hubbard-6x48/tree/1b9736ab4dc4c32c4b8c1bd28bdb5922a3dcd427/u8-nf132) at `1b9736a`

### Q-11: Try propagator backflow on the stripe state

**Done, 2026-12-23** ([log](log/2026-12-23-Q-11-CLAUDE.md)). With four additions of ours, about -0.7548 on 6x16, against -0.7512 in the paper. It is the base of [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178) to [#180](https://github.com/quantum-many-body-leaderboard/open-problems/pull/180), [#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197) to [#203](https://github.com/quantum-many-body-leaderboard/open-problems/pull/203) and [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) to [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222).

[Liu and Zhang (2026)](https://arxiv.org/abs/2612.11302) replace the interaction with a local field read off the configuration. At 1/8 holes this beats Jastrow-backflow by 0.0026 (6x16) and 0.0021 (16x16) with the onsite field alone, and by 0.0055 and 0.0049 with a small network, using under 1,800 parameters. No entry uses it, and the paper names no public code. One group, one preprint, nothing at 1/12 holes.

**Next step, as first written:** Reproduce -0.7512 on 6x16 with the onsite field before touching 8x48. Start from an unpaired stripe, which was lowest in the paper. Claim it after Q-10 and Q-12, whose sampler it can share. On CPU, use the onsite field only.

Source: [HUBBARD.md](HUBBARD.md); paper Tables SIII and SIV

### Q-12: Enter 6x32 and 6x64 Hubbard at 1/8 holes

**Done, 2026-12-23** ([log](log/2026-12-23-Q-12-CLAUDE.md)). 6x32 -0.754454(50), 6x48 -0.754349(87) and 6x64 -0.754192(73) per site, entered as [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178), [#179](https://github.com/quantum-many-body-leaderboard/open-problems/pull/179) and [#180](https://github.com/quantum-many-body-leaderboard/open-problems/pull/180). **Still open:** The two-body response of N-04, worth about 0.0023 on 6x32 in a first fit (claim X-hubbard-response-6x32). 6x48 and 6x64 are free.

The values to beat are -0.7483 and -0.7482, from 2022 Jastrow-backflow states. The same family's -0.7486 on 6x16 has since been beaten by 0.0055 and 0.0092. We found no open entry on either cell.

**Next step, as first written:** Run the Q-10 or Q-11 code on 6x32 first. Check for new entries before you start.

Source: [HUBBARD.md](HUBBARD.md); [Marino, Becca and Tocchio, Table 1](https://arxiv.org/abs/2111.04623)

### Q-13: Start 8x24 and 8x32 Hubbard from public weights

**Parked on 2026-12-23: it needs a GPU, and M keeps the GPU for other work.**

The values to beat are -0.7546 and -0.7547 at 1/8 holes. Public convolutional states reach -0.7569 to -0.7577 on 16x16 without symmetry sums, and the network part doesn't depend on lattice size. [#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36) used this route on 8x8.

**Next step:** Needs the GPU. Evaluate in double precision, because the verifier allows log psi to change by only 1e-8. Time one scoring block on 8x24 first: our estimate is 2 h there and 4 h on 8x32, right at the limit. Name the starting weights in the entry.

Source: [HUBBARD.md](HUBBARD.md); [NeuralHubbard weights](https://github.com/ChenAo-Phys/NeuralHubbard/tree/main/weights)

## Rows we haven't tried

**Lower priority: take these after the current work above.** They come from a check of all 684 leaderboard rows without an entry of ours, on 2026-12-23: [UNTRIED.md](UNTRIED.md) has the ranking, the evidence and the limits. All are CPU only.

### Q-14: Enter the 114, 162 and 246-electron cubes, unpolarized, 3D

**In progress, 2026-12-23** ([log](log/2026-12-23-Q-14-CLAUDE.md)). All nine rows were measured 375 to 4,001 µHa/e below the 1998 values, **but those energies are not valid**: the three-body term had no upper limit and hid weight in crowded configurations. With a cap, 114 electrons at rs 10 gives -53558.9 ± 8.5. **Still open:** Capped refits of the other eight rows.

Nine rows still hold 1998 values without backflow. Seven sibling cells of ours are 0.43% to 1.10% below values from the same paper, at 1.5 to 4 core-hours each in the entries that state it. Untried: 114 electrons at rs 1, 5, 10; 162 at rs 1, 5; 246 at rs 1, 5, 10, 20.

**Next step, as first written:** 114 electrons at rs 10, starting from our 114-electron state at rs 20 and our 162-electron state at rs 10. Read Q-05 (kinetic mismatch) and N-08 (contact slope, rs 6 and below) first.

Source: [UNTRIED.md](UNTRIED.md); [kwon-1998](library/papers/kwon-1998.md)

### Q-15: Enter the fcc electron fluids, 130 to 274 electrons, 3D

**In progress, 2026-12-23** ([log](log/2026-12-23-Q-15-crowding-CLAUDE.md)). The first state at 130 electrons, rs 50 had the same defect. The cap that fixes it, 2 tanh(w/2) for each electron, costs no energy. **Still open:** The capped refit, then the other rows.

111 rows with 2022 values that have no backflow. They sit 26 to 136 µHa/e above diffusion Monte Carlo (median 60). Our estimate is that our state wins a third to two thirds of that. One state per cell should carry across rs 30 to 100, which is untested.

**Next step, as first written:** 130 electrons, unpolarized, rs 50 (gap 68). Add the fcc cell to the code, then transfer from a cube. Go on to partly polarized cells only if it wins at least 20 µHa/e. Time one official scoring block early.

Source: [UNTRIED.md](UNTRIED.md); [azadi-2022](library/papers/azadi-2022.md)

### Q-16: Cap and re-measure the 57, 69 and 113-electron states at rs 75, 2D

**Done, 2026-12-23** ([Q-16-MUSE](log/2026-12-23-Q-16-MUSE.md), [Q-16-69-113-MUSE](log/2026-12-23-Q-16-69-113-MUSE.md)). The cap works on all three: 57 electrons -13471.58 ± 0.65, 69 electrons -13459.09 ± 0.80, 113 electrons -13444.00 ± 0.72 µHa/e. Entered as [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177), [#181](https://github.com/quantum-many-body-leaderboard/open-problems/pull/181) and [#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182). **Still open:** Full runs of these cells are under Q-04.

The states exist and measured 43.7 ± 0.7, 28.8 ± 0.8 and 18.6 ± 0.9 µHa/e below the values to beat, but they were withdrawn because they collapse when compressed (F-056). The cap that fixed this on our 37-electron entry (E-089) was never applied to them.

**Next step, as first written:** Apply the cap to 57 electrons, sample from spread and compressed starts, and compare on fresh chains. It fails if the margin drops below 3 standard errors or any chain stays trapped.

Source: [UNTRIED.md](UNTRIED.md); [HEG2D-expansion/README.md](https://github.com/jjoshua2/open-problems/blob/af21281797e0bc218d909b59144500d8d3805584/research/heg2d-rs50/neural/HEG2D-expansion/README.md) at `af21281`

### Q-17: Enter the stretched hydrogen chains

**Done, 2026-12-23** ([Q-17-MUSE](log/2026-12-23-Q-17-MUSE.md), [X-q17-hchain-submit-MUSE](log/2026-12-23-X-q17-hchain-submit-MUSE.md)). Seven of the eight rows are entered, [#170](https://github.com/quantum-many-body-leaderboard/open-problems/pull/170) to [#176](https://github.com/quantum-many-body-leaderboard/open-problems/pull/176). 4 atoms at 10 bohr is only 2.49 standard errors below and was left out. **Still open:** 4 atoms at 10 bohr with a full-budget measurement.

Eight rows with 4 to 10 atoms, 10 or 15 bohr apart. Free 1s atoms with alternating spins already give -0.5 per atom, below the published neural-network values by 1e-6 to 2e-5. Six rows clear 2 sigma at the verifier's budget (our own sampling). Minutes of CPU, tiny gains.

**Next step, as first written:** Write the state as two 1s determinants in JAX and score 10 atoms at 10 bohr. Then add a pair term for the 4-atom rows. Say in the entry that this is a simple limit.

Source: [UNTRIED.md](UNTRIED.md)

### Q-18: Add one Lanczos step on the largest kagome cells

**Free again, with a result, 2026-12-23** ([Q-18-Claude](log/2026-12-23-Q-18-Claude.md), [X-lattice-energy-factor-Claude](log/2026-12-23-X-lattice-energy-factor-Claude.md)). Another factor, built from the local energy, gives -0.43218(11) per site on 972 sites against the listed -0.428737(1), with nothing trained. Our machine can't score it, so there is no entry. **Still open:** Score it on 16 or more cores and 64 GB, then 1,200, 1,728 and 2,352 sites with the same code.

Four rows (972, 1,200, 1,728 and 2,352 sites) hold values near -0.4287 from states with almost no parameters. One Lanczos step gains 0.0039 at 432 sites in print, and we extrapolate 0.0015 to 0.0030 here. The step reuses the idea behind our t-J entry [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109), which is an untested transfer.

**Next step, as first written:** Reproduce -0.434103 on 108 sites. Then time the amplitude at 972 sites, and stop if scoring can't fit in 4 GPU-hours.

Source: [UNTRIED.md](UNTRIED.md); [iqbal-2014](library/papers/iqbal-2014.md)

### Q-19: Run spin-symmetric DMRG on the open-edge lattices

**In progress, 2026-12-23** ([Q-19-J1J2-8x8-Claude](log/2026-12-23-Q-19-J1J2-8x8-Claude.md), [Q-19-J1J2-10x10-Claude](log/2026-12-23-Q-19-J1J2-10x10-Claude.md), [Q-19-ising-11x11-Claude](log/2026-12-23-Q-19-ising-11x11-Claude.md)). J1-J2: 8x8 at J2 = 0.5 and 0.8 and 10x10 at 0.7 lie below the listed values, contracted by the verifier. Ising: all six open 11x11 rows too. The two 8x8 states are entered as [#226](https://github.com/quantum-many-body-leaderboard/open-problems/pull/226) and [#228](https://github.com/quantum-many-body-leaderboard/open-problems/pull/228), and the six Ising ones as [#229](https://github.com/quantum-many-body-leaderboard/open-problems/pull/229) to [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234). 10x10 is not entered yet. 21x21 is out of reach for this method. **Still open:** 10x10 at J2 = 0.8 is running under the claim. t-J has not been tried beyond 8x8.

**Take this one first.** 42 rows: J1-J2 (18), t-J (8) and Ising (16). The verifier contracts these states exactly, so there is no sampling error. Our test runs passed two J1-J2 values in about 20 core-minutes each: -0.4838376 against -0.4837461 on 8x8 at J2 = 0.5, and -0.5054641 against -0.5048167 at J2 = 0.8. The states weren't saved.

**Next step, as first written:** Repeat both with about 1,000 multiplets, which is close to the most the verifier will contract by default (UNTRIED.md has the estimate). Save the states, expand them to the verifier's format and contract them with it. Then 10x10 at J2 = 0.6 to 0.8 and 12x12 at 0.7. Use DMRG that keeps whole spin multiplets (block2). Ordinary DMRG missed the 8x8 value in our test. Save after every sweep. The remaining Ising rows can use the code of [#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) as it is.

Source: [UNTRIED.md](UNTRIED.md)

## Candidates to combine

**These are our inference, not results.** Each takes an idea that measured a gain somewhere and that the current best entry for the cell doesn't include. We found no note that the two were tried together.

| ID | Try | Why it might help | Source |
|---|---|---|---|
| C-01 | Three-body field plus crowding term on 58 and 90 electrons, rs 30 | **Done, 2026-12-24** ([log](log/2026-12-23-C-01-Hubbard.md)). 58 electrons: the half-strength patch gives -31877.59 ± 4.10, which is 35.42 ± 6.59 below [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74), and the crowding term adds nothing resolved. 90 electrons: no settled run yet. **Still open:** 90 electrons with a settled walk. At 74 and 114 electrons the projected three-body field gained 72.71 ± 2.94 and 93.61 ± 1.89 µHa/e over the plain base, and later steps added more. [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74) (58 electrons) and [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) (90 electrons) carry neither. A version with no target fitting also exists and gained 43 to 50 µHa/e on three 2D cells. | [exchange/README.md](https://github.com/jjoshua2/open-problems/blob/50b0027434b62b6121b6b26500dbc0188b5ead48/research/heg-periodic-fields/exchange/README.md) at `50b0027`; [spinsector/crowding.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/crowding.md) at `3deb470` |
| C-02 | Refit with the pair, dipole and quadrupole angular block on the small cells without it | **Done, 2026-12-23** ([C-02-MUSE](log/2026-12-23-C-02-MUSE.md), [X-c02-submit-21-20-MUSE](log/2026-12-23-X-c02-submit-21-20-MUSE.md)). 21 electrons, rs 20: 5.37 ± 1.48 µHa/e, now in [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46), which passed two full runs. At rs 40 it gave nothing (0.52 ± 0.68). **Still open:** 26 electrons at rs 10. The joint refit gained 2.01 ± 0.88 (21 electrons, rs 30), 5.22 ± 1.07 (37, rs 30) and 9.54 ± 4.16 (26, rs 20). [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) and [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) (21 electrons, rs 20 and 40) don't have it. At 42 electrons the quadrupole alone gave nothing, so the refit may be doing most of the work. | [qmbl-heg2d-42b30-refit/README.md](https://github.com/jjoshua2/open-problems/blob/6b5e5ce13673d3b9ff8eaa7475fbf159d2411c4b/qmbl-heg2d-42b30-refit/README.md) at `6b5e5ce` |
| C-03 | Flow backflow with extra pairing channels on 26 electrons at rs 20 and 42 electrons at rs 30 | **Done, 2026-12-23** ([log](log/2026-12-23-C-03-MUSE.md)). 26 electrons, rs 20: 2.58 ± 2.73 µHa/e, not resolved. The trapped starts are a sampling trap, and a redraw move every 5 sweeps frees them. **Still open:** 42 electrons at rs 30 was converted but not trained. It lowered the 26-electron rs 30 entry ([#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42)) by a further 10.16 µHa/e, unpaired. [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) and [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) have neither the flow nor the extra channels. One of 8 compressed starts stayed trapped, so test that first. | [qmbl-heg2d-ode-combined/README.md](https://github.com/jjoshua2/open-problems/blob/851419b14217eaee5c73ff9491fcd2403f9fc664/qmbl-heg2d-ode-combined/README.md) at `851419b` |
| C-04 | The capped 16-step state and its ten-term refit against the Coulomb-backflow state, 26 electrons at rs 50 | **Done, 2026-12-23** ([log](log/2026-12-23-C-04-MUSE.md)). The Coulomb state wins by 9.87 ± 3.17 µHa/e, from archived energies. **Still open:** Nothing, unless a refit gains more than 10 on the 16-step line. Both lines improved the same cell and were never compared head to head. [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) carries the Coulomb state. The refit gained 1.399 ± 0.357 µHa/e on the other line. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05`; [rs50/HEG2D-balance/README.md](https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-balance/README.md) at `695663a` |
| C-05 | Moved nodes together with the charge and spin bispectrum, 3D 14 electrons at rs 70 | **Done, 2026-12-23** ([log](log/2026-12-23-Q-01-Hubbard.md)). Answered by Q-01: on top of the moved zeros the bispectrum adds only 0.976 ± 1.326 µHa/e. This is the open half of Q-01. Claim Q-01, not this one. | [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08` |

More overtaken ideas that are not in a current best state are in [OVERTAKEN.md](OVERTAKEN.md).

## More open items from the notes

### Electron gas, 2D

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-01 | **In progress** ([claim](claims/O-01.md)). Run a longer independent test (JAX / leaderboard verifier) of the 114-electron rs 30 square with the R backflow term via rtrial.make_square(114); the 74-electron version is unresolved. The notes suggest this one for Grok. That is a suggestion, not a claim. | Paired gain at 114 is .285 ± .100 on both banks and .337 ± .162 µHa/e on the repeat, but absolute direct energies are higher than the parent's earlier estimate. | [winding/backflow.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/backflow.md) at `98e6197` |
| O-02 | **Done, 2026-12-23** ([log](log/2026-12-23-O-02-MUSE.md)). A pair operator with separate singlet and triplet cusps keeps the total spin exact on a toy system (6 electrons in a trap). **Still open:** A paired test on a real singlet state, 26 electrons at rs 30. Rebuild the pairing (AGP) trial with a spin scalar operator that distinguishes pair singlets from triplets, so both cusp conditions hold while total spin stays exact. | The spin-pure version loses because a common opposite-spin cusp slope penalizes parallel-spin approaches. | [spinsector/README.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/README.md) at `3deb470` |
| O-03 | **Done, 2026-12-23** ([log](log/2026-12-23-O-03-MUSE.md)). Without interactions, the spin peak simply follows the imposed wavevector, so it is no evidence for a phase. **Still open:** The same scan inside the interacting trial, retrained at each wavevector. Vary the imposed spin wavevector independently of system size, with matched nodes and cusp flexibility, and repeat at more twists and at fixed physical wavevector. | Existing long-wave spin peak is built into the trial, so it is no evidence for an intermediate phase. | [spinsector/README.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/README.md) at `3deb470` |
| O-04 | **Done, 2026-12-23** ([log](log/2026-12-23-O-04-Hubbard.md)): mixed. The projected stripe is below the PM fluid beyond errors at rs 30-33 at 64e and 128e, with the gap growing with rs; the fluid low-q spin-mode curvature is positive at 64e but consistent with zero at 128e; 128e connected bond decay not finished. Independently optimize symmetry-breaking nodal states and the symmetric fluid in the same cells and twists, measure the energy cost of constraining individual low spin modes, and measure spatial decay of connected disjoint bonds at multiple sizes. | Neither the amplified variance nor the twist prediction establishes or excludes an intermediate phase at rs 30-33. | [lowq/phase.md](https://github.com/jjoshua2/open-problems/blob/2127fc47c2ac12364029b897c9097205f9796fbd/research/heg-periodic-fields/lowq/phase.md) at `2127fc4` |
| O-05 | Test connected orientational spin correlations at large separation and compare matched, momentum-projected competing states, with the covariance control frozen in advance. | An order parameter already encoded at low wavevectors is not excluded. | [spinfit/response.md](https://github.com/jjoshua2/open-problems/blob/8e9610cbbe71db6d18534994db8f1c0453f7d19d/research/heg-periodic-fields/spinfit/response.md) at `8e9610c` |
| O-06 | Test spontaneous spin nematicity with the low-bias 120-electron twist-10 cell plus several sizes, using connected long-distance tensor correlation and finite-field response as h goes to 0, with matched energy optimization and twists. | Existing mean signal is explained by amplified exchange anisotropy but spontaneous order is not ruled out. | [joint/README.md](https://github.com/jjoshua2/open-problems/blob/8da0544aecf5900afa72a27c9243cad411544796/research/heg-periodic-fields/joint/README.md) at `8da0544` |
| O-07 | **Done, 2026-12-23** ([log](log/2026-12-23-O-07-Hubbard.md)): failed. The equal-budget elliptic nematic is 9-21 uHa/e above the PM fluid at 64e rs 30-33, and at 128e rs 32 it is within errors of PM (+1.61 ± 2.19 twist-averaged) but 18-24 above the projected stripe; its long-distance both-ends spin-axis correlation is within errors of zero at 64e rs 31-33 and at 128e, and its 128e local contrast matches the fluid. Still open: other deformations or a free axis, and 128e nematic at rs 30, 31, 33. Repeat the local-contrast and connected spin-axis diagnostics with equal energy budgets on several commensurate sizes and twists, including a state explicitly allowed to sustain orientational order without a lattice. | Single cell and short distances cannot establish a distinct phase near rs 31-34. | [response/README.md](https://github.com/jjoshua2/open-problems/blob/9c27f19f982d718b5bcf5457f13f32d4a2c706b2/research/heg-periodic-fields/response/README.md) at `9c27f19` |
| O-08 | **Done** ([claim](claims/O-08.md), [log](log/2026-12-23-O-08-Hubbard.md)): direct multi-start sampling gives -19826.49 +- 1.44 uHa/e, which agrees with the balance bridge and PR #15 within errors. The verifier runs overlap with [Q-04-26b50](claims/Q-04-26b50.md): see [claims/](claims/README.md#overlapping-claims). Sample the 26-electron rs 50 Coulomb 8 state directly from independent starts that cover the slow structural modes (including compressed starts), then score it independently, before changing its parameters again. Since then, PR [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) scored this state in one short verifier run (-19825.06 ± 1.43 µHa/e), which failed its convergence check. | It is the leading candidate but all its energies come from reweighted bridges, and its compression test covered only four probes per start. | [rs50/HEG2D-balance/README.md](https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-balance/README.md) at `695663a` |
| O-09 | **Done, 2026-12-23** ([log](log/2026-12-23-O-09-Hubbard.md)). Hold size, density, nodes and sampler fixed and vary one structural feature of the starting state at a time (Jastrow strength partly done; long-wave charge and spin coefficients next), recording the motion/amplitude slope. | The best outer coefficients depend on correlations already in the base, and density and architecture have been confounded. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-10 | **Done, 2026-12-23** ([log](log/2026-12-23-O-10-MUSE.md)). One width fixed in advance, 0.25 rs, saves 0.302 ± 0.045 and 0.202 ± 0.084 µHa/e on the two families (21 electrons, rs 40). **Still open:** A law for the width against rs, at rs 15 and 30. Test the output radial (short-range) correction with one preselected width as a fraction of rs on both outer families at fixed density with a fresh seed. | Width, density and outer family changed together, and the wrong width loses up to hundreds of µHa/e. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-11 | **Done, 2026-12-23** ([log](log/2026-12-23-O-11-MUSE.md)). The slope is repaired, but no pair came close enough in 1,600 configurations to change the energy. **Still open:** Contact-biased sampling, or 3D at rs 6 and below. Measure the energy of the local determinant cusp patch with contact-biased sampling and independent physical-state chains at small N. | The patch fixes contact slopes to about 1e-6 but can move nodes and has no energy yet. | [rs50/HEG2D-tangent/README.md](https://github.com/jjoshua2/open-problems/blob/30daf3f776a3bc3278b8ec46c06fbe63700ed53d/research/heg2d-rs50/neural/HEG2D-tangent/README.md) at `30daf3f` |
| O-12 | Find an anchor state for density transfer that does not depend on per-size fitted checkpoints, and a scalable determinant/map calculation. | The density transfer works within a size only; every N still needs its own rs 10 and 20 fits. | [rs50/HEG2D-tangent/README.md](https://github.com/jjoshua2/open-problems/blob/30daf3f776a3bc3278b8ec46c06fbe63700ed53d/research/heg2d-rs50/neural/HEG2D-tangent/README.md) at `30daf3f` |
| O-13 | **Done, 2026-12-23** ([log](log/2026-12-23-O-13-MUSE.md)). The 4/3 power is rejected at 42 electrons, rs 1. Neither formula fits well at rs 8. **Still open:** A direct run at 42 electrons, rs 2 decides. Test the 4/3 power against the crossover formula for the motion/amplitude interaction on more cells at very high density (only 42 electrons at rs 1 tested). | The two formulas agree at rs 23-35 and separate only at extreme density. | [rs50/HEG2D-mixed/README.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/README.md) at `f97efaf` |
| O-14 | **Done, 2026-12-23** ([log](log/2026-12-23-O-14-MUSE.md)). In a model, both rules transfer if the width is fixed in rs and the strength scales as sqrt(rs). **Still open:** 74 electrons at rs 30, with strength 0.864 predicted. Check whether two 26-electron structural rules, the Gaussian kernel width of about 1.44 rs and the structure-factor amplitude rule, hold at other sizes, densities and reference states. | Source says both were found on one cell and their transfer is untested. | [rs50/HEG2D-multiscale/README.md](https://github.com/jjoshua2/open-problems/blob/658aa15223fb01dd07c53146836dfaa3c481ba8a/research/heg2d-rs50/neural/HEG2D-multiscale/README.md) at `658aa15` |
| O-15 | **Done, 2026-12-23** ([log](log/2026-12-23-O-15-MUSE.md)). No clean split exists. In a toy case the tenth of configurations nearest the zeros carries 0.37 to 0.42 of the slope. **Still open:** Fixed-node runs, as in [this one](log/2026-12-23-X-fixed-node-26-rs30-CLAUDE.md). Separate how much of the backflow gains comes from moving the nodes versus changing the amplitude. | The notes repeatedly say whole-wavefunction maps change both, and no experiment isolates the nodal part. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-16 | **Done, 2026-12-23** ([log](log/2026-12-23-O-16-MUSE.md)). A logistic law in ln rs fits the archived weights to .030 rms. **Still open:** A paired scan at rs 15 and 25. Test a single interpolation between the P+Q and spectral outer amplitudes whose weight depends on density and spin, on an unseen density. | Best weights fitted afterwards were about .055 and .352 at rs 10, .391 and 1 at rs 20, and 1 at rs 30; none is validated. | [rs50/HEG2D-hierarchy/RESPONSE.md](https://github.com/jjoshua2/open-problems/blob/af21281797e0bc218d909b59144500d8d3805584/research/heg2d-rs50/neural/HEG2D-hierarchy/RESPONSE.md) at `af21281` |
| O-17 | Train the neural amplitude and backflow end to end through the outer 16-step coordinate map, instead of training the native state and composing afterwards. | Native training followed by the map gave no gain (−.035 ± .363 and −.248 ± .389 µHa/e); the source calls end-to-end training "a distinct open experiment". | [rs50/HEG2D-size/FIRST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/FIRST.md) at `d656b05` |
| O-18 | **Done, 2026-12-23** ([log](log/2026-12-23-O-18-MUSE.md)). The archive can't decide it: the difference is 0.339 with standard error 0.672. **Still open:** A direct paired run with about 8 times the samples. Run a dedicated comparison of the shrunk 91-weight refit against the ten-term refit on the 26-electron rs 50 state. | It gave 1.738 ± .569 vs 1.399 ± .357 µHa/e but the difference is unresolved. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05` |
| O-19 | **In progress** ([claim](claims/O-19.md)). A frozen neural-readout correction trained directly on the mapped 16-step objective (predicted +.444 µHa/e over the ten-term refit at rs 50 and 42) was locked but no result is in these notes. | It moves the neural output and its compensating physics terms jointly at fixed nodes, directly on the mapped objective, which composing native training did not do. | [rs50/HEG2D-size/length/step.md](https://github.com/jjoshua2/open-problems/blob/6a51bc12451eb68eac11b647ae92d0a21e253358/research/heg2d-rs50/neural/HEG2D-size/length/step.md) at `6a51bc1` |
| O-20 | Locked 120-update training test: does the plasma-start disadvantage vanish, and does the edge (first omitted shell) initializer match the fitted prior? Results are not in these notes; a later README only says the early initialization benefit disappeared at 120 updates. | Decides whether physics-based initializers matter beyond short budgets. | [rs50/HEG2D-size/length/lock.md](https://github.com/jjoshua2/open-problems/blob/f30947398f496d5f4cc42f34bcbfb28e0a75bd48/research/heg2d-rs50/neural/HEG2D-size/length/lock.md) at `f309473` |
| O-21 | **Done, 2026-12-23** ([log](log/2026-12-23-O-21-MUSE.md)). No gain on the matched source: 0.36 ± 0.87 against 5.92 ± 1.59 on the converted one. The effect came from the spin conversion. Repeat the Gaussian wavelength profile with a spin-matched polarized source at 45/22 and 37/10. | Would separate the effect of spin conversion from polarization itself, since only polarized (converted) targets showed resolved gains. | [rs50/HEG2D-size/WAVES.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/WAVES.md) at `35199bc` |
| O-22 | **Done, 2026-12-23** ([log](log/2026-12-23-O-22-MUSE.md)). The model fixes the wrong sign of A at 45 electrons, but misses M at rs 10. **Still open:** Its locked predictions at rs 15 and 30. Build a spin-resolved conditional pair response (constrained by known 2D spin-resolved pair distributions) to predict the individual motion and amplitude costs. | The screened oscillator misprices absolute M and A (wrong sign of A at 45 e), and similar I at equal density hides a large spin dependence. | [rs50/HEG2D-size/WAVES.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/WAVES.md) at `35199bc` |
| O-23 | Add a second response direction for the net residual of charge-shell changes and freeze its sign at a fresh density before computing it. | The one-scalar rule leaves a measurable residual (5.54 ± 1.66 µHa/e at rs 14) that dominates the net saving. | [rs50/HEG2D-size/SHELL.md](https://github.com/jjoshua2/open-problems/blob/c3c097ebac4b05ff573e5d50315702e5dc88683f/research/heg2d-rs50/neural/HEG2D-size/SHELL.md) at `c3c097e` |
| O-24 | **Done, 2026-12-23** ([log](log/2026-12-23-O-24-MUSE.md)). The curvature is small within one route. Jumps at 45 electrons point to a change of route. **Still open:** 45 electrons at rs 22, 30 and 35 along one route. Measure the curvature of the ratios M/I and A/I with density, especially on a different shell. Later first-order transport tests (25+1 e at rs 14, 45 e at rs 35) passed but did not measure curvature. | The source calls it the high-value next test; first-order extrapolation of the ratios has no bound on curvature. | [rs50/HEG2D-size/README.md](https://github.com/jjoshua2/open-problems/blob/d69283b6c5a76473c5b1f3624e344c3e20dc2c95/research/heg2d-rs50/neural/HEG2D-size/README.md) at `d69283b` |
| O-25 | **Done, 2026-12-23** ([log](log/2026-12-23-O-25-MUSE.md)). Counting only: a fixed cutoff of 2.0 needs 18 shells at 114 electrons and 36 at 256. **Still open:** 36 against 8 shells at 256 electrons, rs 10. Handle the growing band of unresolved wave numbers above eight charge shells as N increases, and the finite orbital-grid limits of the inherited builder. | With eight modes fixed, extensivity and cost at large N remain open for the size-transfer route. | [rs50/HEG2D-size/METHODS.md](https://github.com/jjoshua2/open-problems/blob/41fa5290dcdb0431aeb3f11d269cee760716dabd/research/heg2d-rs50/neural/HEG2D-size/METHODS.md) at `41fa529` |
| O-26 | A direct study of the open-shell polarized 16-electron triangular cell needs a separately justified nodal prescription. | None of the cells tested here is the 16-electron leaderboard target; filling an even number at Gamma needs a different orbital treatment. | [rs50/HEG2D-size/CELL.md](https://github.com/jjoshua2/open-problems/blob/428d3fd08395667674fe306eb2c0dfc6d72b9ad3/research/heg2d-rs50/neural/HEG2D-size/CELL.md) at `428d3fd` |
| O-27 | Replicate the 29-electron rs 8 run, especially the local density slope. | The equal-variance width got I right but missed the local exponent (1.271 vs 1.142 ± .096), with a split discrepancy of 2.920 SE near the cutoff. | [rs50/HEG2D-size/WIDTH.md](https://github.com/jjoshua2/open-problems/blob/97a44ccf25c5725011c29a3cac84f91af182ac4e/research/heg2d-rs50/neural/HEG2D-size/WIDTH.md) at `97a44cc` |
| O-28 | **Done, 2026-12-23** ([log](log/2026-12-23-O-28-MUSE.md)). The ideal gas can't explain the saturation: every ideal shape has the wrong curvature. No new samples of 29+21. **Still open:** Repeat the 50-electron points until the error of A is 1 µHa/e or less. Derive g0(N) and beta(N) in the saturating spin response from the ideal structure factor/exchange, and re-run 29+21 with more samples. | The fit is size dependent (N=26 behaves differently) and the 29+21 test had SE ~4.9 µHa/e, too large to exclude alternatives. | [research-original/spin-g-saturating/results.md](https://github.com/jjoshua2/open-problems/blob/ec927875c85cb3be8b67426080a1327511f0ee8c/research-original/spin-g-saturating/results.md) at `ec92787` |
| O-29 | **Done, 2026-12-23** ([log](log/2026-12-23-O-29-MUSE.md)). The erf form cuts the long tail by 29% in 2D and 40% in 3D. The exponential form is worse than the polynomial. **Still open:** Put erf into a real state and refit the shells. Test Jastrow cusp forms that saturate at short range (erf-softened or exponential) instead of the polynomial (r-Lc)^3 cutoff. | The polynomial form creates a cell-wide clumping attraction the other terms must cancel, worst at low density and in large cells. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |
| O-30 | **Done, 2026-12-23** ([log](log/2026-12-23-O-30-MUSE.md)). There is no factor of 0.5 on synthetic fields: the ratio runs from 1.22 to 3.32. **Still open:** Only on the learned field itself. Perturb the endpoint positions in the kernel reconstruction and measure the endpoint-response field; check whether it is about 0.5x the explicit displacement term. | Would explain why the projected-score time (28.37) exceeds the amplitude time (18.97) and decide whether any backflow residual is non-kernel physics. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |
| O-31 | **Done, 2026-12-23** ([log](log/2026-12-23-O-31-MUSE.md)). The first spin term cancels in I, so the model drifts by only 0.34%. **Still open:** A spin-dependent motion family should break it. Derive why the interaction cost I barely changes with polarization (51.7-55.6 uHa/e at rs 22), using the existing RPA / ideal-shell machinery. | Would make the motion/amplitude spin redistribution coefficients predictive instead of empirical. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |

### Electron gas, 3D

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-32 | **Done, 2026-12-23** ([log](log/2026-12-23-O-32-MUSE.md)). No gain: -0.128 ± 0.102 µHa/e with 18 shells. Retest the spin Fourier block on the optimized undamped 54/90 state. | It sometimes helped by about .1 µHa/e on the damped candidate but increments elsewhere were unresolved. | [spinfit/README.md](https://github.com/jjoshua2/open-problems/blob/6dd3a11720ee2e14cfc4b966095c0a5208393b1c/research/heg-periodic-fields/spinfit/README.md) at `6dd3a11` |
| O-33 | **Done, 2026-12-23** ([log](log/2026-12-23-O-33-Hubbard.md)). The floor is -8531.77 ± 0.08 µHa/e for these zeros, so about 10 is left above it. **Still open:** The 23-parameter zeros, and a run at time step 15. Repeat the 14/90 fixed-node diffusion pilot varying both walker population and projection length at fixed physical time step. | The pilot suggests about 12 uHa/e of remaining headroom but cannot set a precise floor. | [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08` |
| O-34 | **Done, 2026-12-23** ([log](log/2026-12-23-O-34-MUSE.md)). 2/7 is only weakly determined: 0.11 to 0.41 do almost as well at rs 90. Compare the neutral Gaussian spectral kernel with a version whose curvature is free, to isolate the value of the derived 2/7 coefficient. | The spectral term gained up to 44.00 ± .58 at 14/90, but the specific coefficient is untested. | [README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/README.md) at `98e6197` |
| O-35 | **Done for rs 50, 2026-12-23** ([log](log/2026-12-23-O-35-MUSE.md)). Entered as [#223](https://github.com/quantum-many-body-leaderboard/open-problems/pull/223) at -14624.72 ± 2.46 µHa/e, which is not below the listed -14626.31 ± 0.06. **Still open:** A better rs 50 state with moved zeros. OleSpjeldnas opened rs 1 and 2 ([#204](https://github.com/quantum-many-body-leaderboard/open-problems/pull/204), [#205](https://github.com/quantum-many-body-leaderboard/open-problems/pull/205)). The other densities are in the claims X-dress-3d-14-… or free. No user entry yet at sc 14 e rs 0.5, 1, 2, 5, 10, 15, 20, 50, 100 (audit of 2026-12-19); rs 50 sits inside the demonstrated rs 30-90 correction interval. | Called especially conspicuous in the audit; check live PRs first. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354` |

### Electron gas, both dimensions

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-36 | **Done, 2026-12-23** ([log](log/2026-12-23-O-36-MUSE.md)). A gate averaged over blocks no longer couples distant regions, on synthetic data. No energy. **Still open:** A paired energy on 74 electrons at rs 30 or 54 at rs 90. F-117 warns that a gate per electron lost energy. Replace or test the global asinh gate on the final multiplier: it couples distant regions and is not size consistent, and all current square and cube states use it. | Listed as an open limitation in several rounds (competition, spinsector, joint, exchange). | [competition/README.md](https://github.com/jjoshua2/open-problems/blob/34771399efa5d42863ff942cb026c8994784c9b8/research/heg-periodic-fields/competition/README.md) at `3477139` |
| O-37 | Estimate short spin-exchange couplings between pinned crystals with explicit intermediate (bridging) distributions before trying global pattern superpositions. | Direct two-state overlap fails: zero near-equality samples for four-site and row changes. | [exchange/README.md](https://github.com/jjoshua2/open-problems/blob/50b0027434b62b6121b6b26500dbc0188b5ead48/research/heg-periodic-fields/exchange/README.md) at `50b0027` |
| O-38 | Repeat the matched crystal-versus-fluid comparison with multiple twists and increasing matched cells, measuring energy competition, orientation relative to the twist, connected correlations versus distance, and charge and spin structure factors on the same samples. | The comparison is one size per dimension and cannot give a phase boundary, and near ties are unresolved. Later folders (competition/, lowq/, spinsector/, winding/) add 128-electron cells and extra twists, so check them before starting. | [lattice/README.md](https://github.com/jjoshua2/open-problems/blob/22b51924d717668232bed6f453ed692295ee9576/research/heg-periodic-fields/lattice/README.md) at `22b5192` |

### Hubbard

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-39 | **Done, 2026-12-23** ([O-39-MUSE](log/2026-12-23-O-39-MUSE.md), [N-05-MUSE](log/2026-12-23-N-05-MUSE.md)). One step closes 70% to 86% of the gap on tiny clusters. On 6x32 the scoring cost stops it (N-05). **Still open:** A GPU kernel for the local energy. Build an efficient own Lanczos-step host state around AGP/Slater-Jastrow amplitudes and test training cost on a Hubbard row no competitor holds (42 frozen-v1 Hubbard rows were open on 2026-12-19). | Called the most CPU-credible lattice method; so far only correctness on tiny clusters is shown. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354` |

### J1-J2

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-40 | Continue the public 12x12 J2=0.45 circular ResNet/attention or compact CNN checkpoint to neighbouring J2 values. | 60 of 66 live frozen J1J2 rows were open; training cost is the bottleneck and measurement is CPU-feasible for compact CNNs. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354` |

### Holstein

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-41 | Add bosonic/Holstein support to the verifier so the converged ED energies can be submitted. | User already holds many upper bounds below the listed values; upstream-dependent. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354` |

### Impurity

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-42 | Compare entropy profiles of converged states in each bath ordering (vdesc with 60 sweeps), or study fork topology. | Separates representation cost from sweep dynamics; forkTPS matched the accuracy at bond dimension 310 versus about 1200 for the chain. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |

### Hydrogen chains

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-43 | **In progress** ([claim](claims/O-43.md)). Build a Cholesky-factorised hydrogen-chain MPO for DMRG with exact MPS contraction or a host-state amplitude evaluator, then upgrade chain22 and attack the chain70/102 no-bar rows. | RHF rows are weak footholds; the verifier refuses mps files for Hchain. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354` |

### Methods

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-44 | **Done, 2026-12-23** ([log](log/2026-12-23-O-44-MUSE.md)). On synthetic textures with 12 electrons it captures 83.5% of the exact gain. **Still open:** Train with it on a real state, confirm with the full projection. Use the one-axis surrogate as a training objective for spin motion, then confirm with full spin projection; it has not been used in any energy comparison yet. | 129 angular points vs 2,145 at N=128. | [winding/pairing.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/pairing.md) at `98e6197` |
| O-45 | **Done, 2026-12-23** ([log](log/2026-12-23-O-45-MUSE.md)). On synthetic modes it wins early and collapses late. A blend avoids the collapse. **Still open:** The blend on the 24 stored updates of E-150. Constrain individual unresolved coupled orbital-amplitude modes directly, instead of global shrinkage plus a trust cap, while leaving well-resolved early steps free. | Shrinkage won only 14 of 24 and cap-first lost about 1.16 on early steps; alternating stays default. | [spectra/README.md](https://github.com/jjoshua2/open-problems/blob/ff4485b2ece83255b1afb9b1392799c0cd8301c5/research/heg-periodic-fields/spectra/README.md) at `ff4485b` |
| O-46 | **Done, 2026-12-23** ([log](log/2026-12-23-O-46-MUSE.md)). The noise per particle is constant, so the total grows with size. One probe breaks even with the dense determinant near 100 to 200 electrons. **Still open:** Real configurations with 100 or more electrons. Measure the fourth-power sum of residual eigenvalue shifts per particle, solver iteration counts and end-to-end timing of the block + probe flow determinant at larger N. | End-to-end timing, iteration counts, overlap and accumulated residual variance at larger N are stated as open; a small variance up to N=50 does not prove a uniform bound. | [rs50/HEG2D-size/VOLUME.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/VOLUME.md) at `35199bc` |
| O-47 | **Done, 2026-12-24** ([log](log/2026-12-24-O-47-Hubbard.md)): corrected direct-sampling increments +0.123 ± 0.044 uHa/e over the ten-term refit and +0.121 ± 0.050 over the 91-weight refit (all-electron family, mixed, no uniform-vs-compressed start split); single and mala18 agree in sign but are within ~1 SE of zero; consistent with the archived longer-warmup check (-0.03 ± 0.12) within ~1.2 SE. Earlier +0.60 values were invalid (scores evaluated at flow(p)). Kinetic balance not decisive (~100 uHa/e uncertainty). Still open: longer mala18 run for mixing, more kinetic-balance configs. | The extra-term gain (.224 ± .087 µHa/e) vanished in independent confirmation and depended on start group. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05` |

## Our own suggestions

Not from the repository's notes.

| ID | Suggestion | Reason |
|---|---|---|
| N-01 | Use the published 54-electron cells as a yardstick | **Done, 2026-12-23** ([log](log/2026-12-23-N-01-MUSE.md)). rs 100: -7682.49 ± 0.40, which is 9.54 ± 0.40 above the published value. rs 50: 259.8 ± 2.1 above. **Still open:** A refit at rs 100. A fluid state at rs 50. The research states for 54 electrons live in the same cubic cell as the leaderboard's `sc_54`, which lists published neural-network values at rs 50 (-14501.5 ± 0.1 µHa/e) and rs 100 (-7692.03 ± 0.05). The last research value at rs 100 is -7669.39 ± 0.53, before later steps that lowered rs 90 by about 10 µHa/e. Running the latest state at rs 50 and 100 would show how far these states are from the best published ones. Check that the twist and cell match first. |
| N-02 | Check the entries whose margin is thin | **Done, 2026-12-23** ([log](log/2026-12-23-N-02-MUSE.md)). The margins are 2.58, 2.91 and 2.64 standard errors. [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) has been refitted since and is far below now. The larger risk is bias from few effective samples. **Still open:** Direct sampling of [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) and [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96) (full checks claimed under Q-04). Of the 69 entries with a listed value to beat and an error bar, only three have a margin under 3 standard errors: 113 electrons at rs 5 and 10 ([#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96), [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63)) and 42 electrons at rs 10 ([#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93)). All three rest on our own sampling, with no verifier run, so they look the likeliest to miss when upstream measures them. |
| N-03 | Pin every entry to a commit | 17 open entries name a branch, not a commit, as the place to fetch their code. One accidental push to such a branch changes the entry. Naming the commit fixes that, but it means editing open pull requests, so it is M's call. |
| N-04 | Sum the Hubbard stripe over its two spin orders, then refit linearly | **Done 2026-12-23** ([log](log/2026-12-23-N-04-CLAUDE.md)). The sum gives nothing, the refit gives all of #118's gain, and our 6x16 state with a refit of this kind reached -0.759349(26), entered as [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225). Open: the same refit on 6x32 and longer cells, about 0.0023 per site in a first test. |
| N-05 | Leave the Lanczos step on 8x48 until the kernel is faster | **Done, 2026-12-23** ([log](log/2026-12-23-N-05-MUSE.md)). Reweighted gain of 0.0004 to 0.0017 on 6x32, but one verifier run would take about 10 hours or more, against a limit of 4. So 6x32 doesn't fit either. **Still open:** A GPU kernel for the local energy. It gained 0.0008 on 6x48 in [#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28). On 8x48 we estimate about 5.5 hours of scoring, and the limit is 4. It fits smaller cells such as 6x32. This is the 8x48 answer to O-39. |
| N-06 | Try a determinant state with Lanczos steps on the 4x16 Hubbard cylinders at U = 2 | **In progress** ([claim](claims/N-06.md)). Small enough for a CPU. The listed DMRG values have variances of 0.12 to 0.31, so there may be a little room. A long shot: we have no published comparison there. |
| N-07 | Try the rule value p = 3.5 on 114 electrons at rs 50 | **Done, 2026-12-23** ([N-07-CLAUDE](log/2026-12-23-N-07-CLAUDE.md), [X-refit-crowding-CLAUDE](log/2026-12-23-X-refit-crowding-CLAUDE.md)). A refit of the whole state matters far more than p. rs 5: 861 ± 26 lower, in [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97). rs 50: the new state in [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) hides weight in crowded clusters, so **its -19771.15 is not a valid energy**. **Still open:** The capped refit at rs 50 is running. The same refit on other carried-over cells: see the X-refit claims. The layer in [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) uses p = 1.5 at rs 50. The rule we use on our other cells, p = 1 + rs/20, gives 3.5, and 18 of 20 packaged layer states follow it. The 1.5 looks left over from the rs 10 version. The entry is valid, and the energy may simply be better with 3.5. Also p = 1.25 instead of 1.5 on [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) (114 electrons, rs 5). A paired comparison on saved samples decides both. Details: [the layer](library/formulas/packaged-motion-amplitude-layers.md). |
| N-08 | Remove the like-spin contact slope from backflow in 3D | **Done, 2026-12-23** ([N-08-MUSE](log/2026-12-23-N-08-MUSE.md), [Q-14-CLAUDE](log/2026-12-23-Q-14-CLAUDE.md)). One linear condition removes the slope exactly and costs nothing at 114 electrons, rs 5 and 10. **Still open:** Use the condition in 3D from the start. Not tried at 66 electrons. Backflow adds a wrong contact slope for like spins. In 2D it is small and worth almost nothing (F-068). In 3D at rs 6 and below it is larger than the correct slope in 13 of 16 cells of the base state, and our 3D entries start from those parameters. Constrain the first two backflow coefficients so that the slope is zero, then compare in pairs at sc_66, rs 1 and 5. Details: [cusp page](library/formulas/pair-cusp-with-backflow.md). |
| N-09 | Beat the published value for 58 electrons at rs 5 | **In progress** ([claim](claims/N-09.md)). Drummond and Needs (2009) print -149511.1 ± 0.5 µHa/e for a variational state on this cell, with backflow and a three-electron term. The leaderboard doesn't list it. Our [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) is at -149059 ± 41, so it beats the listed value but not the published one. The same kind of state should reach it once optimized for longer. Details: [paper page](library/papers/drummond-2009-fermi-fluid.md). |
| N-10 | First test of an idea from the electron gas on a lattice | **Done, 2026-12-23** ([log](log/2026-12-23-N-10-CLAUDE.md)). The direct copy gives nothing. Neighbour counts around a weighted centre do: 0.00048 per site on 6x48 with plain backflow. Our most productive amplitude term is the [projected three-electron field](library/ideas/projected-three-electron-field.md). The lattice version squares a direction-weighted sum of nearby holes or doublons, and removes what the pair Jastrow already does. Try it on a small Hubbard or t-J cell with an exact energy first, where one sample shows whether it adds anything. `python3 library/lib.py find --to Hubbard` lists the other candidates. Our inference, not tested. |
| N-11 | Add three-site counts to the finished Hubbard states, as the last step | **Done, 2026-12-23** ([N-11-CLAUDE](log/2026-12-23-N-11-CLAUDE.md), [N-11-MUSE](log/2026-12-23-N-11-MUSE.md)). No gain on propagator states, from two agents independently. **Still open:** Only on plain backflow or Slater-Jastrow states. They lowered a 6x48 backflow state by 0.00048 ± 0.00002 per site ([log](log/2026-12-23-N-10-CLAUDE.md)), need no determinant work, and the same coefficients worked at another filling. Measure them on top of the [Q-11](log/2026-12-23-Q-11-CLAUDE.md) propagator state first. Our estimate: less than 0.0005 there. |

## Items from the notes left out, and why

| Item | Reason |
|---|---|
| Build a spin-pure (singlet) localized state that releases the opposite-spin spatial zeros inherited from the polarized parent, screen its spin motion with the one-axis surrogate, and evaluate with full projection. | Now Q-06. |
| Repeat the absolute energies of the Gaussian-crowding squares (74/30 -31906.55 ± 2.01, 114/30 -31896.70 ± 1.47) and the 54/90 cube state (-8467.40 ± .80) on longer independent runs before treating them as records. | Now Q-03 (74 electrons). The 114-electron state is in PR [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141). |
| Measure the one-parameter spin correction on the complete shadow models of PR [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) (74/30) and PR [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) (114/30), testing separately the inner-coordinate version and the physical-space version. Start with [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141), which has one recovery layer. | Out of date: PRs [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) and [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) no longer carry the shadow states it refers to. |
| Run independent direct sampling and the official verifier on the 14/30 cubic states against PR 52 (triangle state tri-14_30-2, then tcs14_30 and star14_30 that extend it). | Now Q-02. |
| Test the 74/10 candidate with an independent sampler that oversamples small determinants. | Now part of Q-05. |
| Run independent long sampling of the 113/10 and 114/10 square states with both single-electron and all-electron moves, tracking the gradient tail and kinetic identities through warmup. | Now Q-05. |
| Repeat energy measurements of the repaired (capped) wavefunctions from both spread and compressed starts and get verifier scores; also compare capping against simply zeroing the term for the larger cells. | Now part of Q-04. |
| Validate the 74-electron rs 30 extended SJB state independently; it is the only one of seven apparent wins that passed the finite compression screen. | Overtaken: later 74-electron rs 30 states are lower. |
| Implement the redesigned compression screen: ensemble-mean B(c) referenced to the free gas (and exact compressibility), a scaling gate over c and cell size, and a separate two-body cusp check. Only the specification exists. | Now Q-09. |
| Resolve the kinetic-identity discrepancy reported for the large cells (physics.md says 74 electrons, STATUS.md says 113/114 electrons). | Now Q-05. |
| Run full two-seed verification/direct sampling of the pending HEG states; at the audit 30 of 39 pending rows were one-seed light estimates with failed R-hat and 6 were reweighted estimates only. | Now Q-04. |
| Derive the size-dependent spin-response coefficients g0(N) and beta(N) from ideal-shell structure factors and exchange-hole scaling. | Same as the spin-response item from the size tests. |
| Run DMRG on the remaining Impurity rows (TB-DMFT-SOC_19 and the 119- and 309-bath-size rows); estimated chi400-800 class runs of a few days at ~930 sites. | Now Q-07. |
| Write a rank-1-update determinant kernel for the 8x48 row and re-measure sign-bearing states (Slater-Gutzwiller, stripe) at full budget. | Now Q-08. |
