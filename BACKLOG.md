# Backlog

Open work, checked on 2026-12-23. 13 items to start with, 47 more from the notes, 5 candidates to combine, and 10 suggestions of our own. Q-10 to Q-13 and N-04 to N-06 came later the same day, from a check of published papers and other teams' entries: [HUBBARD.md](HUBBARD.md). N-07 to N-10 came from building the [library](library/README.md). Q-14 to Q-19 are rows we haven't tried, below the current work: [UNTRIED.md](UNTRIED.md).

**Nobody has claimed anything yet.** No note in the repository assigns an open item to an agent. Before you start, look in [claims/](claims/) and claim the item there. The steps are in [README.md](README.md).

This page doesn't show who holds what, so that it can't go out of date. The `claims/` folder does.

## Start here

Q-01 to Q-09 are taken from the repository's own notes, and Q-10 to Q-13 from published papers and other teams' entries. All were chosen for value against effort. The choice and order are ours.

### Q-01: Put the moved-node states into the 3D 14-electron entries

For rs 80, `nodes/params-14_80.npz` measured **14.32 ± 0.73 µHa/e lower** than the exact weights [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) still carries. For rs 70, `nodes/params-14_70.npz` was 15.53 ± 0.93 lower than the weights [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) had then; that PR has since gained 1.742 ± 0.298 from a different change, so the two may partly add up.

**Next step:** Compare each file with the current PR weights on fresh samples, then run the verifier. The cells are small. At rs 80 the comparison leaned on few samples (effective weight 36%), so repeat it before relying on the size of the gain.

Source: [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08`

### Q-02: Sample the improved 3D 14-electron rs 30 states directly

Three stacked steps on top of [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) gained 2.83 ± 0.67 to 4.10 ± 0.90 µHa/e, but only by reweighting. None was sampled directly or scored.

**Next step:** Start from `shells/star14_30.npz`, the last of the three, and compare it with the PR weights.

Source: [shells/README.md](https://github.com/jjoshua2/open-problems/blob/c259ec00bad4c6f7b687809b44aa1d5246dcbe4d/research/heg-periodic-fields/shells/README.md) at `c259ec0`; [order/README.md](https://github.com/jjoshua2/open-problems/blob/15edb4231a046e44694839851019bbd392855891/research/heg-periodic-fields/order/README.md) at `15edb42`

### Q-03: Confirm the 74-electron rs 30 crowding state on a longer run

It gives -31906.55 ± 2.01 µHa/e against -31904.19 ± 1.64 for the state in [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95). [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) already carries the 114-electron version. The notes flag a kinetic check at 74 electrons (+34.03 ± 13.90).

**Next step:** A longer independent run, then a paired comparison with the PR weights.

Source: [spinsector/crowding.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/crowding.md) at `3deb470`

### Q-04: Turn short runs into full verifier runs, smallest cells first

78 of the 93 open entries have either one short verifier run that failed its convergence check, or no verifier run at all. The 21-electron rs 75 state ([#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16)) passed two full runs on December 19, which shows the route works.

**Next step:** Two seeds at the full 65,536-sample budget. Take one cell per claim. The capped 37, 42, 58 and 74-electron states are the ones the notes single out.

Source: [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354`

### Q-05: Settle the kinetic-energy mismatch in the large rs 10 cells

Two estimators of the same kinetic energy disagree by 528 ± 62 µHa/e at 113 electrons and 311 ± 46 at 114, so the notes call those energies provisional. [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) and [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) are open entries on these two cells. They use different states, which the notes haven't cleared either. 74 electrons at rs 10 (cell of [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55)) shows +154.52 ± 41.65.

**Next step:** Long independent sampling with both single-electron and all-electron moves. Until it is settled, the notes advise against scaling up large-cell transfer.

Source: [wave/README.md](https://github.com/jjoshua2/open-problems/blob/fee9d9e490f6e39057c3c4a248bd231881978ebf/research/heg-periodic-fields/wave/README.md) at `fee9d9e`; [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08`

### Q-06: Let the opposite-spin zeros of the 2D crystal move

The spin-singlet crystal still inherits its zeros from the polarized parent, and the newest notes name that as the limiting issue. It costs 3.115 µHa/e at 128 electrons.

**Next step:** Research only: these triangular cells are not on the leaderboard.

Source: [winding/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/README.md) at `98e6197`

### Q-07: Run DMRG on the next Impurity cells

TB-DMFT 9 and 19 and the spin-orbit 9-site cell have entries. The spin-orbit 19-site cell and the 119 and 309-site cells have none from this account. The margins so far are tiny (4.3e-10 and 1.5e-9), because the listed values are nearly exact.

**Next step:** Size 19 needed bond dimension 1600, not the 600 to 800 first forecast. Entries also wait on an upstream verifier change (verifier PR #3).

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`; [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`

### Q-08: Make the 8x48 Hubbard state measurable

[#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) reports -0.6477 per site but failed its convergence checks, and the entry it replaced ([#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85)) had passed. A naive determinant costs about 10 seconds a sample.

**Next step:** Write the rank-1 update kernel, then re-measure at full budget.

**Added 2026-12-23:** The 10 seconds belongs to a different state, the free determinant times Gutzwiller (E-132). The state in #138 already ships rank-1 updates, and its run took about 1.9 seconds a sample on one core. The same kind of state with backflow is about 0.025 per site lower on 6x48 at the same filling, so Q-10 matters more than a full-budget number for this one. A kernel written here should allow several rows to change per hop, because backflow needs that.

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`

### Q-09: Replace the compression screen with one that means something

Many states fail the "uniform compression" test, and so do the unmodified bases, so it can't tell good from bad. A redesigned version is specified but not built.

**Next step:** Compare with the free gas instead of zero, and add a separate short-range cusp check.

Source: [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354`

### Q-10: Add backflow to the 8x48 Hubbard stripe state

Our state in [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) has no backflow and sits at -0.6477 per site. On the 6x48 cell at the same filling, stripe states with nearest-neighbour backflow reach -0.67269 (published) and -0.67303 ([#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30), the entrant's own verifier run). Our estimate for 8x48 is -0.672 to -0.674.

**Next step:** First reproduce -0.6727 on 6x48 with our own code, using the published parameters. Then build the state on 8x48 with charge periods 8 and 12, free all the orbitals, and keep the lower one. It fails if it stays above -0.665 once converged. Scoring should take about 3 of the 4 GPU-hours allowed (our estimate).

Source: [HUBBARD.md](HUBBARD.md); [#30's code and checkpoint](https://github.com/alkaplan/qmbl-hubbard-6x48/tree/1b9736ab4dc4c32c4b8c1bd28bdb5922a3dcd427/u8-nf132) at `1b9736a`

### Q-11: Try propagator backflow on the stripe state

[Liu and Zhang (2026)](https://arxiv.org/abs/2612.11302) replace the interaction with a local field read off the configuration. At 1/8 holes this beats Jastrow-backflow by 0.0026 (6x16) and 0.0021 (16x16) with the onsite field alone, and by 0.0055 and 0.0049 with a small network, using under 1,800 parameters. No entry uses it, and the paper names no public code. One group, one preprint, nothing at 1/12 holes.

**Next step:** Reproduce -0.7512 on 6x16 with the onsite field before touching 8x48. Start from an unpaired stripe, which was lowest in the paper. Claim it after Q-10 and Q-12, whose sampler it can share. On CPU, use the onsite field only.

Source: [HUBBARD.md](HUBBARD.md); paper Tables SIII and SIV

### Q-12: Enter 6x32 and 6x64 Hubbard at 1/8 holes

The values to beat are -0.7483 and -0.7482, from 2022 Jastrow-backflow states. The same family's -0.7486 on 6x16 has since been beaten by 0.0055 and 0.0092. We found no open entry on either cell.

**Next step:** Run the Q-10 or Q-11 code on 6x32 first. Check for new entries before you start.

Source: [HUBBARD.md](HUBBARD.md); [Marino, Becca and Tocchio, Table 1](https://arxiv.org/abs/2111.04623)

### Q-13: Start 8x24 and 8x32 Hubbard from public weights

**Parked on 2026-12-23: it needs a GPU, and M keeps the GPU for other work.**

The values to beat are -0.7546 and -0.7547 at 1/8 holes. Public convolutional states reach -0.7569 to -0.7577 on 16x16 without symmetry sums, and the network part doesn't depend on lattice size. [#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36) used this route on 8x8.

**Next step:** Needs the GPU. Evaluate in double precision, because the verifier allows log psi to change by only 1e-8. Time one scoring block on 8x24 first: our estimate is 2 h there and 4 h on 8x32, right at the limit. Name the starting weights in the entry.

Source: [HUBBARD.md](HUBBARD.md); [NeuralHubbard weights](https://github.com/ChenAo-Phys/NeuralHubbard/tree/main/weights)

## Rows we haven't tried

**Lower priority: take these after the current work above.** They come from a check of all 684 leaderboard rows without an entry of ours, on 2026-12-23: [UNTRIED.md](UNTRIED.md) has the ranking, the evidence and the limits. All are CPU only.

### Q-14: Enter the 114, 162 and 246-electron cubes, unpolarized, 3D

Nine rows still hold 1998 values without backflow. Seven sibling cells of ours are 0.43% to 1.10% below values from the same paper, at 1.5 to 4 core-hours each in the entries that state it. Untried: 114 electrons at rs 1, 5, 10; 162 at rs 1, 5; 246 at rs 1, 5, 10, 20.

**Next step:** 114 electrons at rs 10, starting from our 114-electron state at rs 20 and our 162-electron state at rs 10. Read Q-05 (kinetic mismatch) and N-08 (contact slope, rs 6 and below) first.

Source: [UNTRIED.md](UNTRIED.md); [kwon-1998](library/papers/kwon-1998.md)

### Q-15: Enter the fcc electron fluids, 130 to 274 electrons, 3D

111 rows with 2022 values that have no backflow. They sit 26 to 136 µHa/e above diffusion Monte Carlo (median 60). Our estimate is that our state wins a third to two thirds of that. One state per cell should carry across rs 30 to 100, which is untested.

**Next step:** 130 electrons, unpolarized, rs 50 (gap 68). Add the fcc cell to the code, then transfer from a cube. Go on to partly polarized cells only if it wins at least 20 µHa/e. Time one official scoring block early.

Source: [UNTRIED.md](UNTRIED.md); [azadi-2022](library/papers/azadi-2022.md)

### Q-16: Cap and re-measure the 57, 69 and 113-electron states at rs 75, 2D

The states exist and measured 43.7 ± 0.7, 28.8 ± 0.8 and 18.6 ± 0.9 µHa/e below the values to beat, but they were withdrawn because they collapse when compressed (F-056). The cap that fixed this on our 37-electron entry (E-089) was never applied to them.

**Next step:** Apply the cap to 57 electrons, sample from spread and compressed starts, and compare on fresh chains. It fails if the margin drops below 3 standard errors or any chain stays trapped.

Source: [UNTRIED.md](UNTRIED.md); [HEG2D-expansion/README.md](https://github.com/jjoshua2/open-problems/blob/af21281797e0bc218d909b59144500d8d3805584/research/heg2d-rs50/neural/HEG2D-expansion/README.md) at `af21281`

### Q-17: Enter the stretched hydrogen chains

Eight rows with 4 to 10 atoms, 10 or 15 bohr apart. Free 1s atoms with alternating spins already give -0.5 per atom, below the published neural-network values by 1e-6 to 2e-5. Six rows clear 2 sigma at the verifier's budget (our own sampling). Minutes of CPU, tiny gains.

**Next step:** Write the state as two 1s determinants in JAX and score 10 atoms at 10 bohr. Then add a pair term for the 4-atom rows. Say in the entry that this is a simple limit.

Source: [UNTRIED.md](UNTRIED.md)

### Q-18: Add one Lanczos step on the largest kagome cells

Four rows (972, 1,200, 1,728 and 2,352 sites) hold values near -0.4287 from states with almost no parameters. One Lanczos step gains 0.0039 at 432 sites in print, and we extrapolate 0.0015 to 0.0030 here. The step reuses the idea behind our t-J entry [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109), which is an untested transfer.

**Next step:** Reproduce -0.434103 on 108 sites. Then time the amplitude at 972 sites, and stop if scoring can't fit in 4 GPU-hours.

Source: [UNTRIED.md](UNTRIED.md); [iqbal-2014](library/papers/iqbal-2014.md)

### Q-19: Run spin-symmetric DMRG on the open-edge lattices

**Take this one first.** 42 rows: J1-J2 (18), t-J (8) and Ising (16). The verifier contracts these states exactly, so there is no sampling error. Our test runs passed two J1-J2 values in about 20 core-minutes each: -0.4838376 against -0.4837461 on 8x8 at J2 = 0.5, and -0.5054641 against -0.5048167 at J2 = 0.8. The states weren't saved.

**Next step:** Repeat both with about 1,000 multiplets, which is close to the most the verifier will contract by default (UNTRIED.md has the estimate). Save the states, expand them to the verifier's format and contract them with it. Then 10x10 at J2 = 0.6 to 0.8 and 12x12 at 0.7. Use DMRG that keeps whole spin multiplets (block2). Ordinary DMRG missed the 8x8 value in our test. Save after every sweep. The remaining Ising rows can use the code of [#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) as it is.

Source: [UNTRIED.md](UNTRIED.md)

## Candidates to combine

**These are our inference, not results.** Each takes an idea that measured a gain somewhere and that the current best entry for the cell doesn't include. We found no note that the two were tried together.

| ID | Try | Why it might help | Source |
|---|---|---|---|
| C-01 | Three-body field plus crowding term on 58 and 90 electrons, rs 30 | At 74 and 114 electrons the projected three-body field gained 72.71 ± 2.94 and 93.61 ± 1.89 µHa/e over the plain base, and later steps added more. [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74) (58 electrons) and [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) (90 electrons) carry neither. A version with no target fitting also exists and gained 43 to 50 µHa/e on three 2D cells. | [exchange/README.md](https://github.com/jjoshua2/open-problems/blob/50b0027434b62b6121b6b26500dbc0188b5ead48/research/heg-periodic-fields/exchange/README.md) at `50b0027`; [spinsector/crowding.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/crowding.md) at `3deb470` |
| C-02 | Refit with the pair, dipole and quadrupole angular block on the small cells without it | The joint refit gained 2.01 ± 0.88 (21 electrons, rs 30), 5.22 ± 1.07 (37, rs 30) and 9.54 ± 4.16 (26, rs 20). [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) and [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) (21 electrons, rs 20 and 40) don't have it. At 42 electrons the quadrupole alone gave nothing, so the refit may be doing most of the work. | [qmbl-heg2d-42b30-refit/README.md](https://github.com/jjoshua2/open-problems/blob/6b5e5ce13673d3b9ff8eaa7475fbf159d2411c4b/qmbl-heg2d-42b30-refit/README.md) at `6b5e5ce` |
| C-03 | Flow backflow with extra pairing channels on 26 electrons at rs 20 and 42 electrons at rs 30 | It lowered the 26-electron rs 30 entry ([#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42)) by a further 10.16 µHa/e, unpaired. [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) and [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) have neither the flow nor the extra channels. One of 8 compressed starts stayed trapped, so test that first. | [qmbl-heg2d-ode-combined/README.md](https://github.com/jjoshua2/open-problems/blob/851419b14217eaee5c73ff9491fcd2403f9fc664/qmbl-heg2d-ode-combined/README.md) at `851419b` |
| C-04 | The capped 16-step state and its ten-term refit against the Coulomb-backflow state, 26 electrons at rs 50 | Both lines improved the same cell and were never compared head to head. [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) carries the Coulomb state. The refit gained 1.399 ± 0.357 µHa/e on the other line. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05`; [rs50/HEG2D-balance/README.md](https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-balance/README.md) at `695663a` |
| C-05 | Moved nodes together with the charge and spin bispectrum, 3D 14 electrons at rs 70 | This is the open half of Q-01. Claim Q-01, not this one. | [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08` |

More overtaken ideas that are not in a current best state are in [OVERTAKEN.md](OVERTAKEN.md).

## More open items from the notes

### Electron gas, 2D

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-01 | Run a longer independent test (JAX / leaderboard verifier) of the 114-electron rs 30 square with the R backflow term via rtrial.make_square(114); the 74-electron version is unresolved. The notes suggest this one for Grok. That is a suggestion, not a claim. | Paired gain at 114 is .285 ± .100 on both banks and .337 ± .162 µHa/e on the repeat, but absolute direct energies are higher than the parent's earlier estimate. | [winding/backflow.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/backflow.md) at `98e6197` |
| O-02 | Rebuild the pairing (AGP) trial with a spin scalar operator that distinguishes pair singlets from triplets, so both cusp conditions hold while total spin stays exact. | The spin-pure version loses because a common opposite-spin cusp slope penalizes parallel-spin approaches. | [spinsector/README.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/README.md) at `3deb470` |
| O-03 | Vary the imposed spin wavevector independently of system size, with matched nodes and cusp flexibility, and repeat at more twists and at fixed physical wavevector. | Existing long-wave spin peak is built into the trial, so it is no evidence for an intermediate phase. | [spinsector/README.md](https://github.com/jjoshua2/open-problems/blob/3deb470dd3780d0a47a9165a0cb1878d13658bfc/research/heg-periodic-fields/spinsector/README.md) at `3deb470` |
| O-04 | Independently optimize symmetry-breaking nodal states and the symmetric fluid in the same cells and twists, measure the energy cost of constraining individual low spin modes, and measure spatial decay of connected disjoint bonds at multiple sizes. | Neither the amplified variance nor the twist prediction establishes or excludes an intermediate phase at rs 30-33. | [lowq/phase.md](https://github.com/jjoshua2/open-problems/blob/2127fc47c2ac12364029b897c9097205f9796fbd/research/heg-periodic-fields/lowq/phase.md) at `2127fc4` |
| O-05 | Test connected orientational spin correlations at large separation and compare matched, momentum-projected competing states, with the covariance control frozen in advance. | An order parameter already encoded at low wavevectors is not excluded. | [spinfit/response.md](https://github.com/jjoshua2/open-problems/blob/8e9610cbbe71db6d18534994db8f1c0453f7d19d/research/heg-periodic-fields/spinfit/response.md) at `8e9610c` |
| O-06 | Test spontaneous spin nematicity with the low-bias 120-electron twist-10 cell plus several sizes, using connected long-distance tensor correlation and finite-field response as h goes to 0, with matched energy optimization and twists. | Existing mean signal is explained by amplified exchange anisotropy but spontaneous order is not ruled out. | [joint/README.md](https://github.com/jjoshua2/open-problems/blob/8da0544aecf5900afa72a27c9243cad411544796/research/heg-periodic-fields/joint/README.md) at `8da0544` |
| O-07 | Repeat the local-contrast and connected spin-axis diagnostics with equal energy budgets on several commensurate sizes and twists, including a state explicitly allowed to sustain orientational order without a lattice. | Single cell and short distances cannot establish a distinct phase near rs 31-34. | [response/README.md](https://github.com/jjoshua2/open-problems/blob/9c27f19f982d718b5bcf5457f13f32d4a2c706b2/research/heg-periodic-fields/response/README.md) at `9c27f19` |
| O-08 | Sample the 26-electron rs 50 Coulomb 8 state directly from independent starts that cover the slow structural modes (including compressed starts), then score it independently, before changing its parameters again. Since then, PR [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) scored this state in one short verifier run (-19825.06 ± 1.43 µHa/e), which failed its convergence check. | It is the leading candidate but all its energies come from reweighted bridges, and its compression test covered only four probes per start. | [rs50/HEG2D-balance/README.md](https://github.com/jjoshua2/open-problems/blob/695663ab62c9a365d1d2ce87763f6b083950389c/research/heg2d-rs50/neural/HEG2D-balance/README.md) at `695663a` |
| O-09 | Hold size, density, nodes and sampler fixed and vary one structural feature of the starting state at a time (Jastrow strength partly done; long-wave charge and spin coefficients next), recording the motion/amplitude slope. | The best outer coefficients depend on correlations already in the base, and density and architecture have been confounded. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-10 | Test the output radial (short-range) correction with one preselected width as a fraction of rs on both outer families at fixed density with a fresh seed. | Width, density and outer family changed together, and the wrong width loses up to hundreds of µHa/e. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-11 | Measure the energy of the local determinant cusp patch with contact-biased sampling and independent physical-state chains at small N. | The patch fixes contact slopes to about 1e-6 but can move nodes and has no energy yet. | [rs50/HEG2D-tangent/README.md](https://github.com/jjoshua2/open-problems/blob/30daf3f776a3bc3278b8ec46c06fbe63700ed53d/research/heg2d-rs50/neural/HEG2D-tangent/README.md) at `30daf3f` |
| O-12 | Find an anchor state for density transfer that does not depend on per-size fitted checkpoints, and a scalable determinant/map calculation. | The density transfer works within a size only; every N still needs its own rs 10 and 20 fits. | [rs50/HEG2D-tangent/README.md](https://github.com/jjoshua2/open-problems/blob/30daf3f776a3bc3278b8ec46c06fbe63700ed53d/research/heg2d-rs50/neural/HEG2D-tangent/README.md) at `30daf3f` |
| O-13 | Test the 4/3 power against the crossover formula for the motion/amplitude interaction on more cells at very high density (only 42 electrons at rs 1 tested). | The two formulas agree at rs 23-35 and separate only at extreme density. | [rs50/HEG2D-mixed/README.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/README.md) at `f97efaf` |
| O-14 | Check whether two 26-electron structural rules, the Gaussian kernel width of about 1.44 rs and the structure-factor amplitude rule, hold at other sizes, densities and reference states. | Source says both were found on one cell and their transfer is untested. | [rs50/HEG2D-multiscale/README.md](https://github.com/jjoshua2/open-problems/blob/658aa15223fb01dd07c53146836dfaa3c481ba8a/research/heg2d-rs50/neural/HEG2D-multiscale/README.md) at `658aa15` |
| O-15 | Separate how much of the backflow gains comes from moving the nodes versus changing the amplitude. | The notes repeatedly say whole-wavefunction maps change both, and no experiment isolates the nodal part. | [rs50/HEG2D-mixed/REPLAY.md](https://github.com/jjoshua2/open-problems/blob/f97efafb6fe4364a8933c2c38d741da1dd630371/research/heg2d-rs50/neural/HEG2D-mixed/REPLAY.md) at `f97efaf` |
| O-16 | Test a single interpolation between the P+Q and spectral outer amplitudes whose weight depends on density and spin, on an unseen density. | Best weights fitted afterwards were about .055 and .352 at rs 10, .391 and 1 at rs 20, and 1 at rs 30; none is validated. | [rs50/HEG2D-hierarchy/RESPONSE.md](https://github.com/jjoshua2/open-problems/blob/af21281797e0bc218d909b59144500d8d3805584/research/heg2d-rs50/neural/HEG2D-hierarchy/RESPONSE.md) at `af21281` |
| O-17 | Train the neural amplitude and backflow end to end through the outer 16-step coordinate map, instead of training the native state and composing afterwards. | Native training followed by the map gave no gain (−.035 ± .363 and −.248 ± .389 µHa/e); the source calls end-to-end training "a distinct open experiment". | [rs50/HEG2D-size/FIRST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/FIRST.md) at `d656b05` |
| O-18 | Run a dedicated comparison of the shrunk 91-weight refit against the ten-term refit on the 26-electron rs 50 state. | It gave 1.738 ± .569 vs 1.399 ± .357 µHa/e but the difference is unresolved. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05` |
| O-19 | A frozen neural-readout correction trained directly on the mapped 16-step objective (predicted +.444 µHa/e over the ten-term refit at rs 50 and 42) was locked but no result is in these notes. | It moves the neural output and its compensating physics terms jointly at fixed nodes, directly on the mapped objective, which composing native training did not do. | [rs50/HEG2D-size/length/step.md](https://github.com/jjoshua2/open-problems/blob/6a51bc12451eb68eac11b647ae92d0a21e253358/research/heg2d-rs50/neural/HEG2D-size/length/step.md) at `6a51bc1` |
| O-20 | Locked 120-update training test: does the plasma-start disadvantage vanish, and does the edge (first omitted shell) initializer match the fitted prior? Results are not in these notes; a later README only says the early initialization benefit disappeared at 120 updates. | Decides whether physics-based initializers matter beyond short budgets. | [rs50/HEG2D-size/length/lock.md](https://github.com/jjoshua2/open-problems/blob/f30947398f496d5f4cc42f34bcbfb28e0a75bd48/research/heg2d-rs50/neural/HEG2D-size/length/lock.md) at `f309473` |
| O-21 | Repeat the Gaussian wavelength profile with a spin-matched polarized source at 45/22 and 37/10. | Would separate the effect of spin conversion from polarization itself, since only polarized (converted) targets showed resolved gains. | [rs50/HEG2D-size/WAVES.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/WAVES.md) at `35199bc` |
| O-22 | Build a spin-resolved conditional pair response (constrained by known 2D spin-resolved pair distributions) to predict the individual motion and amplitude costs. | The screened oscillator misprices absolute M and A (wrong sign of A at 45 e), and similar I at equal density hides a large spin dependence. | [rs50/HEG2D-size/WAVES.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/WAVES.md) at `35199bc` |
| O-23 | Add a second response direction for the net residual of charge-shell changes and freeze its sign at a fresh density before computing it. | The one-scalar rule leaves a measurable residual (5.54 ± 1.66 µHa/e at rs 14) that dominates the net saving. | [rs50/HEG2D-size/SHELL.md](https://github.com/jjoshua2/open-problems/blob/c3c097ebac4b05ff573e5d50315702e5dc88683f/research/heg2d-rs50/neural/HEG2D-size/SHELL.md) at `c3c097e` |
| O-24 | Measure the curvature of the ratios M/I and A/I with density, especially on a different shell. Later first-order transport tests (25+1 e at rs 14, 45 e at rs 35) passed but did not measure curvature. | The source calls it the high-value next test; first-order extrapolation of the ratios has no bound on curvature. | [rs50/HEG2D-size/README.md](https://github.com/jjoshua2/open-problems/blob/d69283b6c5a76473c5b1f3624e344c3e20dc2c95/research/heg2d-rs50/neural/HEG2D-size/README.md) at `d69283b` |
| O-25 | Handle the growing band of unresolved wave numbers above eight charge shells as N increases, and the finite orbital-grid limits of the inherited builder. | With eight modes fixed, extensivity and cost at large N remain open for the size-transfer route. | [rs50/HEG2D-size/METHODS.md](https://github.com/jjoshua2/open-problems/blob/41fa5290dcdb0431aeb3f11d269cee760716dabd/research/heg2d-rs50/neural/HEG2D-size/METHODS.md) at `41fa529` |
| O-26 | A direct study of the open-shell polarized 16-electron triangular cell needs a separately justified nodal prescription. | None of the cells tested here is the 16-electron leaderboard target; filling an even number at Gamma needs a different orbital treatment. | [rs50/HEG2D-size/CELL.md](https://github.com/jjoshua2/open-problems/blob/428d3fd08395667674fe306eb2c0dfc6d72b9ad3/research/heg2d-rs50/neural/HEG2D-size/CELL.md) at `428d3fd` |
| O-27 | Replicate the 29-electron rs 8 run, especially the local density slope. | The equal-variance width got I right but missed the local exponent (1.271 vs 1.142 ± .096), with a split discrepancy of 2.920 SE near the cutoff. | [rs50/HEG2D-size/WIDTH.md](https://github.com/jjoshua2/open-problems/blob/97a44ccf25c5725011c29a3cac84f91af182ac4e/research/heg2d-rs50/neural/HEG2D-size/WIDTH.md) at `97a44cc` |
| O-28 | Derive g0(N) and beta(N) in the saturating spin response from the ideal structure factor/exchange, and re-run 29+21 with more samples. | The fit is size dependent (N=26 behaves differently) and the 29+21 test had SE ~4.9 µHa/e, too large to exclude alternatives. | [research-original/spin-g-saturating/results.md](https://github.com/jjoshua2/open-problems/blob/ec927875c85cb3be8b67426080a1327511f0ee8c/research-original/spin-g-saturating/results.md) at `ec92787` |
| O-29 | Test Jastrow cusp forms that saturate at short range (erf-softened or exponential) instead of the polynomial (r-Lc)^3 cutoff. | The polynomial form creates a cell-wide clumping attraction the other terms must cancel, worst at low density and in large cells. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |
| O-30 | Perturb the endpoint positions in the kernel reconstruction and measure the endpoint-response field; check whether it is about 0.5x the explicit displacement term. | Would explain why the projected-score time (28.37) exceeds the amplitude time (18.97) and decide whether any backflow residual is non-kernel physics. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |
| O-31 | Derive why the interaction cost I barely changes with polarization (51.7-55.6 uHa/e at rs 22), using the existing RPA / ideal-shell machinery. | Would make the motion/amplitude spin redistribution coefficients predictive instead of empirical. | [tracker/physics.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) at `5b2a354` |

### Electron gas, 3D

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-32 | Retest the spin Fourier block on the optimized undamped 54/90 state. | It sometimes helped by about .1 µHa/e on the damped candidate but increments elsewhere were unresolved. | [spinfit/README.md](https://github.com/jjoshua2/open-problems/blob/6dd3a11720ee2e14cfc4b966095c0a5208393b1c/research/heg-periodic-fields/spinfit/README.md) at `6dd3a11` |
| O-33 | Repeat the 14/90 fixed-node diffusion pilot varying both walker population and projection length at fixed physical time step. | The pilot suggests about 12 uHa/e of remaining headroom but cannot set a precise floor. | [modes/README.md](https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md) at `1ec3a08` |
| O-34 | Compare the neutral Gaussian spectral kernel with a version whose curvature is free, to isolate the value of the derived 2/7 coefficient. | The spectral term gained up to 44.00 ± .58 at 14/90, but the specific coefficient is untested. | [README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/README.md) at `98e6197` |
| O-35 | No user entry yet at sc 14 e rs 0.5, 1, 2, 5, 10, 15, 20, 50, 100 (audit of 2026-12-19); rs 50 sits inside the demonstrated rs 30-90 correction interval. | Called especially conspicuous in the audit; check live PRs first. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354` |

### Electron gas, both dimensions

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-36 | Replace or test the global asinh gate on the final multiplier: it couples distant regions and is not size consistent, and all current square and cube states use it. | Listed as an open limitation in several rounds (competition, spinsector, joint, exchange). | [competition/README.md](https://github.com/jjoshua2/open-problems/blob/34771399efa5d42863ff942cb026c8994784c9b8/research/heg-periodic-fields/competition/README.md) at `3477139` |
| O-37 | Estimate short spin-exchange couplings between pinned crystals with explicit intermediate (bridging) distributions before trying global pattern superpositions. | Direct two-state overlap fails: zero near-equality samples for four-site and row changes. | [exchange/README.md](https://github.com/jjoshua2/open-problems/blob/50b0027434b62b6121b6b26500dbc0188b5ead48/research/heg-periodic-fields/exchange/README.md) at `50b0027` |
| O-38 | Repeat the matched crystal-versus-fluid comparison with multiple twists and increasing matched cells, measuring energy competition, orientation relative to the twist, connected correlations versus distance, and charge and spin structure factors on the same samples. | The comparison is one size per dimension and cannot give a phase boundary, and near ties are unresolved. Later folders (competition/, lowq/, spinsector/, winding/) add 128-electron cells and extra twists, so check them before starting. | [lattice/README.md](https://github.com/jjoshua2/open-problems/blob/22b51924d717668232bed6f453ed692295ee9576/research/heg-periodic-fields/lattice/README.md) at `22b5192` |

### Hubbard

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-39 | Build an efficient own Lanczos-step host state around AGP/Slater-Jastrow amplitudes and test training cost on a Hubbard row no competitor holds (42 frozen-v1 Hubbard rows were open on 2026-12-19). | Called the most CPU-credible lattice method; so far only correctness on tiny clusters is shown. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354` |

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
| O-43 | Build a Cholesky-factorised hydrogen-chain MPO for DMRG with exact MPS contraction or a host-state amplitude evaluator, then upgrade chain22 and attack the chain70/102 no-bar rows. | RHF rows are weak footholds; the verifier refuses mps files for Hchain. | [tracker/STATUS.md](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/STATUS.md) at `5b2a354`; [tracker/experiment-log.csv](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/experiment-log.csv) at `5b2a354` |

### Methods

| ID | Open item | Why it matters | Source |
|---|---|---|---|
| O-44 | Use the one-axis surrogate as a training objective for spin motion, then confirm with full spin projection; it has not been used in any energy comparison yet. | 129 angular points vs 2,145 at N=128. | [winding/pairing.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/pairing.md) at `98e6197` |
| O-45 | Constrain individual unresolved coupled orbital-amplitude modes directly, instead of global shrinkage plus a trust cap, while leaving well-resolved early steps free. | Shrinkage won only 14 of 24 and cap-first lost about 1.16 on early steps; alternating stays default. | [spectra/README.md](https://github.com/jjoshua2/open-problems/blob/ff4485b2ece83255b1afb9b1392799c0cd8301c5/research/heg-periodic-fields/spectra/README.md) at `ff4485b` |
| O-46 | Measure the fourth-power sum of residual eigenvalue shifts per particle, solver iteration counts and end-to-end timing of the block + probe flow determinant at larger N. | End-to-end timing, iteration counts, overlap and accumulated residual variance at larger N are stated as open; a small variance up to N=50 does not prove a uniform bound. | [rs50/HEG2D-size/VOLUME.md](https://github.com/jjoshua2/open-problems/blob/35199bc557a7a9db7d04414059a25ce1e6921198/research/heg2d-rs50/neural/HEG2D-size/VOLUME.md) at `35199bc` |
| O-47 | Re-test small marginal corrections (flow and quartic terms, 91-weight refit) with independent proposal families, recording uniform-vs-compressed start dependence as an endpoint before drawing. | The extra-term gain (.224 ± .087 µHa/e) vanished in independent confirmation and depended on start group. | [rs50/HEG2D-size/ADJUST.md](https://github.com/jjoshua2/open-problems/blob/d656b0554213041238dca16dfa2dd3aa75309f5c/research/heg2d-rs50/neural/HEG2D-size/ADJUST.md) at `d656b05` |

## Our own suggestions

Not from the repository's notes.

| ID | Suggestion | Reason |
|---|---|---|
| N-01 | Use the published 54-electron cells as a yardstick | The research states for 54 electrons live in the same cubic cell as the leaderboard's `sc_54`, which lists published neural-network values at rs 50 (-14501.5 ± 0.1 µHa/e) and rs 100 (-7692.03 ± 0.05). The last research value at rs 100 is -7669.39 ± 0.53, before later steps that lowered rs 90 by about 10 µHa/e. Running the latest state at rs 50 and 100 would show how far these states are from the best published ones. Check that the twist and cell match first. |
| N-02 | Check the entries whose margin is thin | Of the 69 entries with a listed value to beat and an error bar, only three have a margin under 3 standard errors: 113 electrons at rs 5 and 10 ([#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96), [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63)) and 42 electrons at rs 10 ([#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93)). All three rest on our own sampling, with no verifier run, so they look the likeliest to miss when upstream measures them. |
| N-03 | Pin every entry to a commit | 17 open entries name a branch, not a commit, as the place to fetch their code. One accidental push to such a branch changes the entry. Naming the commit fixes that, but it means editing open pull requests, so it is M's call. |
| N-04 | Sum the Hubbard stripe over its two spin orders, then refit linearly | On 6x16 a state with this sum and a linear response refit reached -0.75781 ([#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118)), 0.0037 below the best propagator-backflow state. Which part gave the gain isn't known. Each copy multiplies scoring time. Do it after Q-10 or Q-11. |
| N-05 | Leave the Lanczos step on 8x48 until the kernel is faster | It gained 0.0008 on 6x48 in [#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28). On 8x48 we estimate about 5.5 hours of scoring, and the limit is 4. It fits smaller cells such as 6x32. This is the 8x48 answer to O-39. |
| N-06 | Try a determinant state with Lanczos steps on the 4x16 Hubbard cylinders at U = 2 | Small enough for a CPU. The listed DMRG values have variances of 0.12 to 0.31, so there may be a little room. A long shot: we have no published comparison there. |
| N-07 | Try the rule value p = 3.5 on 114 electrons at rs 50 | The layer in [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) uses p = 1.5 at rs 50. The rule we use on our other cells, p = 1 + rs/20, gives 3.5, and 18 of 20 packaged layer states follow it. The 1.5 looks left over from the rs 10 version. The entry is valid, and the energy may simply be better with 3.5. Also p = 1.25 instead of 1.5 on [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) (114 electrons, rs 5). A paired comparison on saved samples decides both. Details: [the layer](library/formulas/packaged-motion-amplitude-layers.md). |
| N-08 | Remove the like-spin contact slope from backflow in 3D | Backflow adds a wrong contact slope for like spins. In 2D it is small and worth almost nothing (F-068). In 3D at rs 6 and below it is larger than the correct slope in 13 of 16 cells of the base state, and our 3D entries start from those parameters. Constrain the first two backflow coefficients so that the slope is zero, then compare in pairs at sc_66, rs 1 and 5. Details: [cusp page](library/formulas/pair-cusp-with-backflow.md). |
| N-09 | Beat the published value for 58 electrons at rs 5 | Drummond and Needs (2009) print -149511.1 ± 0.5 µHa/e for a variational state on this cell, with backflow and a three-electron term. The leaderboard doesn't list it. Our [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) is at -149059 ± 41, so it beats the listed value but not the published one. The same kind of state should reach it once optimized for longer. Details: [paper page](library/papers/drummond-2009-fermi-fluid.md). |
| N-10 | First test of an idea from the electron gas on a lattice | Our most productive amplitude term is the [projected three-electron field](library/ideas/projected-three-electron-field.md). The lattice version squares a direction-weighted sum of nearby holes or doublons, and removes what the pair Jastrow already does. Try it on a small Hubbard or t-J cell with an exact energy first, where one sample shows whether it adds anything. `python3 library/lib.py find --to Hubbard` lists the other candidates. Our inference, not tested. |
| N-11 | Add three-site counts to the finished Hubbard states, as the last step | They lowered a 6x48 backflow state by 0.00048 ± 0.00002 per site ([log](log/2026-12-23-N-10-CLAUDE.md)), need no determinant work, and the same coefficients worked at another filling. Measure them on top of the [Q-11](log/2026-12-23-Q-11-CLAUDE.md) propagator state first. Our estimate: less than 0.0005 there. |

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
