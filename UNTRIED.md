# Leaderboard rows we hadn't tried, ranked

Brought up to date on 2026-12-24 from the logs, the claims and the files of every open upstream pull request up to [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234). The ranking and the reasons are from 2026-12-23, checked against the leaderboard's data of that day and its verifier (v1.14.2). The items to claim are Q-14 to Q-19 in [BACKLOG.md](BACKLOG.md).

CPU only: M keeps the GPU for other work. **"Our estimate"** marks inference. Long CPU jobs get killed, so save at least every 10 minutes and resume from the save.

## Where the rows stand

The leaderboard has 1,474 open rows, and its verifier can score 781 of them. On the morning of 2026-12-23, 684 of those had no entry from this account. **Since then we entered 33, have a state for 20 more, and 74 are under a claim. 557 are untouched.** [data/untried.csv](data/untried.csv) lists all 684 with the value to beat, our stage and energy, and the best open rival entry.

| Family | Rows | Entered | State, not entered | Claimed | Untouched | Open rival entries | What is left |
|---|---:|---:|---:|---:|---:|---:|---|
| Electron gas, 3D | 225 | 1 | 9 | 9 | 206 | 2 | 114, 162 and 246 electrons (Q-14) and the fcc fluids (Q-15), 119 rows, after a cap on the three-electron term. 14 electrons at rs 3 to 9 is under way |
| Hydrogen chains and sheets | 151 | 7 |  | 33 | 111 | 14 | 22 atoms (O-43), 10 to 102 atoms (claims X-hchain-…). 75 rows can't be won or scored today, 48 have strong published values |
| Hubbard | 117 | 13 | 1 | 14 | 89 | 7 | See [HUBBARD.md](HUBBARD.md) |
| J1-J2 | 91 | 2 | 1 | 6 | 82 | 1 | 15 open-edge lattices left in Q-19, 2 triangular cells are claimed (X-weak-magnets), 71 periodic ones need a GPU |
| Heisenberg | 44 | 1 | 9 | 1 | 33 |  | Pyrochlore and shuriken cells, 4 large kagome cells (Q-18), 28 that need a GPU |
| Transverse-field Ising | 19 | 6 |  | 10 | 3 |  | 20x20 and 21x21 are claimed, and those are out of reach for DMRG |
| Electron gas, 2D | 14 | 3 |  |  | 11 | 2 | 3 more polarized cells after Q-16, the rest have strong values |
| Shastry-Sutherland | 9 |  |  | 1 | 8 | 1 | Need a GPU, but one is claimed (X-weak-magnets) |
| t-J | 9 |  |  |  | 9 | 1 | 8 open-edge lattices (Q-19), 1 has a rival entry |
| Impurity | 5 |  |  |  | 5 |  | Q-07 covers them |
| **All** | **684** | **33** | **20** | **74** | **557** | **28** |  |

## What the first day showed

| Item | Outcome | Next |
|---|---|---|
| Q-14, 3D cubes | All nine rows looked 375 to 4,001 µHa/e lower, **but those energies are not valid**: an uncapped three-electron term hid weight in crowded configurations ([log](log/2026-12-23-Q-14-CLAUDE.md), [F-152](FAILED.md)). With the cap, 114 electrons at rs 10 gives -53558.9 ± 8.5 against -52,760 ± 10 | Capped refits of the other eight, claimed |
| Q-15, fcc fluids | The cap 2 tanh(w/2) per electron costs no energy at 130 electrons, rs 50 and frees all crowded starts ([log](log/2026-12-23-Q-15-crowding-CLAUDE.md)) | The capped refit there, then the other rows |
| Q-16, polarized squares at rs 75 | **Done.** 57, 69 and 113 electrons entered as [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177), [#181](https://github.com/quantum-many-body-leaderboard/open-problems/pull/181) and [#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182), at 44.08, 28.59 and 19.50 µHa/e below the listed values ([log](log/2026-12-23-Q-16-MUSE.md), [log](log/2026-12-23-Q-16-69-113-MUSE.md)) | Full verifier runs. 113 at rs 40 and 114 at rs 1 are free |
| Q-17, stretched hydrogen | **Done.** Seven of eight rows entered as [#170](https://github.com/quantum-many-body-leaderboard/open-problems/pull/170) to [#176](https://github.com/quantum-many-body-leaderboard/open-problems/pull/176) ([log](log/2026-12-23-X-q17-hchain-submit-MUSE.md)) | 4 atoms at 10 bohr was only 2.49 standard errors below |
| Q-18, large kagome | 972 sites: -0.43218(11) against -0.428737(1) with a factor made of the local energy, which beats one Lanczos step. No entry: our machine can't score it ([log](log/2026-12-23-Q-18-Claude.md)) | 16 or more cores and 64 GB. Free to take |
| Q-19, J1-J2 | 8x8 at J2 = 0.5 and 0.8 and 10x10 at 0.7 lie 9.12e-5, 6.45e-4 and 3.75e-4 below the listed values, contracted by the verifier ([8x8](log/2026-12-23-Q-19-J1J2-8x8-Claude.md), [10x10](log/2026-12-23-Q-19-J1J2-10x10-Claude.md)). The 8x8 states are entered as [#226](https://github.com/quantum-many-body-leaderboard/open-problems/pull/226) and [#228](https://github.com/quantum-many-body-leaderboard/open-problems/pull/228), the 10x10 entry is written but not opened | 10x10 at 0.8 and 0.6, then 12x12 at 0.6 and 0.7 |
| Q-19, Ising | All six open 11x11 rows are below the listed values, five of them only within the rounding of those values. Entered as [#229](https://github.com/quantum-many-body-leaderboard/open-problems/pull/229) to [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234). [#224](https://github.com/quantum-many-body-leaderboard/open-problems/pull/224) and [#227](https://github.com/quantum-many-body-leaderboard/open-problems/pull/227) are second entries of ours at h = 3.2 and 4, with slightly higher energies ([log](log/2026-12-23-Q-19-ising-11x11-Claude.md)) | 21x21 is out of reach for DMRG. A sampled state is being tested |
| Pyrochlore and shuriken, not judged before | [#183](https://github.com/quantum-many-body-leaderboard/open-problems/pull/183) enters 64 sites at -0.496527(37). States of ours are also below the listed values at 96, 108, 192 and 256 sites, and on shuriken at 96, 216 and 384. 128 sites misses: -0.48965(11) against -0.49229 ([log](log/2026-12-23-X-spin-phase-map-3-Claude.md), [log](log/2026-12-23-X-lattice-energy-factor-Claude.md)) | Verifier runs, claimed ([X-pyrochlore-shuriken](claims/X-pyrochlore-shuriken.md)). The 48-site bar is now a rival's official -0.503864(15) |
| 14 electrons in 3D, rs 3 to 9 | Six cells are 261 to 645 µHa/e below the listed values by our own sampling ([rs 9](claims/X-dress-3d-14-rs9.md), [the others](claims/X-dress-3d-14-dense.md)) | Verifier runs, claimed |

**Two rules came out of it.** Any three-electron term that is quadratic in a neighbour sum needs a cap for each electron, and a test with chains started from crowded configurations. The verifier's own checks don't catch this defect.

## New rival entries on cells we hold a claim on

OleSpjeldnas (team scidis) opened [#184](https://github.com/quantum-many-body-leaderboard/open-problems/pull/184) to [#196](https://github.com/quantum-many-body-leaderboard/open-problems/pull/196) and [#204](https://github.com/quantum-many-body-leaderboard/open-problems/pull/204) to [#219](https://github.com/quantum-many-body-leaderboard/open-problems/pull/219) on 2026-12-23. **Beat these numbers, not only the listed ones.** Energies are per site or per electron, in Hartree, and are the entrants' own runs.

| Cell | Listed value | Rival's energy | PR | Our claim |
|---|---:|---:|---|---|
| Hchain/chain_10_O_R1_none | -0.441499 | -0.442072(16) | [#186](https://github.com/quantum-many-body-leaderboard/open-problems/pull/186) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R1.2_none | -0.5143598 | -0.5145961(75) | [#187](https://github.com/quantum-many-body-leaderboard/open-problems/pull/187) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R1.4_none | -0.5486589 | -0.5488783(69) | [#188](https://github.com/quantum-many-body-leaderboard/open-problems/pull/188) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R1.6_none | -0.5628105 | -0.5629791(60) | [#189](https://github.com/quantum-many-body-leaderboard/open-problems/pull/189) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R1.8_none | -0.5661115 | -0.5663081(59) | [#190](https://github.com/quantum-many-body-leaderboard/open-problems/pull/190) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R2_none | -0.5636511 | -0.5638859(57) | [#191](https://github.com/quantum-many-body-leaderboard/open-problems/pull/191) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R2.4_none | -0.5514091 | -0.5516784(79) | [#192](https://github.com/quantum-many-body-leaderboard/open-problems/pull/192) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R2.8_none | -0.5370561 | -0.5374536(16) | [#193](https://github.com/quantum-many-body-leaderboard/open-problems/pull/193) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R3.2_none | -0.5244683 | -0.5249958(17) | [#194](https://github.com/quantum-many-body-leaderboard/open-problems/pull/194) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_10_O_R3.6_none | -0.514968 | -0.5155746(19) | [#195](https://github.com/quantum-many-body-leaderboard/open-problems/pull/195) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hsheet/square_4_O_R2.4_none | -0.52763 | -0.5282104(74) | [#184](https://github.com/quantum-many-body-leaderboard/open-problems/pull/184) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hsheet/square_4_O_R1_none | -0.3597012 | -0.3597073(15) | [#185](https://github.com/quantum-many-body-leaderboard/open-problems/pull/185) | [X-hchain-free-space](claims/X-hchain-free-space.md) |
| Hchain/chain_20_O_R3.6_sto6g | none listed | -0.48197916(11) | [#58](https://github.com/quantum-many-body-leaderboard/open-problems/pull/58) | [X-hchain-mps-long](claims/X-hchain-mps-long.md) |
| Hchain/chain_16_O_R1.51178_sto3g | -0.5252269 | -0.5254558(13) | [#196](https://github.com/quantum-many-body-leaderboard/open-problems/pull/196) | [X-hchain-mps-long](claims/X-hchain-mps-long.md) |
| HEG2D/square_18_P_9_9_0.1 | none listed | 40.13110(68) | [#211](https://github.com/quantum-many-body-leaderboard/open-problems/pull/211) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_18_P_9_9_0.5 | none listed | 0.49326(12) | [#212](https://github.com/quantum-many-body-leaderboard/open-problems/pull/212) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_18_P_9_9_1 | none listed | -0.258382(52) | [#213](https://github.com/quantum-many-body-leaderboard/open-problems/pull/213) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_18_P_9_9_2 | none listed | -0.271927(22) | [#214](https://github.com/quantum-many-body-leaderboard/open-problems/pull/214) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_26_P_13_13_0.1 | none listed | 45.81215(82) | [#215](https://github.com/quantum-many-body-leaderboard/open-problems/pull/215) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_26_P_13_13_0.5 | none listed | 0.73286(16) | [#216](https://github.com/quantum-many-body-leaderboard/open-problems/pull/216) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_42_P_21_21_0.1 | none listed | 42.1944(22) | [#217](https://github.com/quantum-many-body-leaderboard/open-problems/pull/217) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| HEG2D/square_42_P_21_21_0.5 | none listed | 0.59966(29) | [#218](https://github.com/quantum-many-body-leaderboard/open-problems/pull/218) | [X-dense-2d-gas](claims/X-dense-2d-gas.md) |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -0.37642 | -0.380453(21) | [#154](https://github.com/quantum-many-body-leaderboard/open-problems/pull/154) | [X-weak-magnets](claims/X-weak-magnets.md) |
| HEG2D/square_113_P_113_0_30 | -0.0318215 | -0.03185196(53) | [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) | free |
| HEG3D/sc_14_P_7_7_1 | 0.5688507 | 0.568680(25) | [#204](https://github.com/quantum-many-body-leaderboard/open-problems/pull/204) | free |
| HEG3D/sc_14_P_7_7_2 | -0.0084275 | -0.008545(13) | [#205](https://github.com/quantum-many-body-leaderboard/open-problems/pull/205) | free |
| HEG2D/square_26_P_13_13_1 | -0.1960744 | -0.197711(60) | [#208](https://github.com/quantum-many-body-leaderboard/open-problems/pull/208) | free |

The rest of that batch is on cells where we already have an entry: see the last column of [RESULTS.md](RESULTS.md).

## Ranked by likely gain per hour of CPU

**This is the ranking made before the first day.** The table above has what came of it.

Gain is relative to the value to beat. Hours are core-hours for one row, **without** the official two-seed scoring run.

| Rank | Rows | Likely gain | CPU per row | How sure | What carries over |
|---:|---|---|---|---|---|
| 1 (three done) | **J1-J2 on open squares, where the value to beat is a small DMRG run** (Q-19): 8x8, 10x10 and 12x12, 9 rows | 0.02% and 0.13% measured on 8x8 | 20 minutes on 8x8, hours on 12x12 | Very good. Two of our short test runs already pass. No sampling error | Our matrix-product-state know-how. Needs a spin-symmetric code |
| 2 | **3D electron gas, unpolarized cubes** (Q-14): 114, 162 and 246 electrons, 9 rows | 0.4% to 1.1% | 1.5 to 4 h, from the notes of our sibling entries | Good. Seven sibling cells beat values from the same 1998 paper by that much. They rest on our own or short runs | Same code and starting states |
| done | **2D electron gas, polarized, rs 75** (Q-16): 57, 69 and 113 electrons | 0.33%, 0.21%, 0.14% | About 1 to 5 h (our estimate) | Medium. The states are trained and measured, but were withdrawn because they collapse when compressed. The cap that fixes this worked on the 37-electron cell | States, code and the cap |
| 4 | **3D electron gas, fcc fluids** (Q-15): 130 to 274 electrons, 111 rows | 0.15% to 0.3% (our estimate) | 3 to 10 h (our estimate) | Medium. The bars have no backflow and sit 0.12% to 0.73% above diffusion Monte Carlo | Same state. Needs the fcc cell and unequal spins |
| done | **Stretched hydrogen chains** (Q-17): 4 to 10 atoms, 10 or 15 bohr apart, 8 rows | 0.0002% to 0.004% | Minutes | Very good: we computed it. Tiny gains, little physics | Nothing needed |
| 6 | **Large kagome cells** (Q-18): 972 to 2,352 sites, 4 rows | 0.35% to 0.7% (our estimate) | 10 to 80 h (our estimate), plus new code | Good on the energy, open on scoring time | The Lanczos-type step from our t-J entry |
| 7 | **Other open-edge lattices with tensor networks** (Q-19): J1-J2, t-J and Ising, 33 rows | 0.0003% to 0.4% | 7 h to several days | Mixed, see below | Our Ising DMRG code as it is. J1-J2 and t-J need the spin-symmetric one |

Rank 1 opens a family we had never entered. The gains per hour of ranks 1 to 3 are close, and rank 1 comes first because it is the surest and the easiest to score.

## Why these looked beatable

Written on 2026-12-23 before the work. Kept for the reasons and the sources.

### Q-14: unpolarized cubes, 3D

The values to beat come from [Kwon, Ceperley and Martin (1998)](library/papers/kwon-1998.md): Slater-Jastrow states without backflow.

| Sibling cell of ours | Below the 1998 value | Relative |
|---|---:|---:|
| 66 electrons, rs 1 / 5 / 10 / 20 | 2,764 / 657 / 588 / 142 µHa/e | 0.48% / 0.87% / 1.10% / 0.45% |
| 114 electrons, rs 20 | 136 µHa/e | 0.43% |
| 162 electrons, rs 10 / 20 | 296 / 164 µHa/e | 0.56% / 0.52% |

Untried: 114 electrons at rs 1, 5, 10; 162 at rs 1, 5; 246 at rs 1, 5, 10, 20. **Started with 114 at rs 10**, which has sibling states on both sides in size and one at rs 20. Two known risks: the kinetic-energy mismatch in large 2D cells at rs 10 (Q-05), and the wrong like-spin contact slope at rs 6 and below (N-08).

### Q-16: polarized squares at rs 75, 2D

The states are in `research/heg2d-rs50/neural/HEG2D-expansion/models/` on `heg-periodic-fields`. Measured on our own chains, before the cap:

| Electrons | To beat | Ours, uncapped | Difference |
|---:|---:|---:|---:|
| 57 | -13,427.5 ± 0.5 | -13,471.2 ± 0.5 | 43.7 ± 0.7 µHa/e |
| 69 | -13,430.5 ± 0.5 | -13,459.3 ± 0.6 | 28.8 ± 0.8 µHa/e |
| 113 | -13,424.5 ± 0.5 | -13,443.1 ± 0.7 | 18.6 ± 0.9 µHa/e |

At 57 electrons the fixed-node value is -13,473.5, so that state is already close to it. These were withdrawn with the rest of F-056. The later cap (E-089) left ordinary samples unchanged and is in our 37-electron entry ([#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22)). It has since been applied to all three, and they are entered (see above). The next rows after them are 113 electrons at rs 40 and 114 at rs 1.

### Q-15: fcc fluids, 3D

The values to beat are from the supplement of [Azadi and Drummond (2022)](library/papers/azadi-2022.md). The leaderboard records them as plain Slater-Jastrow at zero twist, confirmed by an author. The gap to their own diffusion Monte Carlo is 26 to 136 µHa/e, with a median of 60. We expect to win a third to two thirds of it, because our 64-electron crystals won 21% to 35% of theirs, and the paper finds that backflow matters more in the fluid.

The largest gaps are the partly polarized cells: 136 electrons (85 up, 51 down) at rs 30, with 136 µHa/e, and 232 electrons (145 up, 87 down) at rs 30 and 40, with 124 and 120. **Start with 130 electrons, unpolarized, rs 50** (gap 68), because it needs only the new cell shape. One state should then carry across densities. That is our inference: we have only moved states between densities in cubes and squares.

### Q-17: stretched hydrogen chains

Ten hydrogen atoms 10 or 15 bohr apart are almost ten free atoms, with energy -0.5 each. The published neural network ([Pfau and others, 2020](library/papers/pfau-2020.md)) stopped short of that.

| Atoms, spacing | To beat | Free 1s atoms, one million samples |
|---|---:|---:|
| 10, 10 bohr | -0.499980(2) | -0.4999996(9) |
| 10, 15 bohr | -0.499989(1) | -0.5000001(2) |
| 8, 10 bohr | -0.499985(3) | -0.5000019(9) |
| 8, 15 bohr | -0.499993(2) | -0.5000000(3) |
| 6, 10 bohr | -0.499991(2) | -0.4999997(11) |
| 6, 15 bohr | -0.499990(1) | -0.5000001(3) |
| 4, 10 bohr | -0.4999977(6) | -0.5000002(12) |
| 4, 15 bohr | -0.4999991(2) | -0.4999996(3) |

The right column is our own sampling, not a verifier run. It leaves out antisymmetry, whose effect at these distances is far below the error. The verifier starts its chains with alternating spins, which is the pattern this state needs. Six rows clear the 2-sigma rule at its budget. The 4-atom rows need a pair term for the mutual polarization of the atoms, which also cuts the noise. Say plainly in any entry that this is a simple limit and not a discovery.

### Q-18: large kagome cells

The values to beat, about -0.4287, are projected Dirac spin-liquid states with almost no parameters. One Lanczos step on that state is published for smaller cells ([Iqbal, Poilblanc and Becca, 2014](library/papers/iqbal-2014.md)):

| Sites | No step | One step | Gain |
|---:|---:|---:|---:|
| 108 | -0.428767 | -0.434103 | 0.0053 |
| 192 | -0.428675 | -0.433448 | 0.0048 |
| 432 | -0.428656 | -0.432519 | 0.0039 |
| 972 | | | 0.0027 to 0.0030 (our extrapolation) |
| 1,200 | | | 0.0023 to 0.0028 (our extrapolation) |
| 1,728 | | | 0.0018 to 0.0025 (our extrapolation) |
| 2,352 | | | 0.0015 to 0.0022 (our extrapolation) |

There is almost nothing to train: the state has no parameters, and the step has one. Our t-J entry ([#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109)) already computes H² acting on a paired determinant. It would need kagome bonds, no holes and plain determinants. That transfer is untested. **Settle scoring time first:** the verifier asks for the amplitude of every connected configuration, and each needs its own local energy. If the 972-site cell doesn't fit in the 4 GPU-hours, stop. Neural states up to 768 sites reach -0.4352, so someone with a GPU could take these rows too.

### Q-19: open-edge lattices with DMRG

The verifier contracts these states exactly, so there are no error bars and no convergence checks to fail. Several listed values were made in about 1 to 3 core-hours on a 4-core cloud machine like ours, at bond dimension 400 to 600.

**Keep full spin symmetry.** The rival's records use DMRG that keeps whole spin multiplets, with the public block2 library. Its bond dimension of 450 to 600 equals about 2,000 in the ordinary count. Our short runs on this 4-core machine:

| Lattice | To beat | Ordinary DMRG (TeNPy) | Spin-symmetric DMRG (block2) |
|---|---:|---|---|
| J1-J2 8x8, J2 = 0.5 | -0.4837461 | -0.482907 at 500, 8 min | **-0.4838376** at 1,000, 20 min |
| J1-J2 8x8, J2 = 0.8 | -0.5048167 | not run | **-0.5054641** at 1,000, 23 min |
| J1-J2 12x12, J2 = 0.3 | -0.538843 | -0.531998 at 500, 26 min | -0.537340 at 600, 30 min |
| t-J 8x8, 8 holes | -0.61212 | -0.601771 at 500, 11 min | -0.604526 at 600, 14 min |
| Triangular 10x10 | -0.514767 | -0.507761 at 500, 15 min | not run |

Energies are per site and times are total core time. **Both 8x8 runs pass the value to beat,** by 0.000092 and 0.00065. They are tests, not entries: the states weren't saved, and the verifier hasn't contracted them. Our script gives -0.564367 on the 4x4 t-J lattice with 2 holes (exact: -0.56436) and -0.574325 on the 4x4 Heisenberg lattice (exact: -0.574325). With J2 = 0.5 it matches our own exact diagonalization of 4x4, -0.4690973. The script is in the [log](log/2026-12-23-Q-19-probes-Claude.md).

The nine rows for rank 1 are 8x8 at J2 = 0.2, 0.5 and 0.8, 10x10 at 0.2, 0.6, 0.7 and 0.8, and 12x12 at 0.6 and 0.7. At J2 = 0.2 there is probably little left to win.

**The verifier sets a ceiling.** By default it refuses a contraction above 2,000 Tflop. A state with M multiplets becomes 3.3 to 4.4 times wider when expanded, so by the formula in the verifier's README the ceiling is about 1,200 multiplets on 8x8, 1,000 on 10x10 and 800 on 12x12 (our estimate). Go wider only if the maintainers raise it.

What to expect:

- **Ising, 16 rows.** The code exists ([#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) to [#164](https://github.com/quantum-many-body-leaderboard/open-problems/pull/164)) and won 0.0003% to 0.007% at about 7 to 9 core-hours on 11x11. **Tried since:** 11x11 is done, and at 21x21 DMRG stays above the listed value (F-158).
- **J1-J2, 12x12 at J2 = 0.2, 0.3 and 0.4.** At J2 = 0.3 the test was 0.28% short with 600 multiplets and still dropping fast. We expect it to pass only at 1,500 to 2,000 (our estimate), which is above the verifier's default ceiling.
- **t-J, 8x8, 8x10 and 8x12.** The same rival method beat the same paper by 0.28% on 4x8 and 0.38% on 6x8. The advantage shrinks as the lattice gets wider: on 8x8 our test was still 1.2% short with 600 multiplets.
- **12x12 t-J and 12x12 J1-J2 near J2 = 0.5.** Too wide for this method on a CPU, in our judgement.

## Later, or not at all

- **Crystals in 3D, 64 to 512 electrons, 20 rows.** Same code as our four 64-electron entries. Gains there were 0.07% to 0.18%. Go for 64 electrons at rs 125 first. At rs 100, polarized, backflow is already in the value to beat.
- **30-atom hydrogen chains in free space, 10 rows. Claimed** ([X-hchain-free-space](claims/X-hchain-free-space.md)). The values to beat are Slater-Jastrow states without backflow, 0.23% to 0.84% above diffusion Monte Carlo, so the electron-gas recipe should carry over (untested). It needs orbitals and electron-nucleus terms we don't have. The verifier already warns about slow mixing at 30 atoms.
- **70- and 102-atom chains in STO-6G, 8 rows with no value listed. Claimed** ([X-hchain-mps-long](claims/X-hchain-mps-long.md)). A spin-broken Hartree-Fock determinant is a valid first entry and takes seconds: -0.49279 at 70 atoms and 2.8 bohr. It is a weak foothold.
- **16-atom chain in STO-3G. Claimed, and a rival opened [#196](https://github.com/quantum-many-body-leaderboard/open-problems/pull/196) at -0.5254558.** The value to beat is a quantum-circuit result, -0.525227 per atom. CCSD(T) gives -0.525418, so an exact state should win about 0.0002. The state would be a table or a matrix product state behind an amplitude function.
- **Open triangular lattices, 100 to 256 sites.** The largest headroom we found, roughly 1% (our estimate from energy against variance). DMRG already used bond dimension 3,000 to 4,096 there, so it takes a neural state and a GPU.

## Parked or closed

- **Needs a GPU, 110 rows:** periodic J1-J2, Shastry-Sutherland, triangular, honeycomb, smaller kagome and the large open squares. The entries that hold records there used 1.5 to 5.5 hours on one large GPU per row.
- **Can't be won today, 60 rows:** hydrogen chains with more than 128 orbitals. The verifier takes only a single determinant there. In 30 of them the value to beat is already the best such determinant we know of, and in the other 30 it is a correlated state.
- **Can't be scored today, 15 rows:** free-space hydrogen chains of 50 atoms or more. The verifier's own notes say its sampler fails there even for a correct state.

## A correction for our own hydrogen entries

F-136 said that breaking spin symmetry gives nothing on the 22-atom chains. **That was wrong, and the row now says so.** A recheck from an alternating-spin start finds determinants that are 0.0254 per atom lower at 2.8 bohr, 0.0020 at 1.8 and 0.0001 at 1.4, and nothing at 1.0 ([log](log/2026-12-23-F-136-recheck-Claude.md)). [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) still holds the older ones. Claim [O-43](claims/O-43.md) is building correlated states for the same four chains, which should be lower still.

## Limits of this check

- Our margins are our own measurements, not official ones. Only the matrix product states and the entries marked "passed" in [RESULTS.md](RESULTS.md) went through full runs of the official code.
- Scoring costs are not in the table. On CPU, a full two-seed run of a 57-electron 2D state would take many hours, and more than that in 3D.
- We read the kagome paper through an AI reader and checked its numbers against the leaderboard's rows. The hydrogen network paper wasn't opened: its values come from the leaderboard.
- Pull requests were read from their files. Whether each is open was read from the repository's git references on 2026-12-24, not from its page.
