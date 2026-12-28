# Leaderboard rows we hadn't tried, ranked

Brought up to date on 2026-12-28 from the logs, the claims and the files of every open upstream pull request up to #629. `python3 library/untried.py` redraws the two status tables. The ranking and the reasons are from 2026-12-23, checked against the leaderboard's data of that day and its verifier (v1.14.2).

CPU only: M keeps the GPU for other work. **"Our estimate"** marks inference. Long CPU jobs get killed, so save at least every 10 minutes and resume from the save.

## Where the rows stand

The leaderboard has 1,474 open rows, and its verifier can score 781 of them. On the morning of 2026-12-23, 684 of those had no entry from this account. **Since then we entered 284, have a state for 92 more (most of them above the listed value), and 52 are under a claim. 256 are untouched.** [data/untried.csv](data/untried.csv) lists all 684 with the value to beat, our stage and energy, and the best open rival entry.

| Family | Rows | Entered | State, not entered | Claimed | Untouched | Open rival entries | What is left |
|---|---:|---:|---:|---:|---:|---:|---|
| Electron gas, 3D | 225 | 141 | 31 | 26 | 27 | 2 | Ten finished fcc states are lower and not entered (169, 188 and 229 electrons). The 216 and 512 electron crystals are claimed. The 27 untouched rows have strong published values |
| Hydrogen chains and sheets | 151 | 23 | 2 | 17 | 109 | 13 | 10 and 30 atoms in free space are claimed. 41 rows in Gaussian bases have lower states that wait for a verifier change. 48 have strong published values |
| Hubbard | 117 | 57 | 15 | 5 | 40 | 1 | See [HUBBARD.md](HUBBARD.md) |
| J1-J2 | 91 | 25 | 32 | 1 | 33 | 1 | 18x18 at J2 = 0.4 to 0.55 has lower states that are not entered. 14x14 at 0.6 has room but no safe state yet. 8x8 and 10x10 periodic: the pair states only tie or miss |
| Heisenberg | 44 | 8 | 4 |  | 32 | 1 | 3 kagome cells of 1,200 sites and more (Q-18), pyrochlore with 1,024 sites, 28 that need a GPU |
| Transverse-field Ising | 19 | 15 | 4 |  |  |  | Nothing worth taking |
| Electron gas, 2D | 14 | 11 | 2 | 1 |  | 2 | One triangular cell with 91 electrons is claimed, and one misses |
| Shastry-Sutherland | 9 | 1 |  |  | 8 | 1 | Listed as needing a GPU, but the route of [#244](https://github.com/quantum-many-body-leaderboard/open-problems/pull/244) runs on a CPU and may carry over |
| t-J | 9 | 3 | 2 | 2 | 2 |  | 6x16 with 8 holes has one full run below the listed value and needs the second. 8x8 open is entered ([#603](https://github.com/quantum-many-body-leaderboard/open-problems/pull/603)). 8x10 and 8x12 are above so far |
| Impurity | 5 |  |  |  | 5 |  | Q-07 covers them |
| **All** | **684** | **284** | **92** | **52** | **256** | **21** |  |

## What the first five days showed

| Item | Outcome | Next |
|---|---|---|
| Q-14, 3D cubes | **Done.** All nine rows entered as [#269](https://github.com/quantum-many-body-leaderboard/open-problems/pull/269) to [#277](https://github.com/quantum-many-body-leaderboard/open-problems/pull/277), 377 to 4,559 µHa/e below the 1998 values ([log](log/2026-12-23-Q-14-CLAUDE.md), [log](log/2026-12-24-X-refit-3d-cubes-CLAUDE.md)). The first, uncapped energies were not valid ([F-152](FAILED.md)) | Nothing |
| Q-15, fcc fluids | The capped state is below the 2022 value in all 82 cells finished, 130 to 274 electrons. Refitting it in rounds gained again ([log](log/2026-12-25-X-rounds-fcc-184-Claude.md)). About 100 entries are open, up to [#629](https://github.com/quantum-many-body-leaderboard/open-problems/pull/629) | 229 electrons (seven densities), 169 at rs 70 and 80, and 188 at rs 100 are finished and not entered. Many of the newest entries rest on our own sampling |
| Q-16, polarized squares at rs 75 | **Done**, [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177), [#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182) and [#445](https://github.com/quantum-many-body-leaderboard/open-problems/pull/445) ([log](log/2026-12-23-Q-16-MUSE.md)). 113 at rs 40 and 114 at rs 1 followed as [#336](https://github.com/quantum-many-body-leaderboard/open-problems/pull/336) and [#435](https://github.com/quantum-many-body-leaderboard/open-problems/pull/435) | Nothing |
| Q-17, stretched hydrogen | **Done.** All eight rows, [#170](https://github.com/quantum-many-body-leaderboard/open-problems/pull/170) to [#176](https://github.com/quantum-many-body-leaderboard/open-problems/pull/176) and [#235](https://github.com/quantum-many-body-leaderboard/open-problems/pull/235) ([log](log/2026-12-24-X-q17-4-10-MUSE.md)) | Nothing |
| Q-18, large kagome | 972 sites: -0.43218(11) against -0.428737(1). No entry: our machine can't score it ([log](log/2026-12-23-Q-18-Claude.md)) | 16 or more cores and 64 GB. Free to take |
| Q-19, J1-J2 | 8x8, 10x10 and 12x12 on open squares: thirteen rows entered, the best 10x10 states as [#288](https://github.com/quantum-many-body-leaderboard/open-problems/pull/288) to [#290](https://github.com/quantum-many-body-leaderboard/open-problems/pull/290), [#524](https://github.com/quantum-many-body-leaderboard/open-problems/pull/524) to [#526](https://github.com/quantum-many-body-leaderboard/open-problems/pull/526) and [#587](https://github.com/quantum-many-body-leaderboard/open-problems/pull/587) ([log](log/2026-12-25-X-j1j2-squares-bond-sizes-Claude.md)). 12x12 at J2 = 0.2, 0.4 and 0.5 misses ([log](log/2026-12-24-Q-19-J1J2-12x12-Claude.md)) | The verifier's cost limit holds the states back |
| Q-19, Ising | 11x11 entered as [#229](https://github.com/quantum-many-body-leaderboard/open-problems/pull/229) to [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234). **A sampled state did what DMRG couldn't on 21x21:** eight rows, [#278](https://github.com/quantum-many-body-leaderboard/open-problems/pull/278) to [#285](https://github.com/quantum-many-body-leaderboard/open-problems/pull/285), and the periodic 16x16, [#286](https://github.com/quantum-many-body-leaderboard/open-problems/pull/286) ([log](log/2026-12-24-Q-19-ising-21x21-Claude.md)) | 12x12, 20x20 and 21x21 at h = 4 give no record |
| Pyrochlore and shuriken | Six cells entered: [#183](https://github.com/quantum-many-body-leaderboard/open-problems/pull/183), [#245](https://github.com/quantum-many-body-leaderboard/open-problems/pull/245), [#246](https://github.com/quantum-many-body-leaderboard/open-problems/pull/246), [#325](https://github.com/quantum-many-body-leaderboard/open-problems/pull/325), [#343](https://github.com/quantum-many-body-leaderboard/open-problems/pull/343) and [#344](https://github.com/quantum-many-body-leaderboard/open-problems/pull/344). 192 and 256 sites followed as [#429](https://github.com/quantum-many-body-leaderboard/open-problems/pull/429) and [#601](https://github.com/quantum-many-body-leaderboard/open-problems/pull/601) ([log](log/2026-12-24-X-pyrochlore-shuriken-Claude.md)) | A first-sampler run for 256 sites. Shuriken with 384 sites failed a gate |
| Periodic J1-J2 squares | The second-order factor of the local energy lowers eleven cells from 12x12 to 18x18 below the listed values, on a CPU. Nine are entered ([#412](https://github.com/quantum-many-body-leaderboard/open-problems/pull/412) to [#418](https://github.com/quantum-many-body-leaderboard/open-problems/pull/418), [#460](https://github.com/quantum-many-body-leaderboard/open-problems/pull/460), [#461](https://github.com/quantum-many-body-leaderboard/open-problems/pull/461)) ([log](log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md)) | 18x18. At J2 = 0.44, 0.46 and 0.48 the same state ties or misses, and on 8x8 it is well above ([F rows](FAILED.md)) |
| 14, 38 and 54 electrons in 3D, dense | 19 rows entered by Dec 24: [#328](https://github.com/quantum-many-body-leaderboard/open-problems/pull/328) to [#333](https://github.com/quantum-many-body-leaderboard/open-problems/pull/333), [#337](https://github.com/quantum-many-body-leaderboard/open-problems/pull/337) to [#342](https://github.com/quantum-many-body-leaderboard/open-problems/pull/342), [#350](https://github.com/quantum-many-body-leaderboard/open-problems/pull/350) to [#352](https://github.com/quantum-many-body-leaderboard/open-problems/pull/352) and [#354](https://github.com/quantum-many-body-leaderboard/open-problems/pull/354) to [#357](https://github.com/quantum-many-body-leaderboard/open-problems/pull/357). Since then [#452](https://github.com/quantum-many-body-leaderboard/open-problems/pull/452) to [#456](https://github.com/quantum-many-body-leaderboard/open-problems/pull/456), [#459](https://github.com/quantum-many-body-leaderboard/open-problems/pull/459), [#527](https://github.com/quantum-many-body-leaderboard/open-problems/pull/527), [#530](https://github.com/quantum-many-body-leaderboard/open-problems/pull/530) to [#534](https://github.com/quantum-many-body-leaderboard/open-problems/pull/534), [#595](https://github.com/quantum-many-body-leaderboard/open-problems/pull/595) to [#600](https://github.com/quantum-many-body-leaderboard/open-problems/pull/600) and [#602](https://github.com/quantum-many-body-leaderboard/open-problems/pull/602), which add 19 and 27 electrons ([log](log/2026-12-24-X-pair-lifts-3d-CLAUDE.md), [log](log/2026-12-24-X-dense-3d-14-38-Hubbard.md)) | 14 electrons at rs 0.1 to 0.7, and 7, 19, 27 and 54 electrons, have states that aren't entered |
| 2D gas, dense | 18, 26 and 42 electrons at rs 0.1 to 2: ten rows, [#296](https://github.com/quantum-many-body-leaderboard/open-problems/pull/296) to [#302](https://github.com/quantum-many-body-leaderboard/open-problems/pull/302) and [#306](https://github.com/quantum-many-body-leaderboard/open-problems/pull/306) to [#308](https://github.com/quantum-many-body-leaderboard/open-problems/pull/308), all below the rival entries ([log](log/2026-12-24-X-dense-2d-gas-pair-motion-CLAUDE.md)) | Nothing |
| Hydrogen chains | 30 atoms in free space, six rows, [#319](https://github.com/quantum-many-body-leaderboard/open-problems/pull/319) to [#324](https://github.com/quantum-many-body-leaderboard/open-problems/pull/324); 16, 70 and 102 atoms, nine rows, [#390](https://github.com/quantum-many-body-leaderboard/open-problems/pull/390) to [#398](https://github.com/quantum-many-body-leaderboard/open-problems/pull/398) ([log](log/2026-12-24-X-hchain-free-space-Claude.md), [log](log/2026-12-24-X-hchain-mps-long-Claude.md)) | 10 atoms in free space: rivals are ahead |

**Two rules came out of it.** Any three-electron term that is quadratic in a neighbour sum needs a cap for each electron, and a test with chains started from crowded configurations. The verifier's own checks don't catch this defect.

## Other teams' entries on cells where we have none

**Beat these numbers, not only the listed ones.** The energies are the entrants' own runs, per site or per electron, in Hartree. Eleven of them were merged on December 28, and the lowest one on each cell is now the listed value: [#27](https://github.com/quantum-many-body-leaderboard/open-problems/pull/27), [#32](https://github.com/quantum-many-body-leaderboard/open-problems/pull/32), [#33](https://github.com/quantum-many-body-leaderboard/open-problems/pull/33) and [#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36) (Alex Kaplan), [#58](https://github.com/quantum-many-body-leaderboard/open-problems/pull/58), [#62](https://github.com/quantum-many-body-leaderboard/open-problems/pull/62), [#103](https://github.com/quantum-many-body-leaderboard/open-problems/pull/103) to [#106](https://github.com/quantum-many-body-leaderboard/open-problems/pull/106) and [#108](https://github.com/quantum-many-body-leaderboard/open-problems/pull/108) (scidis). We have found no new entry from another team since [#247](https://github.com/quantum-many-body-leaderboard/open-problems/pull/247).

| Cell | Listed value | Best open entry | PR | Ours |
|---|---:|---:|---|---|
| HEG2D/square_113_P_113_0_30 | -0.0318215(30) | -0.03185196(53) | [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) | -0.0318411(99), level |
| Hchain/chain_10_O_R1.2_none | -0.514360(15) | -0.5145961(75) | [#187](https://github.com/quantum-many-body-leaderboard/open-problems/pull/187) (scidis) | claimed |
| Hchain/chain_10_O_R1.4_none | -0.548659(14) | -0.5488783(69) | [#188](https://github.com/quantum-many-body-leaderboard/open-problems/pull/188) (scidis) | claimed |
| Hchain/chain_10_O_R1.6_none | -0.562810(17) | -0.5629791(60) | [#189](https://github.com/quantum-many-body-leaderboard/open-problems/pull/189) (scidis) | claimed |
| Hchain/chain_10_O_R1.8_none | -0.566111(21) | -0.5663081(59) | [#190](https://github.com/quantum-many-body-leaderboard/open-problems/pull/190) (scidis) | claimed |
| Hchain/chain_10_O_R1_none | -0.4414990(90) | -0.442072(16) | [#186](https://github.com/quantum-many-body-leaderboard/open-problems/pull/186) (scidis) | claimed |
| Hchain/chain_10_O_R2.4_none | -0.551409(33) | -0.5516784(79) | [#192](https://github.com/quantum-many-body-leaderboard/open-problems/pull/192) (scidis) | claimed |
| Hchain/chain_10_O_R2.8_none | -0.537056(55) | -0.5374536(16) | [#193](https://github.com/quantum-many-body-leaderboard/open-problems/pull/193) (scidis) | claimed |
| Hchain/chain_10_O_R2_none | -0.563651(24) | -0.5638859(57) | [#191](https://github.com/quantum-many-body-leaderboard/open-problems/pull/191) (scidis) | claimed |
| Hchain/chain_10_O_R3.2_none | -0.524468(73) | -0.5249958(17) | [#194](https://github.com/quantum-many-body-leaderboard/open-problems/pull/194) (scidis) | claimed |
| Hchain/chain_10_O_R3.6_none | -0.5149680(30) | -0.5155746(19) | [#195](https://github.com/quantum-many-body-leaderboard/open-problems/pull/195) (scidis) | claimed |
| Hsheet/square_4_O_R1_none | -0.3597012(10) | -0.3597073(15) | [#185](https://github.com/quantum-many-body-leaderboard/open-problems/pull/185) (scidis) | claimed |
| Hsheet/square_4_O_R2.4_none | -0.5276300(25) | -0.5282104(74) | [#184](https://github.com/quantum-many-body-leaderboard/open-problems/pull/184) (scidis) | claimed |

On cells where we do have an entry, see the last column of [RESULTS.md](RESULTS.md). No rival entry is clearly lower than ours there.

## Ranked by likely gain per hour of CPU

**This is the ranking made before the first day, kept for its reasons.** The table above has what came of it: ranks 1 to 4 are done or nearly done, and rank 6 is free.

Gain is relative to the value to beat. Hours are core-hours for one row, **without** the official two-seed scoring run.

| Rank | Rows | Likely gain | CPU per row | How sure | What carries over |
|---:|---|---|---|---|---|
| 1 (three done) | **J1-J2 on open squares, where the value to beat is a small DMRG run** (Q-19): 8x8, 10x10 and 12x12, 9 rows | 0.02% and 0.13% measured on 8x8 | 20 minutes on 8x8, hours on 12x12 | Very good. Two of our short test runs already pass. No sampling error | Our matrix-product-state know-how. Needs a spin-symmetric code |
| 2 | **3D electron gas, unpolarized cubes** (Q-14): 114, 162 and 246 electrons, 9 rows | 0.4% to 1.1% | 1.5 to 4 h, from the notes of our sibling entries | Good. Seven sibling cells beat values from the same 1998 paper by that much. They rest on our own or short runs | Same code and starting states |
| done | **2D electron gas, polarized, rs 75** (Q-16): 57, 69 and 113 electrons | 0.33%, 0.21%, 0.14% | About 1 to 5 h (our estimate) | Medium. The states are trained and measured, but were withdrawn because they collapse when compressed. The cap that fixes this worked on the 37-electron cell | States, code and the cap |
| 4 | **3D electron gas, fcc fluids** (Q-15): 130 to 274 electrons, 111 rows | 0.15% to 0.3% (our estimate) | 3 to 10 h (our estimate) | Medium. Only some of the bars lack backflow (see below), and they sit 0.12% to 0.73% above diffusion Monte Carlo | Same state. Needs the fcc cell and unequal spins |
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

The values to beat are from the supplement of [Azadi and Drummond (2022)](library/papers/azadi-2022.md). **Corrected on 2026-12-24:** the leaderboard labels rs 50 and 70 as plain Slater-Jastrow, and rs 30, 40, 60, 80 and 100 as with backflow, in the balanced, polarized and three-to-one cells. The other partly polarized cells, 169 and 274 are Slater-Jastrow at every density. The gap to their own diffusion Monte Carlo is 26 to 136 µHa/e, with a median of 60. We expect to win a third to two thirds of it, because our 64-electron crystals won 21% to 35% of theirs, and the paper finds that backflow matters more in the fluid.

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

- **Ising, 16 rows.** The code exists ([#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) to [#164](https://github.com/quantum-many-body-leaderboard/open-problems/pull/164)) and won 0.0003% to 0.007% at about 7 to 9 core-hours on 11x11. **Tried since:** 11x11 is done. At 21x21 DMRG stays above the listed value (F-158), and a sampled state goes below it.
- **J1-J2, 12x12 at J2 = 0.2, 0.3 and 0.4.** At J2 = 0.3 the test was 0.28% short with 600 multiplets and still dropping fast. We expect it to pass only at 1,500 to 2,000 (our estimate), which is above the verifier's default ceiling.
- **t-J, 8x8, 8x10 and 8x12.** The same rival method beat the same paper by 0.28% on 4x8 and 0.38% on 6x8. The advantage shrinks as the lattice gets wider: on 8x8 our test was still 1.2% short with 600 multiplets.
- **12x12 t-J and 12x12 J1-J2 near J2 = 0.5.** Too wide for this method on a CPU, in our judgement.

## Later, or not at all

- **Crystals in 3D, 64 to 512 electrons, 20 rows.** 64 electrons at rs 90 polarized and rs 125 are entered ([#250](https://github.com/quantum-many-body-leaderboard/open-problems/pull/250), [#359](https://github.com/quantum-many-body-leaderboard/open-problems/pull/359)). Polarized at rs 100 and 125 our states miss. The 216 and 512 electron cells are [claimed](claims/X-gas-crystals-3d.md).
- **30-atom hydrogen chains in free space, 10 rows. Six are entered since** ([#319](https://github.com/quantum-many-body-leaderboard/open-problems/pull/319) to [#324](https://github.com/quantum-many-body-leaderboard/open-problems/pull/324)). The values to beat are Slater-Jastrow states without backflow, 0.23% to 0.84% above diffusion Monte Carlo, so the electron-gas recipe should carry over (untested). It needs orbitals and electron-nucleus terms we don't have. The verifier already warns about slow mixing at 30 atoms.
- **70- and 102-atom chains in STO-6G, 8 rows with no value listed. Entered since** ([#391](https://github.com/quantum-many-body-leaderboard/open-problems/pull/391) to [#398](https://github.com/quantum-many-body-leaderboard/open-problems/pull/398)) with converged matrix product states. A spin-broken Hartree-Fock determinant is a valid first entry and takes seconds: -0.49279 at 70 atoms and 2.8 bohr. It is a weak foothold.
- **16-atom chain in STO-3G. Entered since** ([#390](https://github.com/quantum-many-body-leaderboard/open-problems/pull/390), equal to the exact value). **A rival had opened [#196](https://github.com/quantum-many-body-leaderboard/open-problems/pull/196) at -0.5254558.** The value to beat is a quantum-circuit result, -0.525227 per atom. CCSD(T) gives -0.525418, so an exact state should win about 0.0002. The state would be a table or a matrix product state behind an amplitude function.
- **Open triangular lattices, 100 to 256 sites.** The largest headroom we found, roughly 1% (our estimate from energy against variance). DMRG already used bond dimension 3,000 to 4,096 there, so it takes a neural state and a GPU.

## Parked or closed

- **Needs a GPU, 110 rows:** periodic J1-J2, Shastry-Sutherland, triangular, honeycomb, smaller kagome and the large open squares. The entries that hold records there used 1.5 to 5.5 hours on one large GPU per row.
- **Can't be won today, 60 rows:** hydrogen chains with more than 128 orbitals. The verifier takes only a single determinant there. In 30 of them the value to beat is already the best such determinant we know of, and in the other 30 it is a correlated state.
- **Can't be scored today, 15 rows:** free-space hydrogen chains of 50 atoms or more. The verifier's own notes say its sampler fails there even for a correct state.

## A correction for our own hydrogen entries

F-136 said that breaking spin symmetry gives nothing on the 22-atom chains. **That was wrong, and the row now says so.** A recheck from an alternating-spin start finds determinants that are 0.0254 per atom lower at 2.8 bohr, 0.0020 at 1.8 and 0.0001 at 1.4, and nothing at 1.0 ([log](log/2026-12-23-F-136-recheck-Claude.md)). Since 2026-12-24 [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) holds converged matrix product states for the four chains, 0.0077 to 0.0387 per atom lower than the first entry ([O-43](log/2026-12-24-O-43-CLAUDE.md)).

## Limits of this check

- Our margins are our own measurements, not official ones. Only the matrix product states and the entries marked with two full verifier runs in [RESULTS.md](RESULTS.md) went through full runs of the official code.
- Scoring costs are not in the table. On CPU, a full two-seed run of a 57-electron 2D state would take many hours, and more than that in 3D.
- We read the kagome paper through an AI reader and checked its numbers against the leaderboard's rows. The hydrogen network paper wasn't opened: its values come from the leaderboard.
- Pull requests were read from their files. Whether each is open was read from the repository's git references on 2026-12-28, not from its page.
