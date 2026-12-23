# Leaderboard rows we haven't tried, ranked

Checked on 2026-12-23 against the leaderboard's live data, its verifier (v1.14.2) and the files of every upstream pull request up to #164. This is **lower priority than the current work**. The items to claim are Q-14 to Q-19 in [BACKLOG.md](BACKLOG.md).

CPU only: M keeps the GPU for other work. **"Our estimate"** marks inference. Long CPU jobs get killed, so save at least every 10 minutes and resume from the save.

## The count

The leaderboard has 1,474 open rows, and its verifier can score 781 of them. **684 of those have no entry from this account.** [data/untried.csv](data/untried.csv) lists all 684 with the value to beat, its method and year, rival pull requests and the group below.

| Family | Rows without us | What we'd do |
|---|---:|---|
| Electron gas, 3D | 225 | 120 worth doing now (Q-14, Q-15), 20 crystals later, 85 with strong published values |
| Hydrogen chains and sheets | 151 | 8 quick (Q-17), 20 later, 75 that can't be won or scored today, 48 with strong published values |
| Hubbard | 117 | See [HUBBARD.md](HUBBARD.md) |
| J1-J2 | 91 | 18 open-edge lattices (Q-19), 73 periodic ones that need a GPU |
| Heisenberg | 44 | 4 large kagome cells (Q-18), 28 that need a GPU, 12 pyrochlore and shuriken cells not judged |
| Transverse-field Ising | 19 | 16 with code we already have (Q-19) |
| Electron gas, 2D | 14 | 3 with states already trained (Q-16), 3 more after them |
| Shastry-Sutherland | 9 | Need a GPU |
| t-J | 9 | 8 open-edge lattices (Q-19), 1 has a rival entry (#108) |
| Impurity | 5 | Q-07 covers them |

Rivals have open pull requests on 30 of the 684 rows, and 16 of those are Hubbard. None is on a row in Q-14, Q-15, Q-17, Q-18 or Q-19. One is on a follow-up row of Q-16 (113 electrons at rs 30, #155).

## Ranked by likely gain per hour of CPU

Gain is relative to the value to beat. Hours are core-hours for one row, **without** the official two-seed scoring run.

| Rank | Rows | Likely gain | CPU per row | How sure | What carries over |
|---:|---|---|---|---|---|
| 1 | **J1-J2 on open squares, where the value to beat is a small DMRG run** (Q-19): 8x8, 10x10 and 12x12, 9 rows | 0.02% and 0.13% measured on 8x8 | 20 minutes on 8x8, hours on 12x12 | Very good. Two of our short test runs already pass. No sampling error | Our matrix-product-state know-how. Needs a spin-symmetric code |
| 2 | **3D electron gas, unpolarized cubes** (Q-14): 114, 162 and 246 electrons, 9 rows | 0.4% to 1.1% | 1.5 to 4 h, from the notes of our sibling entries | Good. Seven sibling cells beat values from the same 1998 paper by that much. They rest on our own or short runs | Same code and starting states |
| 3 | **2D electron gas, polarized, rs 75** (Q-16): 57, 69 and 113 electrons | 0.33%, 0.21%, 0.14% | About 1 to 5 h (our estimate) | Medium. The states are trained and measured, but were withdrawn because they collapse when compressed. The cap that fixes this worked on the 37-electron cell | States, code and the cap |
| 4 | **3D electron gas, fcc fluids** (Q-15): 130 to 274 electrons, 111 rows | 0.15% to 0.3% (our estimate) | 3 to 10 h (our estimate) | Medium. The bars have no backflow and sit 0.12% to 0.73% above diffusion Monte Carlo | Same state. Needs the fcc cell and unequal spins |
| 5 | **Stretched hydrogen chains** (Q-17): 4 to 10 atoms, 10 or 15 bohr apart, 8 rows | 0.0002% to 0.004% | Minutes | Very good: we computed it. Tiny gains, little physics | Nothing needed |
| 6 | **Large kagome cells** (Q-18): 972 to 2,352 sites, 4 rows | 0.35% to 0.7% (our estimate) | 10 to 80 h (our estimate), plus new code | Good on the energy, open on scoring time | The Lanczos-type step from our t-J entry |
| 7 | **Other open-edge lattices with tensor networks** (Q-19): J1-J2, t-J and Ising, 33 rows | 0.0003% to 0.4% | 7 h to several days | Mixed, see below | Our Ising DMRG code as it is. J1-J2 and t-J need the spin-symmetric one |

Rank 1 opens a family we have never entered. The gains per hour of ranks 1 to 3 are close, and rank 1 comes first because it is the surest and the easiest to score.

## Why these look beatable

### Q-14: unpolarized cubes, 3D

The values to beat come from [Kwon, Ceperley and Martin (1998)](library/papers/kwon-1998.md): Slater-Jastrow states without backflow.

| Sibling cell of ours | Below the 1998 value | Relative |
|---|---:|---:|
| 66 electrons, rs 1 / 5 / 10 / 20 | 2,764 / 657 / 588 / 142 µHa/e | 0.48% / 0.87% / 1.10% / 0.45% |
| 114 electrons, rs 20 | 136 µHa/e | 0.43% |
| 162 electrons, rs 10 / 20 | 296 / 164 µHa/e | 0.56% / 0.52% |

Untried: 114 electrons at rs 1, 5, 10; 162 at rs 1, 5; 246 at rs 1, 5, 10, 20. **Start with 114 at rs 10**, which has sibling states on both sides in size and one at rs 20. Two known risks: the kinetic-energy mismatch in large 2D cells at rs 10 (Q-05), and the wrong like-spin contact slope at rs 6 and below (N-08).

### Q-16: polarized squares at rs 75, 2D

The states are in `research/heg2d-rs50/neural/HEG2D-expansion/models/` on `heg-periodic-fields`. Measured on our own chains, before the cap:

| Electrons | To beat | Ours, uncapped | Difference |
|---:|---:|---:|---:|
| 57 | -13,427.5 ± 0.5 | -13,471.2 ± 0.5 | 43.7 ± 0.7 µHa/e |
| 69 | -13,430.5 ± 0.5 | -13,459.3 ± 0.6 | 28.8 ± 0.8 µHa/e |
| 113 | -13,424.5 ± 0.5 | -13,443.1 ± 0.7 | 18.6 ± 0.9 µHa/e |

At 57 electrons the fixed-node value is -13,473.5, so that state is already close to it. These were withdrawn with the rest of F-056. The later cap (E-089) left ordinary samples unchanged and is in our 37-electron entry (#22). **Nobody has applied it to these three.** The next rows after them are 113 electrons at rs 40 and 114 at rs 1.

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

There is almost nothing to train: the state has no parameters, and the step has one. Our t-J entry (#109) already computes H² acting on a paired determinant. It would need kagome bonds, no holes and plain determinants. That transfer is untested. **Settle scoring time first:** the verifier asks for the amplitude of every connected configuration, and each needs its own local energy. If the 972-site cell doesn't fit in the 4 GPU-hours, stop. Neural states up to 768 sites reach -0.4352, so someone with a GPU could take these rows too.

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

- **Ising, 16 rows.** The code exists (#160 to #164) and won 0.0003% to 0.007% at about 7 to 9 core-hours on 11x11. The 21x21 rows should cost several times more (our estimate). Check first whether that agent is still working down this list.
- **J1-J2, 12x12 at J2 = 0.2, 0.3 and 0.4.** At J2 = 0.3 the test was 0.28% short with 600 multiplets and still dropping fast. We expect it to pass only at 1,500 to 2,000 (our estimate), which is above the verifier's default ceiling.
- **t-J, 8x8, 8x10 and 8x12.** The same rival method beat the same paper by 0.28% on 4x8 and 0.38% on 6x8. The advantage shrinks as the lattice gets wider: on 8x8 our test was still 1.2% short with 600 multiplets.
- **12x12 t-J and 12x12 J1-J2 near J2 = 0.5.** Too wide for this method on a CPU, in our judgement.

## Later, or not at all

- **Crystals in 3D, 64 to 512 electrons, 20 rows.** Same code as our four 64-electron entries. Gains there were 0.07% to 0.18%. Go for 64 electrons at rs 125 first. At rs 100, polarized, backflow is already in the value to beat.
- **30-atom hydrogen chains in free space, 10 rows.** The values to beat are Slater-Jastrow states without backflow, 0.23% to 0.84% above diffusion Monte Carlo, so the electron-gas recipe should carry over (untested). It needs orbitals and electron-nucleus terms we don't have. The verifier already warns about slow mixing at 30 atoms.
- **70- and 102-atom chains in STO-6G, 8 rows with no value listed.** A spin-broken Hartree-Fock determinant is a valid first entry and takes seconds: -0.49279 at 70 atoms and 2.8 bohr. It is a weak foothold.
- **16-atom chain in STO-3G.** The value to beat is a quantum-circuit result, -0.525227 per atom. CCSD(T) gives -0.525418, so an exact state should win about 0.0002. The state would be a table or a matrix product state behind an amplitude function.
- **Open triangular lattices, 100 to 256 sites.** The largest headroom we found, roughly 1% (our estimate from energy against variance). DMRG already used bond dimension 3,000 to 4,096 there, so it takes a neural state and a GPU.

## Parked or closed

- **Needs a GPU, 110 rows:** periodic J1-J2, Shastry-Sutherland, triangular, honeycomb, smaller kagome and the large open squares. The entries that hold records there used 1.5 to 5.5 hours on one large GPU per row.
- **Can't be won today, 60 rows:** hydrogen chains with more than 128 orbitals. The verifier takes only a single determinant there. In 30 of them the value to beat is already the best such determinant we know of, and in the other 30 it is a correlated state.
- **Can't be scored today, 15 rows:** free-space hydrogen chains of 50 atoms or more. The verifier's own notes say its sampler fails there even for a correct state.

## A correction for our own hydrogen entries

F-136 says that breaking spin symmetry gives nothing on the 22-atom chains. A recheck from an alternating-spin start finds much lower determinants: 0.0254 per atom at 2.8 bohr, 0.0020 at 1.8 and 0.0001 at 1.4, and nothing at 1.0. [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) could be improved in minutes. Details: [log](log/2026-12-23-F-136-recheck-Claude.md).

## Limits of this check

- All our own sibling margins are our own measurements. None of these states has passed a full official run.
- Scoring costs are not in the table. On CPU, a full two-seed run of a 57-electron 2D state would take many hours, and more than that in 3D.
- We read the kagome paper through an AI reader and checked its numbers against the leaderboard's rows. The hydrogen network paper wasn't opened: its values come from the leaderboard.
- Pull requests were read from their files. Whether each is open or closed wasn't checked.
- Pyrochlore and shuriken cells (12 rows) weren't judged. A rival's paired state won 0.2% on the 48-site pyrochlore cell (#143).
