# Frozen transfer on 65 QMBL instances

**December 30 UTC, 2026.** Eighteen local energies clear their listed variational values. Nine appear to cover new ground in this index, all on hydrogen chains. No official records or submissions from this screen.

[65 comparisons](comparison.csv) · [Saved predictions](predictions.jsonl) · [Reference values](targets.csv) · [Source states](sources.npz) · [Study log](../../log/2026-12-30-X-frozen-four-Codex.md)

| Family | Tested | Cleared | New candidates | What changed at evaluation |
|---|---:|---:|---:|---|
| Electron gases | 12 | 6 | 0 | Density at fixed particle number |
| Hubbard | 3 | 0 | 0 | Repulsion from 7.5 to 8 |
| Frustrated magnets | 10 | 0 | 0 | Next-nearest coupling |
| Hydrogen chains | 40 | 12 | 9 | Radial basis at fixed spacing and length |

## What transferred

One source was solved for each geometry or coupling group. All target measurements kept the coefficients fixed. Each family has its own source model. This design tests transfer **within** four physical families. It cannot establish a shared wavefunction across them or a speedup over target training.

This was a prospective screen with partial blinding. The [reservation](https://github.com/jjoshua2/open-problems/commit/4d460675225be7a70547847cade0855c30ca8965) fixed the cases and comparisons. There was prior exposure to some results and methods, including the hydrogen mean-field baselines and the dense gases. We changed the source bond budget for hydrogen after resource problems and used one reduced model throughout. The [65 predictions](https://github.com/jjoshua2/open-problems/commit/7f57eaccdfac089fada835837c6d821a9df75496) were saved before scoring. The source solvers read no reference values. Labels were accessible to the operator. No selection by target energy.

## Hydrogen is the useful lead

Gains in millihartree per atom below the listed Hartree–Fock value. Positive favors the transferred state. No other spacing cleared either basis at either length.

| R (bohr) | H30 QZ | H30 5Z | H50 QZ | H50 5Z |
|---:|---:|---:|---:|---:|
| 2.0 | 0.844 | 1.041 | 0.295 | 0.491 |
| 2.4 | 2.345 | 2.324 | 1.832 | 1.811 |
| 2.8 | 1.371 | 1.298 | 0.916 | 0.843 |

The [earlier large-basis work](https://github.com/jjoshua2/open-problems/tree/3c5f72ed2cdb8d23370643173f0033cdcd7307ec/research/hydrogen-large-basis) had already built unscored H30 QZ states at these three spacings. We exclude all three from the fresh count. The other nine are H30 5Z and H50 QZ and 5Z. These are **six source geometries**, with two highly related target bases per geometry. The published comparison is limited to explicit variational states. More accurate estimates of the ground energy can exist. The large bases are outside the Arena coverage recorded in the [index snapshot](../../data/progress.csv).

[pairs.py](pairs.py) constructs two radial functions per atom from the isolated H one-electron problem in the s part of cc-pVTZ. A restricted Hartree–Fock source supplies occupied orbitals. We complete the space with the leading projected atomic 1s virtual directions, diagonalize position in each half and associate the two orbitals of equal position rank. Each block is a normalized superposition of a doubly occupied first or second orbital. Eight alternating local two-state sweeps optimize this spin singlet product at the source. The bond between blocks has dimension one. This limits inter-pair correlations. Both short and very long spacings missed.

At the target, the orbitals move by individual atomic overlap projection and symmetric orthonormalization only. Higher angular momentum functions carry zero coefficients. The nuclear energy and all Coulomb, exchange and pair hopping terms with nonzero expectation are included. This gives a legitimate variational subspace of each full target basis. The computational evidence is floating point. It is not a rigorous bound certificate.

## Other families

* In the gas, [transfer.js](transfer.js) uses the earlier [finite determinant code](../blind-triples/gas.js). Doubles and triples are made only at the source. Target energy is T/rs² + V/rs in Ha per electron for the same dimensionless coefficients. The triples correction helped 10/12 relative to transferred doubles. It raised the count clearing the threshold from five to six, adding 3D N=14 at rs=0.7. All six are behind our own earlier PR estimates. See [prior gas comparisons](gas-priors.csv).
* [lattice.py](lattice.py) solves each source by SU(2) DMRG, then contracts each target Hamiltonian with the fixed MPS. The closest Hubbard case missed by 0.000746 t/site on the open chain. The 4×8 torus and cylinder missed by 0.09836 and 0.06527 t/site. PO wraps the four-site axis. The 100-spin ring at J2=0.1 missed by 0.000133 per site. The square missed by at least 0.00638. These differences include the quality of the donor MPS. This test does not isolate transfer loss.

## Reproduction

Run in this directory with Python 3.12, NumPy 2.5.3, SciPy 1.18.1, PySCF 2.15.1, block2 0.5.4 and Node 24. Set OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1.

* `python frozen.py` replays all 12 hydrogen gains from [sources.npz](sources.npz) without an electronic structure fit. The archive contains the source orbital maps L, singlet amplitudes x and energy per atom e0, rebuilt by [sources.py](sources.py) after the screen. The replay uses original target radial integrals and a fractional occupation formula with intra-pair corrections. It shares the translation and packing routine with some H50 cases. [Replay results](replay.jsonl).
* `python score.py` reproduces [comparison.csv](comparison.csv) directly. Run in a copy if preserving the original timestamps and outputs. `bash replay.sh` regenerates the entire study including the source solves. [validate.py](validate.py) checks radial symmetry and the pair formula against full CI evaluation of the same H4 state. [crosscheck.py](crosscheck.py) provides an additional direct Coulomb/exchange contraction for H30 at the winning spacings.
* The [QMBL data revision](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/df58aa5389c9e530eb998e64b02c34243039e3dc/data) fixes the lowest unflagged variational total for each ID. Divide by site count and additionally by four for Pauli to S·S. Hydrogen uses Ha/atom, gas Ha/electron, Hubbard t/site, magnets J1/site. A pass requires a decrease exceeding both 1e-7 and twice the published SE. A blank sigma indicates no published SE. The calculations here are deterministic expectations with no Monte Carlo SE. The filter does not account for systematic error or multiple comparisons.
* The `fresh` field excludes relevant earlier states and gas submissions identified in this review. It measures apparent new coverage in this project. It does not establish priority over other researchers.

**Next test.** Independently contract the saved states in a large-basis verifier. For a stricter transfer experiment, keep an entire chain length hidden, including its source Hamiltonian, and test whether a single frozen short-chain model can reproduce the spacing window on it.

## Consistency checks

All 12 saved-state replays agreed with the original energies to 3e-15 Ha/atom. A separate [direct Coulomb and exchange contraction](direct.jsonl) on all six H30 improvements agreed within 7e-15 Ha/atom. Both computations share PySCF and source construction. These are numerical consistency checks, not independent QMBL measurements. Run `python audit.py` to check coverage, gains, prior gas estimates and archived replays. An optional path to the pinned QMBL checkout also checks the targets and unit conversions. The original [index snapshot](https://github.com/jjoshua2/open-problems/blob/fdf9a1fbb98998710d94b1295999a2d3720596a5/data/progress.csv) supplies the gas PR estimates.

## Additional source comparison

The larger source solve on H30 at R=2 was launched before scoring and completed after the main table was frozen. The [six-sweep SU(2) DMRG run](large.py) reached 80 multiplets. It uses the same radial sources, with a more flexible many-body state and a different localization of the valence space. The two targets already passed with the pair source. They count once. These [extra expectations](supplement.jsonl) have source replay and norm checks only. Run `python large.py 30 2` for this separate comparison.

| Target | Ha/atom | Gain vs HF, mHa/atom | Gain vs pair model, mHa/atom |
|---|---:|---:|---:|
| Hchain/chain_30_O_R2_ccpvqz | -0.546763725563 | 8.1403 | 7.2959 |
| Hchain/chain_30_O_R2_ccpv5z | -0.547013209467 | 8.3314 | 7.2906 |

The change in source quality was much more important here than the choice between target bases. This is a one-geometry observation.
