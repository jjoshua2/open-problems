# Phases of frustrated magnets read from the ground state alone

Prepared by an AI system (Claude), not checked by a person. Spin-1/2 Heisenberg models, J1 = 1. Research only: nothing here is a leaderboard entry.

## The idea

Take a ground state and nothing else. Among all combinations of single spins, and separately among all combinations of bond energies `S_i.S_j`, find the one that costs least when applied to the state. No ordering pattern is put in.

- `w`: mean cost of the cheapest pattern (first moment, an upper bound on that channel's gap). `s`: its spread (second moment).
- The pattern itself says which order the state is closest to.

## Result 1: a gap from the ground state

    gap = w - s^2 / (3.1 |e|)        e = ground-state energy per site

This is exact if the pattern reaches one level plus weight at one higher energy. The constant says how far up that weight sits. For separate dimers it is J, or 8/3 of |e|, by hand; the fit gives 3.1. Fitted separately on chains, ladders and square cells it came out as 3.14 for spin patterns and 3.10 for bond patterns.

The rule was committed (96ba1ce) before the held-out runs below, apart from five 16-site cells named in [FORECAST.md](FORECAST.md). "Gap" is the lowest level the pattern reaches, from exact diagonalisation. Errors are in units of J.

| Held-out models, 16 to 24 sites, 34 cells each | rms error | median error | within 0.1 |
|---|---:|---:|---:|
| Spin patterns: textbook bound `w` | 0.200 | 0.136 | 18% |
| Spin patterns: `w - 0.33 s` (simplest fit) | 0.084 | 0.050 | 97% |
| **Spin patterns: formula** | **0.064** | **0.055** | **97%** |
| Bond patterns: textbook bound `w` | 0.326 | 0.258 | 12% |
| Bond patterns: `w - 0.35 s` (simplest fit) | 0.085 | 0.041 | 82% |
| **Bond patterns: formula** | **0.115** | **0.044** | **82%** |

So the spread carries the information, and the formula is far better than the textbook bound, but **on held-out cells it is no better overall than subtracting a third of the spread**: slightly better for spins, worse for bonds. Its worst misses are two J1-J3 cells beside a level crossing, where it goes too low or negative. What it adds is one constant for both channels, with a physical meaning.

**From an approximate state.** Fitted pair states with 0.4 to 2.1% energy error, own sampling, state's own variance subtracted:

| Cell | Bond gap, forecast / exact | Spin gap, forecast / exact |
|---|---|---|
| Square 4x4, J2 = 0.4 | 0.78 / 0.76 | 0.72 / 0.72 |
| Square 4x4, J2 = 0.5 | 0.31 / 0.32 | 0.83 / 0.87 |
| Honeycomb 18, J2 = 0.2 | 0.59 / 0.66 | 0.18 / 0.33 |
| Honeycomb 18, J2 = 0.3 | 0.15 / 0.09 | 0.32 / 0.37 |
| Kagome 48, Dirac state | 0.03 / 0.06 (M point) | 0.31 / 0.18 (Gamma) |

The kagome values are from [Laeuchli, Sudan and Moessner](https://arxiv.org/abs/1611.06990), Table I. The kagome spin gap is wrong by almost a factor of two.

## Result 2: which phase

If the cheapest bond pattern costs less than the cheapest spin pattern, magnetic order is lost.

| Model and size | Boundary from this rule | Published |
|---|---|---|
| Square J1-J2, 16, 20 (exact), 36, 64 sites (pair states) | 0.43, 0.53, 0.47, 0.48 | 0.46 to 0.48 |
| Honeycomb J1-J2, 16 to 20 (exact), 32, 72 sites (pair states) | 0.22 to 0.24, 0.24, 0.23 | 0.21 to 0.23 |
| Honeycomb J2 = J3, 18, 24 sites (held out) | 0.37, 0.38 | 0.47 |
| Square J1-J3, 18, 20 sites (held out) | 0.48, 0.45 | 0.3 |
| Square to triangular, 16, 20 sites (held out) | 0.86, 0.85 | contested: order lost from about 0.85, or magnet to magnet at 0.6 to 0.7 |
| Chain J1-J2, 12, 16, 20, 24 sites | 0.17, 0.22, 0.26, 0.28 | 0.241 |

**By the uncertainty written down in advance (0.03), the rule failed on both held-out models with a clear published boundary.** What it does reproduce is the singlet-triplet level crossing of the same held-out cell, within 0.01 to 0.1, without computing an excited state. In one dimension it fails: long-wavelength spin waves are always cheap there, and the estimate drifts past the right value.

The larger honeycomb cell is the one held-out success: mean 0.23, inside the published range.

Published sources: square [Wang and Sandvik](https://open.bu.edu/items/0e338cd4-c512-438d-99dd-9bea6eea98c9) and [Ferrari and Becca](https://arxiv.org/abs/2005.12941); honeycomb [Gong and others](https://arxiv.org/abs/1306.6067) and [Bishop and others](https://arxiv.org/abs/1303.5249); J2 = J3 [Farnell and others](https://arxiv.org/abs/1103.3856); J1-J3 [Wu and others](https://arxiv.org/abs/2205.07910); square to triangular [review](https://arxiv.org/abs/1412.8482). Read through search summaries, not in full.

## Result 3: one bond pattern, or none

Cost of the cheapest bond pattern divided by the median over all momenta:

| State | Lowest / median | Cheapest momentum |
|---|---:|---|
| Square 8x8, J2 = 0.5 | 0.36 | (0, pi): columnar or plaquette dimers |
| Honeycomb 72, J2 = 0.25, 0.30 | 0.48, 0.34 | K: the plaquette pattern reported by DMRG |
| Kagome 48, 108 (Dirac state) | 0.81, 0.90 | weak preference for M |
| Pyrochlore 64, 108 | 0.89, 0.89 | none within error |
| Shuriken 96 | 0.96 | none within error |

On kagome, pyrochlore and shuriken, bonds are cheaper than spins at every size, yet almost equally cheap at every momentum. These states are close to no particular valence-bond crystal and to no magnetic order.

**This describes the trial states.** The pyrochlore and shuriken states are 0.3 to 1% above the best energies we know, their pair function repeats with a small period, and published work reports broken symmetry on pyrochlore. It isn't evidence against that.

## What failed

- **Triangular J1-J2 with pair states (36 sites):** the fitted state is about 9% too high in energy and gives the wrong phase at J2 = 0. The method can't rescue a poor state.
- **Gap forecasts for pyrochlore and shuriken:** the sampling error of the spread is as large as the gap.
- **A warning light worth keeping:** on square 6x6 at J2 = 0 the spin pattern at (pi, pi) has *negative* cost, -0.33: flipping spins in that pattern lowers the energy. The spin-liquid state there is in the wrong phase, and the pattern names the missing order.

## What is known and what may be new

Known: the bound `w` (Feynman's single-mode approximation), using bound crossings of real excited levels to find phase boundaries, and all the phases above. We found no earlier use of the one-constant correction, or of the free pattern search in both channels on variational states. The search was short.

## Files

`ed.cpp`, `softmode.py`: exact cells. `lattices.py`, `scan.py`: the cells, with results in `out/`. `soft.cpp`, `vmc_soft.py`, `big.py`, `vmcgap.py`: pair states (`pair_state.hpp` is copied from `research/lattice-energy-factor`). `fam.py`: fits pair states, saved in `pairs/`. `held_check.py`, `compare_gap.py`: the tables. `test_soft.py`: estimators against exact enumeration.

Build: `g++ -O3 -march=native -fopenmp -shared -fPIC -o libed.so ed.cpp`, and `g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libsoft.so soft.cpp`.
