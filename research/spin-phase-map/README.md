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
| Square J1-J3, 18, 20 sites (held out) | 0.48, 0.45 | 0.28 to 0.3 |
| Square to triangular, 16, 20 sites (held out) | 0.86, 0.85 | contested: order lost from about 0.85, or magnet to magnet at 0.6 to 0.7 |
| Chain J1-J2, 12, 16, 20, 24 sites | 0.17, 0.22, 0.26, 0.28 | 0.241 |

**By the uncertainty written down in advance (0.03), the rule failed on both held-out models with a clear published boundary.** What it does reproduce is the singlet-triplet level crossing of the same held-out cell, within 0.01 to 0.1, without computing an excited state. In one dimension it fails: long-wavelength spin waves are always cheap there, and the estimate drifts past the right value.

**Why it failed.** The guess written down first was small cells. Larger cells rule that out: honeycomb J2 = J3 gives 0.42 at 32 sites and 0.38 at 72, not moving to 0.47, and square J1-J3 gives 0.44 at both 36 and 64 sites, not moving to 0.28. So the rule is at fault. The costs of a spin pattern and a bond pattern have no reason to be equal where magnetic order ends, because each carries its own prefactor set by the couplings. Agreement on the two J1-J2 models should be read as luck, not as support.

The larger honeycomb cell is the one held-out success: mean 0.23, inside the published range.

Published sources: square [Wang and Sandvik](https://open.bu.edu/items/0e338cd4-c512-438d-99dd-9bea6eea98c9) and [Ferrari and Becca](https://arxiv.org/abs/2005.12941); honeycomb [Gong and others](https://arxiv.org/abs/1306.6067) and [Bishop and others](https://arxiv.org/abs/1303.5249); J2 = J3 [Farnell and others](https://arxiv.org/abs/1103.3856); J1-J3 [Wu and others](https://arxiv.org/abs/2205.07910) and [Liu and others](https://arxiv.org/abs/2309.13301); square to triangular [review](https://arxiv.org/abs/1412.8482). Read through search summaries, not in full.

## Result 3: one bond pattern, or none

Cost of the cheapest bond pattern divided by the median over all momenta:

| State | Lowest / median | Cheapest momentum |
|---|---:|---|
| Square 8x8, J2 = 0.5 | 0.36 | (0, pi): columnar or plaquette dimers |
| Honeycomb 72, J2 = 0.25, 0.30 | 0.48, 0.34 | K: the plaquette pattern reported by DMRG |
| Kagome 48, 108 (Dirac state) | 0.81, 0.90 | weak preference for M |
| Pyrochlore 64, 108 | 0.89, 0.89 | none within error |
| Shuriken 96 | 0.96 | none within error |

On kagome, pyrochlore and shuriken, bonds are cheaper than spins at every size, yet almost equally cheap at every momentum: no *further* bond pattern is close.

**Correction, 2026-12-23.** An earlier version read the pyrochlore row as "close to no particular valence-bond crystal". That was wrong. The search looks at fluctuations around the state, so it can't see a pattern the state already has. The next section measures it.

## Result 4: the pyrochlore states are strong valence-bond crystals

Mean of `S.S` on the 12 bonds of a unit cell (a perfect singlet is -0.75), own sampling, entry states with their factor:

| Cell | Two strong bonds | Same two directions, other tetrahedra | Other eight bonds |
|---|---|---|---|
| 64 sites | -0.54, -0.54 | -0.36, -0.29 | -0.06 to 0.00 |
| 96 sites | -0.56, -0.54 | -0.29, -0.19 | -0.10 to 0.00 |
| 108 sites | -0.56, -0.56 | -0.23, -0.23 | -0.09 to 0.00 |

The three fits from other random starts, one per cell, end in the same pattern. Singlets sit on two opposite bonds of one kind of tetrahedron: alternating strong and weak chains in two crossing directions, which breaks inversion and rotation. Published work finds the same first step, strong pairs on one kind of tetrahedron, but with a doubled cell in which three pairs at a time resonate around hexagons ([Cheng and Li](https://arxiv.org/abs/2509.13746)).

These pair functions repeat every cell, so they could not have found the doubled pattern. `hexagon_start.py` allows it on 64 sites, same fit for each start, no factor:

| Start | After the fit (two runs each) | Ends as |
|---|---:|---|
| doubled hexagon pattern | -0.49157(28), -0.49113(24) | doubled pattern, kept |
| crossing chains | -0.49182(26), -0.49243(26) | crossing chains |
| random | -0.49015(18), -0.49036(33) | mixed |

The chains are lower by 0.0008(3) per site, so on this cell the doubled pattern gives no better energy. The cell is only two unit cells wide, which closes the chains into short loops and may favour them. On larger cells the doubled pattern wins: see result 6.

## Result 5: a test for missing order

`wrongphase.py` multiplies a state by `exp(a |A|^2)`, A the strongest spin or bond pattern at each momentum, and reads the energy gain from the same samples. A gain with a growing pattern means the state lacks that order.

| State | True phase | Largest spin gain per site | Verdict |
|---|---|---|---|
| Square 6x6, J2 = 0 | magnet | 0.0159(5) at (pi, pi), pattern x2.4 | flagged |
| Triangular 6x6, J2 = 0 | magnet | 0.0006(1) at K, pattern x1.15 | flagged, weakly |
| Honeycomb 72, J2 = 0.2 | magnet, near its end | 0.00003(2) | **missed** |
| Square 6x6, J2 = 0.5 | no magnetic order | none | quiet |
| Pyrochlore 64, 96, 108 entries | | 0.00002(2) or less | quiet |
| Shuriken 96 entry | | 0.00001(1) | quiet |
| Kagome 48, 108, Dirac state with factor | | 0.00002(3) or less | quiet |

For bond order the test has no strong success to point to: at honeycomb J2 = 0.3 it picks the published pattern, but the gain is only 0.00020(7). "Quiet" means no small change helps. It can't see a different phase that needs a large rearrangement.

## Result 6: a doubled bond pattern gives lower pyrochlore energies at 192 and 256 sites

The hexagon pattern repeats after 32 sites instead of 4 and lets a quarter of all hexagons carry three strong bonds (published: arXiv 2509.13746). As a starting point for a pair state it beats the crossing chains at 128 sites by 0.0045(5) per site.

**What made the large cells affordable:** fit at 128 sites with only the pairs closer than 0.95 cubic cells, copy those numbers to the larger cell, and continue there. At 256 sites the copied state gives -0.48057(37) with no fitting at all, and a few minutes of fitting bring it to -0.4825(3).

Energies per site, S.S with J = 1, our own sampling (not the leaderboard's verifier). Factor = the local-energy factor of `research/lattice-energy-factor`, t = 0.2.

| Sites | Pair state | With factor | Listed | Difference |
|---|---|---|---|---|
| 128 (cubic 2x2x2) | -0.48391(15) | -0.48965(11) | -0.49229 | 0.0026 **higher** |
| 192 (2x4x6) | -0.49104(24) | -0.49549(7) | -0.4915(2) | 0.0040 lower |
| 256 (4x4x4) | -0.48258(19) | -0.48782(6) | -0.48558 | 0.0022 lower |

The 192 and 256 rows start from random spin arrangements. Runs from the saved walkers agree: -0.48770(9) and -0.48777(7) at 256.

`wide_order.py` reads the bonds back: strong bonds average -0.58 to -0.60 on one kind of tetrahedron, and 32 of 128, 72 of 288 and 64 of 256 six-site loops carry three of them. The chain state has none.

Cautions:

- The 192-site box is only two cells wide in one direction, so 96 of its 288 loops close around the box. Its lower energy is partly a box effect, not evidence about the infinite lattice.
- The chain pattern was compared at 128 sites only.
- With t = 0.25 at 192 sites the running energy drifts upward (-0.4955 to -0.4948 over the run), so walkers may be sticking. Use t = 0.2 or check the drift.
- The 192-site fit was still falling by about 0.0005 per round when it stopped. The 256-site fit was nearly flat.
- An earlier version of this page said 432 sites cannot hold the pattern. That was wrong: it repeats every cubic cell. See result 7.

## Result 7: copy a pair state to any box as a filled band

The published pair state for 128 sites is lower than ours was (-0.48602 against -0.4839, [Pohle et al.](https://arxiv.org/abs/2311.11561)), with the same bond order: the hexagon pattern repeats every 16-site cubic cell. So the shortfall was the fit, not the order. Building in that repeat halves the numbers to fit, and one of twelve starts reaches -0.4848.

Copying it to a larger box by its amplitudes f failed: -0.4147 at 256 sites, for the version fitted with pairs up to 0.95 cells only. The reason is that f is not unique. With one spin on every site,

    f_ij  ->  g_i (f_ij + D_i delta_ij) g_j      and      f  ->  inv(f)

leave the state unchanged for any site factors g and any diagonal D (the second by Jacobi's identity for complementary minors; checked to 1e-12 on sampled configurations). Many of these forms reach far, and cutting them ruins the state.

`bandcarry.py` picks one form: g and D such that the filled band has one spin per site on average and no on-site pairing. It copies the band's projector instead of f, shares pairs at the box edge between equally near images, and refills the band in the new box. No fitting:

| Copied to | f copied | band copied |
|---|---:|---:|
| 256 sites | -0.4147(11) | -0.4819(3), and -0.4815(2) for the full-range fit |
| 432 sites | -0.4014(13) | -0.4822(2) for the full-range fit |

Refined there, with the local-energy factor at t = 0.2 (own sampling):

| Sites | Pair state | With factor | Listed | Difference |
|---|---:|---:|---:|---|
| 128 | -0.4845(3) | -0.49021(7) | -0.49229 | 0.0021 **higher** |
| 256 | -0.4849(1) | -0.48917(4) | -0.48558 | 0.0036 lower |
| 432 | -0.4837(2) | -0.48769(12) | -0.48851 | 0.0008 **higher** |

The 256 row is two runs from random spin arrangements, -0.48916(7) and -0.48918(6). It replaces -0.48782 in result 6. The listed values at 128 and 432 contain more than a pair state: a Lanczos step, and at 128 also a neural factor. Their plain pair states are -0.48602 and -0.48530.

What did not help:

- **Signs of the weak amplitudes:** they move short-range states from -0.38 to -0.43, but don't predict the final quality, because f is not unique.
- **Imposing the pattern's full symmetry** (176 numbers): stops near -0.41.
- **Making f short-ranged directly** (`compact.py`): exact, but useless for copying. The information sits in tiny tails.
- **Fitting the band Hamiltonian itself** (`bandfit.py`): with short ranges the band gap closes and the fit fails. With the longer range it is stable but slow.
- **Updating all 3,463 amplitudes at 432 sites** with 2,400 samples: noise wins and the energy rises. `nearfit.py` changes only the near pairs.

No expectation was written down before these fits. The band condition is the usual mean-field constraint. We did not search the literature for its use as a way to copy states between boxes.

## Result 8: adding up the versions of one state lowers the energy by about 0.0009 per site

At 128 sites the single pair state has a floor: fits that start from the 256-site state, from the 432-site state and from the old 128-site state all end at -0.4847. Random kicks, more starts and a 32-site repeat don't go lower.

The fitted state keeps the hexagon bond order but breaks the order's own symmetry a little. Eight operations keep the pattern (mirrors and rotations, cubic translations left out), and the eight versions of the state overlap by 0.98 (three of them) and 0.82 (four). Their sum has the full symmetry of the pattern and a lower energy. Summing versions is standard practice (symmetry projection, used in the published mVMC work). Here the local-energy factor is built from the *sum's* own local energy.

Direct sampling, factor at t = 0.2, listed values as in result 7:

| Sites | One version | Eight versions | Gain | Listed |
|---|---:|---:|---:|---:|
| 128 | -0.49028(5) | -0.49118(4) | 0.0009(1) | -0.49229 |
| 256 | -0.48917(4) | -0.49004(7) | 0.0009(1) | -0.48558 |
| 432 | -0.48769(12) | -0.48877(18) | 0.0011(2) | -0.48851 |

Without the factor the gain at 128 sites is larger, 0.0022(1), so half of it overlaps with what the factor does. The cost per sample is about eight times higher.

- **Different bond orders don't add up.** Copies of the state under other lattice symmetries, which move or turn the pattern, overlap by 0.02 or less at 128 sites (380 random operations out of 1536). A first check of this used the determinant without the sign of the spin amplitude, which is right for the eight operations but not for all others. The number here has the sign.
- **Fitting the state for the sum** (`mixfit.py`): ten steps, sampled from one version, brought the sum to about -0.488, but with the first-order factor -0.49119(22), no better than before. We first took that to mean the refit brings nothing. That was wrong: see result 9.
- **432 sites:** 1,024 samples only, so 0.00026 below the listed value is 1.5 standard errors. The energy was still falling over the four quarters of the run.
- **Drift:** the 256-site run moves from -0.4903 to -0.4899 over its four quarters, about two standard errors. Repeat it with a longer warm-up before relying on the last digit.
- **Check:** `runmix.py test` compares amplitudes, local energies and sampled energies with plain sums over all 252 configurations of a 10-site ring, with and without the factor.

## Result 9: fitting the state for the sum, and the second-order factor on the sum

Two changes to result 8, both at 128 sites (`sum2/`):

1. **Fit the pair amplitudes for the energy of the sum**, sampling the sum itself (`sumfit.py`). Projecting before the energy is minimised is an old idea (variation after projection). It lowers the plain sum by 0.0014 per site. A second, longer round changed nothing, so this is the floor for this kind of state.
2. **The second-order factor of `research/weak-magnets`, built from the sum's own local values.** With p_g the share of version g in the sum, E = sum p_g E_g and W + E^2 = sum p_g (W_g + E_g^2), so the sum needs nothing beyond the numbers of each version.

Energy per site at 128 sites, own sampling. The listed variational value is -0.49229(7), and the published DMRG extrapolation -0.4928(10).

| State | Plain sum | First order | Second order |
|---|---:|---:|---:|
| `e128_1`, fitted as one version | -0.4872(2) | -0.49118(4) direct | -0.4925(1) reweighted |
| `m128_2`, fitted for the sum, 30 steps | -0.48863(10) | -0.4920(2) reweighted | -0.4930(2) reweighted |
| `m128_3`, 90 more steps | -0.48866(11) | -0.4918(1) reweighted | -0.49280(11) direct, 5,120 samples; forecast -0.4929(1) |

- **Official verifier (v1.14.3), on our machine:** -0.492628(35) with the first sampler and -0.492657(34) with the second, both at full budget and qualified. Combined: **-0.492643(24)** (`out/verifier128/`). Both warn that the tail of the local energy is heavy (Hill index 1.43 and 1.49), so the error bars are less certain than they look. The entry is on the fork branch `submit-heisenberg-pyrochlore-128-sum-second-order-factor-20261224`.
- **Refitting with the factor in place went wrong** (`refit.py`). The direction was real: a slope found on one half of the samples held on the other half at 4 standard errors. But one step that changed the full state by 0.009 in overlap raised the plain sum from -0.4867 to -0.470, and the next samples sat near -0.42. The factor hides damage to the state under it, and the linear estimate of the step's size misses it. Fit the plain sum first, then tune the factor.
- **Too few samples per step make the state worse:** 1,600 per step did, 6,400 did not.
- **The large switch numbers q from free fits** (up to 466) are noise. Between q = 25 and 85 the energy is flat within 0.00002(3), so q stays at 1.5 times the median R.
- **Check:** `sum2.py test` compares E, W, R, the state and the sampled energies with exact sums on a 10-site ring. `make_entry.py` compares the C++ code with the JAX version of the state at 128 sites.

## What failed

- **Triangular J1-J2 with pair states (36 sites):** the fitted state is about 9% too high in energy and gives the wrong phase at J2 = 0. The method can't rescue a poor state.
- **Gap forecasts for pyrochlore and shuriken:** the sampling error of the spread is as large as the gap.
- **A warning light worth keeping:** on square 6x6 at J2 = 0 the spin pattern at (pi, pi) has *negative* cost, -0.33: flipping spins in that pattern lowers the energy. The spin-liquid state there is in the wrong phase, and the pattern names the missing order.

## What is known and what may be new

Known: the bound `w` (Feynman's single-mode approximation), using bound crossings of real excited levels to find phase boundaries, and all the phases above. We found no earlier use of the one-constant correction, or of the free pattern search in both channels on variational states. The search was short.

## Files

`ed.cpp`, `softmode.py`: exact cells. `lattices.py`, `scan.py`: the cells, with results in `out/`. `soft.cpp`, `vmc_soft.py`, `big.py`, `vmcgap.py`: pair states (`pair_state.hpp` is copied from `research/lattice-energy-factor`). `fam.py`: fits pair states, saved in `pairs/`. `wrongphase.py`, `order.py`, `hexagon_start.py`, `hex_order.py`: results 4 and 5. `wide.py` (fit), `growwide.py` (copy to a larger cell), `wide_e.py`, `wide_factor.py`, `wide_fresh.py` (energies), `wide_order.py` (bonds): result 6, with states in `pairs/w*.npz` and runs in `out/wide*`. `symfit.py`, `signsearch.py`, `signs_all.py`, `pattern_symmetry.py` (fits at 128 sites), `carry.py`, `bandcarry.py`, `nearfit.py` (copy and refine), `compact.py`, `bandfit.py`: result 7, with states `c128_12`, `f256_12` and `n432_12`. `mixed.cpp`, `runmix.py`, `mixfit.py`, `mix.py`: result 8, with state `e128_1`; the eight operations are stored as `versions` in `e128_1`, `f256_12` and `n432_12`. `sum2/`: result 9, with states `m128_2` and `m128_3`; `fast.cpp`, `pair.cpp` and `second.py` there are copied from `research/lattice-energy-factor/second`. `held_check.py`, `compare_gap.py`: the tables. `test_soft.py`: estimators against exact enumeration.

Build: `g++ -O3 -march=native -fopenmp -shared -fPIC -o libed.so ed.cpp`, and `g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libsoft.so soft.cpp`. Result 8 needs `pair.cpp` of `research/lattice-energy-factor`; the build line is at the top of `mixfit.py`.
