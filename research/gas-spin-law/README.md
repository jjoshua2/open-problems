# Phases and spins read from the electron-gas states we already have

Prepared by an AI system (Claude), not checked by a person. Research only: no leaderboard entry, no official verifier run. Energies are microhartree per electron, errors one standard error, gap = crystal minus liquid.

## 1. Liquid against crystal: two numbers, or one density

$$\Delta(r_s)=\frac{a}{r_s^{3/2}}-\frac{b}{r_s},\qquad r_s^*=\left(\frac ab\right)^2=r_s\left[\frac{2\,\Delta T}{2\,\Delta T-\Delta}\right]^2$$

`a` is the crystal's cost for holding electrons in place, `b` its static Coulomb gain. For optimized states the virial theorem ties them to the kinetic-energy difference, `a = 2 dT rs^1.5`. So **one density gives the transition density**.

**Two-number test** on our matched cells ([lattice/data/summary.json](https://github.com/jjoshua2/open-problems/blob/heg-periodic-fields/research/heg-periodic-fields/lattice/data/summary.json), another agent's energies): fitted on the lower-rs half only.

| Cell | chi2 over all densities | Crossing | Misses on densities left out, in standard errors |
|---|---:|---:|---|
| 2D triangular, 64 electrons | 5.7 for 5 | 27.2 ± 0.1 | -0.2, +0.4, -0.5 |
| 3D bcc, 54 electrons | 16.1 for 7 | 81.5 ± 0.2 | -1.7, -1.8, -0.4, +0.5 |

Five rival two-number forms miss by at least 3 standard errors somewhere in both cells (`results/twonum.txt`). On published infinite-size 2D energies the form gives 31.6 ± 0.4 (published: 31 ± 1), but there two rivals fit as well.

**One-density test** (`oneden.py`):

| | From each single density | Direct |
|---|---|---:|
| 2D, rs 20, 25, 27, 30, 34, 37, 40 | 28.5, 26.7, 27.3, 27.2, 27.1, 25.9, 23.4 | 27.2 |
| 3D, rs 60, 75, 90, 100, 120, 140 | 82.9, 79.9, 81.2, 79.0, 77.0, 73.2 | 81.5 |

The 3D forecast (within 10 percent from rs 60, 90 and 120) was written before the liquid's kinetic energy was measured. Far on the crystal side the answer drifts low, by 14 percent at 2D rs 40 and 10 percent at 3D rs 140.

**Known:** both powers are the leading terms of the textbook low-density expansion, and the virial theorem is standard. **Possibly new:** using them as a one-density forecast, and the tests. A short literature search found no earlier use, which proves little.

**Limits:** these are crossings of one trial family in one cell size, not the transition of the infinite gas (published: 31 to 37 in 2D, 86.6 in 3D). The crystals are built as crystals. In the 2D cell a fully polarized state was lower than the balanced liquid at rs 32 (F-008), and it isn't part of this comparison.

## 2. Spins once the electrons are in place

Take the positions from a state and ask how free electrons would hand out the spins, probability `|D_up D_down|^(2 alpha)`. `alpha = 1` is free exchange, 0 is random. `alpha` comes from the likelihood of up-down swaps (`plike.py`).

| rs | 26 | 42 | 58 | 74 | 3D, 66 |
|---:|---:|---:|---:|---:|---:|
| 1 | | | .900 ± .012 | | |
| 5 | .736 ± .017 | .760 ± .015 | .700 ± .012 * | | |
| 10 | .645 ± .019 | | .614 ± .023 | | .793 ± .017 |
| 20 | .617 ± .018 | .667 ± .018 | .643 ± .024 | | .600 ± .031 |
| 30 | .590 ± .019 | .652 ± .014 | | .649 ± .013 | |
| 50 | .539 ± .012 | .586 ± .013 | .461 ± .010 * | | |

\* not a pure spin state, see section 3.

- With `alpha = 1` the spin peak is right at rs 1 and too high at low density. The forecast for 74 electrons at rs 30 failed (1.43 against 1.26 ± 0.03).
- `alpha = 0.892 - 0.082 ln(rs)` was then forecast for five unseen cells and got three. Both rs 10 cells missed. The downward trend is real, the formula isn't.
- **What alpha measures is the state's zeros.** At 26 electrons, rs 30, with one positive factor and three sets of zeros:

| Zeros | Energy, projected | alpha, state | alpha, projected |
|---|---:|---:|---:|
| plane waves | -31930 ± 4 | .816 ± .023 | .831 ± .023 |
| first backflow | -31981 ± 2 | .717 ± .023 | .729 ± .025 |
| refitted | -31989 ± 2 | .618 ± .017 | .586 ± .015 |

- A forecast from that reading held at 74 electrons, rs 30: the worse state (-31800) has .720 ± .017, the better one (-31887) .649 ± .013. So alpha is a cheap reading of how far the zeros have moved from plane waves, with no energy needed. Two cells support it. It is not a measured property of the electron gas.

## 3. Two entries are not in a pure spin state

`<S^2>` from all up-down swaps (`s2.py`). The true ground state of a closed-shell liquid is expected to give 0. Random spins give N/2.

| State | `<S^2>` |
|---|---:|
| 58 electrons, rs 50 | 4.7 ± 0.8 |
| 58 electrons, rs 5 | 3.6 ± 0.7 |
| 12 others, 2D and 3D | -0.02 to 1.5, errors 0.1 to 0.6 |

Three small cells (26 electrons at rs 10, 20 and 50) are near 1 and also clearly above 0. The swap ratios have long tails, so these errors may be too small. The two worst states also have too much spin fluctuation at long wavelength compared with free spins at the same positions. **Tried since, at rs 50:** a refit cut `<S^2>` from 5.6 ± 0.6 (second reading) to 2.5 ± 0.3, and the energy changed by only 0.9 ± 0.8 microhartree per electron ([heg2d-58b50](../heg2d-58b50/README.md)). That refit could not settle the question, see the correction.

**Correction, 2026-12-24.** Mixed spin does point to energy that is still missing. Ordinary training hardly moves the longest waves of the spin density at low density, because they cost so little energy. With steps scaled by the measured curvature of the energy (thread "Plan new physics for new records"), 42 electrons at rs 30 went 17 microhartree per electron lower while `<S^2>` fell from 9.1 to 0.2. At 58 electrons, rs 30, the longest spin wave changed from 1.67 to 0.51 (free electrons 0.69), see [pair-terms-larger-cells](../pair-terms-larger-cells/README.md). So the readings of alpha and of the spin peak in sections 2 and 4 describe the states as they were trained. At rs 20 and above they should be measured again on states trained the new way before anyone reads physics into them.

## 4. Polarized against balanced liquid

At rs 20 the polarized liquid is closer to crystal order: charge peak 1.303 ± .012 (57 electrons) and 1.355 ± .013 (37), against 1.161 ± .007 (58) and 1.178 ± .009 (42). At rs 5: 1.09 to 1.11 against 1.03. The cells differ slightly in electron number.

## Not shown

No intermediate phase was found or excluded. Directional spin order, which Smith and others (2024) report from rs 10, was not measured. No infinite-size limit was taken.

## Files

`export_states.py` and `core.py` (load and sample packaged states), `spins.py` (free-electron spins, checked against exact values in `test_spins.py`), `ana.py`, `plike.py`, `s2.py`, `proj26.py`, `charge.py`, `twonum.py`, `kin54.py`, `oneden.py`, `lawfit.py`. All forecasts and outcomes in order: [FORECAST.md](FORECAST.md). Paths at the top of the scripts are for the machine they ran on. Samples are not stored.
