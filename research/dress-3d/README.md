# The local-energy factor in 3D

Prepared by an AI system (Claude), not checked by a person. Research only, except where a verifier run is named. Energies are microhartree per electron, errors one standard error.

The method is that of `research/fixed-node-26/METHOD.md` (fork PR 3, commit 9e94f59): `psi' = psi exp(-T A)`, where A is the state's own local energy, capped and faded at the zeros. Here it is carried to the 3D gas (cube, Gamma, equal spins) at higher density, with every number again read off the parent's samples.

## Does it transfer?

Forecasts were committed before the dressed state was sampled.

| Cell | Parent | Parent energy | Forecast gain | Sampled gain | Commit of the forecast |
|---|---|---:|---:|---:|---|
| 14 electrons, rs 9 | pairs and backflow | -59076 ± 10 | -66.2 ± 2.8 | -67.2 ± 2.2 | dcb0a81 |
| 14 electrons, rs 4 | pairs and backflow | -82428 ± 24 | -66.0 ± 2.6 | -63.0 ± 1.9 | 5d24f41 |
| 14 electrons, rs 9 | plus three-electron terms and pairing | -59177 ± 6 | -17.3 ± 0.7 | -16.7 ± 0.5 | 5ead489 |
| 14 electrons, rs 8 | same | -63756 ± 11 | -17.5 ± 0.7 | -19.2 ± 0.6 | faefe2e |
| 14 electrons, rs 7 | same | -68881 ± 9 | -19.2 ± 0.8 | -20.5 ± 0.7 | faefe2e |
| 14 electrons, rs 6 | same | -74403 ± 10 | -21.0 ± 0.8 | -21.2 ± 0.7 | faefe2e |
| 14 electrons, rs 4 | same | -82559 ± 16 | -25.6 ± 0.9 | -25.9 ± 0.9 | faefe2e |
| 14 electrons, rs 3 | same | -73950 ± 24 | -30.8 ± 1.1 | -30.7 ± 0.9 | 4cd0f36 |
| 54 electrons, rs 15 | no working three-electron terms | -40262 ± 2 | -41.4 ± 1.8 | -43.9 ± 1.8 | 495f732 |
| 54 electrons, rs 15 | plus three-electron terms and pairing | -40333.5 ± 1.7 | -13.2 ± 0.6 | -12.6 ± 0.6 | acaced80 |
| 54 electrons, rs 7.5 | plus three-electron terms and pairing | -65421.9 ± 3.7 | -16.6 ± 0.9 | -15.1 ± 0.9 | 9822e10d |
| 54 electrons, rs 4 | plus three-electron terms and pairing | -82250.9 ± 7.9 | -21.1 ± 1.1 | -20.9 ± 1.2 | 6b12054a |
| 54 electrons, rs 3 | plus three-electron terms and pairing | -74930.1 ± 11.7 | -23.8 ± 1.2 | -24.8 ± 1.4 | 7d49fd8f |

- **It transfers.** All thirteen forecasts agree with the direct samples within two combined errors, nine of them within one. The effective sample of the forecast is 94 to 100 percent.
- **It overlaps with other terms.** The three-electron terms take most of what the factor finds on a plain parent.
- **The path matters less for a good parent.** The plain states prefer A read a little way along the drift path, the full state prefers A at the point itself.
- **The inner state should be the full one.** With an inner state of pair terms only, the gain on the full rs 9 state is -8 to -9 instead of -17 (`inner.py`).

## The strength of the factor hardly depends on density

T is chosen cell by cell, by the energy it predicts. With K = 5e5 / (N rs^2), the kinetic energy scale in these units, the product T K is nearly the same everywhere:

| rs | 3 | 4 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| T K, full parent | .0156 | .0145 | .0137 | .0133 | .0129 | .0131 |
| gain | -30.8 | -25.6 | -21.0 | -19.2 | -17.5 | -17.3 |

With 54 electrons and full parents it is lower and as steady: .0126, .0120, .0115 and .0113 at rs 3, 4, 7.5 and 15. On the plain parents it is .0205 (rs 4) and .0200 (rs 9). Read as imaginary time tau, T K = tau / (2 rs^2), so a free electron would spread by sqrt(2 T K) rs in each direction during that time: .16 to .18 rs for the full parents and .20 rs for the plain ones. Setting that length to 1/6 rs (good parent) or 1/5 rs (plain parent) gives the factor's strength without a scan, over a density range of 27. This is an observation, not a derivation. At 54 electrons and rs 15, T K is .0175 (spread .19 rs) without working three-electron terms and .0113 (.15 rs) with them.

## What changed from 2D

- **Contacts.** At rs 9 unlike electrons do meet. E_L of any such state jumps with the direction of approach there, so grad A grows like 1/r. The state inside the factor therefore has softened contacts, `R = sqrt(r^2 + a0^2)` with a0 = 0.2 rs, in the cusp term and in the Coulomb term together, chosen so that they still cancel. Then A is smooth everywhere except at the zeros, where it vanishes.
- **Cusps** are 1/2 and 1/4 per bohr, and the three-electron field has 3 vector and 5 quadrupole components.
- **Small cells.** All pair functions, the cusp term included, use the periodic distance, because e^(-r^2) is not small at half of this box.
- **A Newton refit** (`opt3.py`) replaces stochastic reconfiguration: `(G + damp K S) delta = -f` with `G = K <grad O . grad O>`. Plain reconfiguration was unstable on the narrow Gaussians. This one settles in about 5 steps, 30 seconds in all.

## What went wrong

- Free pair-like terms inside the capped field (`fg`, `fs`) duplicate `u` and `p`. The fit then ran off along the common direction. They are set to zero.
- The start and the plain form come from patunz's published state. The refit is 139 ± 10 (rs 9) and 363 ± 26 (rs 4) lower than that state's listed energy. The likely reason is that its pair functions stop at half the box, but I haven't isolated it.

- The limit on the three-electron field was 1.5 for the whole cell. At 54 electrons the field reached it, the refit ran the coefficients up to 6e13, and the terms did nothing. Another thread of this project spotted it in the stored weights. The limit is now 1.5 N / 14, which leaves the 14-electron states as they were. With it, starting from the 14-electron coefficients of rs 9, the terms are worth 71 ± 3 at 54 electrons and rs 15. The run in `data/pair54_15*` is from before this fix.

- The refits here use `K <grad O . grad O>` as the curvature for all parameters. For those that move the zeros (backflow, shell weights) that is too large, because the integration by parts behind it drops a surface term at the zeros. The thread on the 2D gas found this. `nodal.py` uses the right form, with samples that visit the zeros more often. At 14 electrons and rs 4 the old curvature was 1.5 to 200 times too large, median about 40. Correcting it hardly matters for the energy: eight steps of 57,344 samples forecast 7 per electron in total, and the fresh energy did not change (-82564 ± 16 against -82568 ± 5 averaged over the eight steps). So these zeros are at the best this form of backflow can do. Going lower needs new terms in the zeros or in the positive factor.

## Which new terms would help

`screen.py` takes samples of a finished state and forecasts what a new term would gain, without training it. It fits the step on seven eighths of the chains and evaluates it on the rest, so noise can't pass for a gain. For the full 14-electron state at rs 4, before the factor (51,200 samples, microhartree per electron, the 65 stored parameters free as well, ridge 0.1):

| Added terms | Functions | Forecast |
|---|---|---|
| none (stored parameters only) | 0 | -3.9 ± 0.5 |
| neighbours' backflow, along the line between two electrons | 16 | -17.8 ± 0.5 |
| own backflow, along that line | 16 | -13.3 ± 0.6 |
| neighbours' backflow, as a vector | 16 | -13.1 ± 0.7 |
| orbital amplitudes that depend on local density, by shell | 20 | -12.3 ± 1.4 |
| backflow that depends on the shell of the orbital | 20 | -11.8 ± 0.9 |
| own backflow times local density | 16 | -9.8 ± 0.4 |
| a separate pair function in the matrix | 7 | -6.8 ± 0.3 |
| more empty shells | 7 | -5.5 ± 0.4 |
| ripples in the pair function or the backflow function | 12 each | -3.9 ± 0.5, -4.0 ± 0.5 |
| all new terms of the positive factor | 86 | -7.2 ± 0.4 |
| all new terms of the backflow | 92 | -39.3 ± 1.1 |
| everything | 232 | -48.8 ± 2.1 |

- Ripples, which helped the 2D gas, forecast nothing here.
- The largest single gain is a second round of backflow along the line between two electrons.
- These are second-order forecasts for small coefficients. A trained state could gain more or less. They also overlap with what the local-energy factor finds (-26), by an amount I haven't measured.
- From the variance, about 150 to 220 is still missing at rs 4. No single term of this kind closes that.

## Not checked

Cells above 54 electrons, other shapes, twists, polarized gases. The estimate that about 50 per electron is still missing at rs 9 comes from interpolating published neural-network energies at other densities.

## Files

`jstate3.py` (the state in JAX, readable reference), `engine3.cpp` with `fn3.py` (the same in C++, 100 microseconds per evaluation at 14 electrons), `opt3.py`, `parent.py`, `full.py`, `under.py` (refits), `dress3.py` (forecast and direct run), `inner.py`, `compare.py`, `entry.py` (writes the leaderboard entry folder), `balance.py`, `test3.py`, `test_engine3.py`. Weights and results in `data/`. The leaderboard version is `../../qmbl-heg3d-energy-factor/state.py`. Licence Apache-2.0. Starting weights: patunz (Apache-2.0).
