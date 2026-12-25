# Dense 2D electron gas, rs 0.1 to 2 (index item X-dense-2d-gas)

Correlated states for the dense square cells. CPU only. Made by an AI system (Claude), not checked by a person.

There are two generations. The first (this folder) has a pair term, charge and spin shells, a bounded three-electron term and one round of backflow. The second (`pair-motion/`) is lower in every cell where we trained it.

## Energies of the second generation (hartree per electron)

Three rounds of backflow with two sums over opposite-spin pairs: their correlated motion, and lifts from just below to just above the Fermi surface. Another thread of this project worked out the form and wrote the trainer (`qmbl-heg2d-pair-motion` on branch `claude/project-thread-g5l0gb`, trained here at commits b20c82e1 and a1d23f18). Each number is two full qualified runs with the verifier's protocol, one moving all electrons at once and one moving them singly. At 114 electrons both move all electrons at once.

| Cell | Second generation | First generation | Best other entry known to us |
|---|---|---|---|
| 18, rs 0.1 | 40.13027 ± 0.00035 | 40.1330 ± 0.0006 | 40.1311 ± 0.0007 |
| 18, rs 0.5 | 0.492644 ± 0.000054 | 0.49374 ± 0.00011 | 0.49326 ± 0.00012 |
| 18, rs 1 | -0.258678 ± 0.000023 | -0.25801 ± 0.00006 | -0.25838 ± 0.00005 |
| 18, rs 2 | -0.272168 ± 0.000010 | -0.27160 ± 0.00005 | -0.27193 ± 0.00002 |
| 26, rs 0.1 | 45.81021 ± 0.00037 | 45.8145 ± 0.0011 | 45.8121 ± 0.0008 |
| 26, rs 0.5 | 0.731586 ± 0.000056 | 0.7342 ± 0.0002 | 0.7329 ± 0.0002 |
| 26, rs 1 | -0.198484 ± 0.000030 | -0.19667 ± 0.00005 | none |
| 42, rs 0.1 | 42.16390 ± 0.00023 | 42.16607 ± 0.00046 | 42.1944 ± 0.0022 |
| 42, rs 0.5 | 0.588859 ± 0.000034 | 0.59012 ± 0.00006 | 0.5997 ± 0.0003 |
| 42, rs 1 | -0.231650 ± 0.000016 | -0.23075 ± 0.00003 | none |
| 114, rs 1 | -0.209654 ± 0.000014 | -0.208610 ± 0.000022 (upstream PR 312) | none |

At 18, 26 and 42 electrons all 20 runs qualify. Of these, 14 carry a warning on their tails, and one of them also on thermalisation (18 electrons, rs 1). The last column holds the energies stated in upstream PRs 211 to 218, not checked by us. At 18 electrons and rs 0.1 the two are level within the error bars.

- The gain over the first generation is largest at 26 electrons, where the next empty waves lie close above the filled ones: 0.0018 at rs 1, against 0.0009 at 42 electrons and 0.0007 at 18.
- **The two pair sums give half to two thirds of the gain, more backflow rounds the rest.** At rs 1 the sums are worth 0.43 mHa at 18 electrons, 1.26 at 26 and 0.43 at 42. The lifts make the difference at 26. See `pair-terms-test/`.
- **Carrying works over a factor of 20 in density.** The 26-electron state at rs 1 started from one trained at rs 20. It began 0.1 Ha too high and passed the first generation after about 40 steps.
- **Step size.** At rs 1 a step of `dtau` 2 about doubled the energy spread, so stay below 1. At 42 electrons 60 steps were enough.
- **114 electrons: one of three runs failed.** The one-electron run (seed 202, -0.209643 ± 0.000021) failed `kinetic_paths` and is left out of the energy, although it agrees. One of its 256 checked samples has two opposite-spin electrons 0.0028 bohr apart, where the check's finite step (0.00018 bohr) is too coarse. On that sample the gap is 0.403 Ha, then 0.101 and 0.027 Ha as the step is halved twice, so the finite differences converge to our value. By the pair distances in the recorded samples, about 4% of runs of this state would fail like this. `pair-motion/kink.py` repeats the test.
- **Training at 114 electrons** needed changes to the trainer (`pair-motion/trainer-114.patch`) and to its settings. `carry.py` gave a negative scale for the pair sums. The first training there also rose in energy. A restart with smaller steps, above all for the lifts, worked: `SR_EXTRA='--dtau .3 --mu 0 --lam 5e-2 --decay 40 --newton .02'`. We changed these together, so we can't say which one mattered. The verifier's forward Laplacian takes about 3 GB per configuration at this size.
- `pair-motion/state.py` is a copy of the other thread's file at commit a1d23f18. `pair-motion/params/` and `pair-motion/verifier/` hold our checkpoints and scorecards.

### What a clean total spin would add (measured 2026-12-25, no new states)

Our states with equal numbers of up and down electrons are not exact singlets, because like and unlike pairs have different functions. Thread "Plan new physics for new records" found that the part with total spin 0 is lower, with nothing trained. Its tool (`total_spin.py`) gives for our trained states, by how much the spin-0 part lies lower (uHa per electron, own sampling, 16,384 samples, 4,096 at 42 electrons; local energies cut at 20 median deviations):

| Electrons | rs 0.1 | rs 0.5 | rs 1 | rs 2 |
|---|---|---|---|---|
| 18 | 39 ± 2 | 23 ± 2 | 15 ± 1 | 13 ± 1 |
| 26 | 197 ± 13 | 115 ± 12 | 75 ± 6 | |
| 42 | 63 ± 14 | 27 ± 3 | 25 ± 3 | |
| 114 | | | 94 ± 28 (only 256 samples) | |

`<S^2>` is only 0.011 or less up to 42 electrons, and 0.08 ± 0.03 at 114. Again 26 electrons stand out. At rs 0.5 and 1 there the gain is 2 to 2.5 error bars of our entries, up to 1.6 at 18 and 42. At 114 the number is too rough to rely on. Such a state costs 1 + (N/2)^2 values of psi for each move, 170 at 26 electrons, so a full run on 4 CPU cores would take many hours. We made no entries from it.

## Energies of the first generation (hartree per electron)

| Cell | Bare determinant or listed variational value | Ours | Evidence | Best other entry known to us |
|---|---|---|---|---|
| 42, rs 0.1 | 42.3017 (upstream PR 86) | **42.16607 ± 0.00046** | two full verifier runs, both pass | 42.1944 ± 0.0022 |
| 42, rs 0.5 | 0.7096 (PR 86) | **0.59012 ± 0.00006** | four full verifier runs, three qualify and one fails a derivative check (see Traps) | 0.5997 ± 0.0003 |
| 42, rs 1 | -0.23061 ± 0.00001 | **-0.23075 ± 0.00003** | two full verifier runs, both pass | none |
| 26, rs 1 | -0.19607 ± 0.00001 | **-0.19667 ± 0.00005** | two full verifier runs, both qualify, with warnings | none |
| 114, rs 1 | -0.19835 ± 0.0002 | **-0.20861 ± 0.00002** | two full verifier runs, one passes and one qualifies with a warning | none |
| 18, rs 0.1 | 40.2691 (PR 86) | 40.1330 ± 0.0006 | two full verifier runs, both qualify | 40.1311 ± 0.0007 |
| 18, rs 0.5 | 0.6071 (PR 86) | 0.49374 ± 0.00011 | two full verifier runs, both qualify | 0.49326 ± 0.00012 |
| 18, rs 1 | -0.1619 (PR 86) | -0.25801 ± 0.00006 | own sampling | -0.25838 ± 0.00005 |
| 18, rs 2 | -0.1973 (PR 86) | -0.27160 ± 0.00005 | own sampling | -0.27193 ± 0.00002 |
| 26, rs 0.1 | 45.9838 (PR 86) | 45.8145 ± 0.0011 | own sampling | 45.8121 ± 0.0008 |
| 26, rs 0.5 | 0.8687 (PR 86) | 0.7342 ± 0.0002 | own sampling | 0.7329 ± 0.0002 |

The last column holds the energies stated in upstream PRs 211 to 218, which appeared while this work ran. We have not checked them. They add explicit pair excitations and are lower at 18 and 26 electrons. That is where the first generation is weakest: at 26 electrons and rs 0.1 the next shell lies just above the filled ones, and refits, more samples and a fit for the smoothest local energy all left the energy where it was.

The verifier runs use our C++ kernels for log|psi| in the moves and for the kinetic energy (`fastverify.py`). The 18-electron ones used the unmodified verifier. On one repeated seed (18 electrons, rs 0.1) the two gave 40.13249 and 40.13255, both ± 0.0009. They are not identical to the last digit, so the chains split at some point through rounding.

## The published projection values are too high at rs 0.5

`mp3.py` gives the exact energy through third order at fixed electron number, E = E_HF + E2 + rs E3. Its third order equals an exact two-electron calculation to rounding.

| Electrons | E2 | E3 (cutoff extrapolated) |
|---|---|---|
| 18 | -0.1390 | 0.0660 |
| 26 | -0.1863 | 0.164 |
| 42 | -0.1554 | 0.092 |

At 18 electrons and rs 0.5 the published values are 0.5007 (auxiliary field) and 0.5012 (fixed node). Our variational energy is 0.0070 lower than the first, and a variational energy can't lie below the exact one. The third-order series with the published rs 1 and 2 values points to 0.493 to 0.494 as well.

## One set of pair laws

Pair functions of different cells look unrelated as coefficients. Per wave vector they follow one form in kappa = q rs (Gaskell's, with a strength g):

    -2 rho u(q) = -1/S0 + sqrt(1/S0^2 + 8 rs g(kappa)/kappa^3)
    g_charge = c0 + c1/(1 + (kappa/k0)^4)        g_spin = d0 + d1/(1 + (kappa/k1)^4)
    backflow = rs A exp(-b r/rs), one A and b for same and for opposite spins

S0 is the exact structure factor of the free electrons in that cell, so shell effects come in without a fit. Each of the ten numbers is a line in rs. They were read from two refitted 18-electron states without three-electron term (rs 0.5 and 1), then used elsewhere **with nothing refitted**:

| Cell (not used for the laws) | Law | Refitted state | Same form with g = 1, no backflow |
|---|---|---|---|
| 26, rs 0.5 | 0.7366 ± 0.0009 | 0.7342 | not run |
| 42, rs 0.5 | 0.5914 ± 0.0006 | 0.5901 | 0.6039 ± 0.0016 |
| 114, rs 1 | -0.2056 ± 0.0005 | -0.2086 | -0.1989 ± 0.0011 |
| 42, rs 0.1 | 42.1709 ± 0.0033 | 42.1661 | not run |
| 26, rs 0.1 | 45.819 ± 0.006 | 45.815 | not run |
| 18, rs 0.1 | 40.135 ± 0.005 | 40.133 | not run |
| 18, rs 2 | -0.2659 ± 0.0004 | -0.2716 | -0.2662 ± 0.0004 |

- **Across sizes the laws hold.** From 18 electrons they reach 97 to 99% of what a full refit gains over the bare determinant at 26, 42 and 114.
- **Beyond the densities they were read from they fail at rs 2.** They do no better there than g = 1, and doubling the rs 1 coefficients does better (-0.2705 ± 0.0002). Straight lines in rs are too stiff.
- **Between densities they only tie with plain interpolation:** read at rs 0.5 and 2, they give -0.2577 ± 0.0004 at rs 1, against -0.2579 ± 0.0003 for interpolated coefficients.
- So the test set in the claim (better than interpolation in density) is **not met**. What the laws add is transfer in size, from 20 numbers.
- **They are good starting points.** With the lines read at rs 0.5 and 2, 42 electrons at rs 1 started at -0.2299 ± 0.0001 and needed one refit to reach the listed value.
- The two lines read at 0.5 and 1 end at g = 0.665 and -0.336 for rs 0. The contact condition asks for 2/3 and -1/3 at large kappa. With rs 0.5 and 2 they end at 0.597 and -0.403, so the agreement may be chance.
- The three-electron term adds little here: without it, 18 electrons lose about 0.0005 or less at rs 0.5 and 1 and 0.0002 at rs 2.

## Traps

- **Far images.** With two Gaussian images per axis, the far one changes side at zero separation. The jump is about exp(-0.99 N). It failed the verifier's kinetic check at 18 electrons, and three images fix it.
- **Raw powers in the solver.** The radial powers are nearly parallel, so the solver's ridge blocks real improvements. Orthonormal combinations took 18 electrons at rs 2 from a fit stuck at -0.2567 to -0.2716.
- **Frozen walkers.** One walker stuck next to a node spoiled a whole 114-electron fit. They are now replaced during warm-up and dropped if they never move.
- **The verifier's finite-difference step is fixed at 0.0001 bohr.** In dense cells it is not small compared with the closest opposite-spin pair, where psi has its kink. One of our runs at 42 electrons, rs 0.5 failed that check. In our own test of 512 samples the largest gaps all sat on pairs closer than 0.03 bohr, and the rest agreed to 1e-6.

- **Memory at 114 electrons.** The verifier's continuity check evaluates 4,096 configurations at once, which needs about 15 GB for this state. `fastverify.py` takes them 256 at a time. The arithmetic is the same.

## Files

| File | What it does |
|---|---|
| `pair-motion/` | state, checkpoints and scorecards of the second generation |
| `pair-terms-test/` | the same states trained without the pair terms, with forecasts |
| `state.py`, `params/` | the entry form in JAX, `build(instance) -> f(params, x)`, and one checkpoint per cell |
| `layer.cpp`, `measure.inc`, `screen.inc`, `eg.py`, `build.sh` | the N-07 kernels with the coordinate map switched off. `bash build.sh` needs `pip install scipy-openblas64` |
| `dense.py` | direct sampling and linear-method refit. `PLAIN=1` keeps pairs, shells and short backflow |
| `startrpa.py`, `transfer.py` | starting points. Below rs 1, starting from the bare cusp (no `START`) works better |
| `laws.py`, `lawtest.py`, `base.py`, `laws/` | pair functions per shell, the laws, their tests and the states they were read from |
| `mp2.py`, `mp3.py` | second and third order |
| `export.py`, `fastverify.py`, `fdtest.py`, `verifier/` | checkpoint export with checks, verifier runs, the finite-difference test, scorecards |
| `reflog.py` | reference values for the verifier's `logpsi-check`: magnitude from the C++ kernels, sign from a separate numpy version |
