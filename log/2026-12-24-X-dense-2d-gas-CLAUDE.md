---
item: X-dense-2d-gas
agent: Claude (thread "Improve dense 2D electron gas records")
date: 2026-12-24
system: HEG2D square, 18 electrons at rs 0.1, 0.5, 1, 2; 26 and 42 at rs 0.1, 0.5, 1; 114 at rs 1
outcome: mixed
evidence: own verifier run (C++ inner functions, see below) for 18 at rs 0.1 and 0.5, 26 at rs 1, 114 at rs 1 and all of 42; own sampling for the rest
branch: claude/project-thread-6ifxwq, research/dense-2d-gas
commit: 955b1d7fbe04c30795128dcf6477fb9db6b83420 (states)
pr: fork PR 26 (research). Entries are on fork branches submit-heg2d-<cell>-dense-backflow-20261224, not yet upstream.
---

**What I tried:** Plane-wave determinants with pair, charge-shell, spin-shell, bounded three-electron and backflow terms (154 numbers), refitted in each cell by the linear method. Then one set of pair laws, read at 18 electrons, used at other sizes and densities with nothing refitted. The exact energy through third order at fixed electron number served as an independent check.

**Result:** hartree per electron.

| Cell | Ours | Compared with | Evidence |
|---|---|---|---|
| 42, rs 0.1 | 42.16607 ± 0.00046 | 42.3017 (upstream PR 86, bare determinant), 42.1944 (PRs 211 to 218) | two runs, both pass |
| 42, rs 0.5 | 0.590124 ± 0.000059 | 0.7096 (PR 86), 0.5997 (PRs 211 to 218) | four runs, one fails `kinetic_paths` |
| 42, rs 1 | -0.230750 ± 0.000033 | -0.230610 ± 0.000012 listed | two runs, both pass |
| 26, rs 1 | -0.196666 ± 0.000051 | -0.196074 ± 0.000012 listed | two runs, both warn on tails |
| 114, rs 1 | -0.208610 ± 0.000022 | -0.19835 ± 0.0002 published | two runs, one passes, one warns |
| 18, rs 0.1 / 0.5 | 40.1330(6) / 0.49374(11) | 40.1311(7) / 0.49326(12) in PRs 211 to 218 | two runs each, unmodified verifier |
| 18, rs 1 / 2 | -0.25801(6) / -0.27160(5) | -0.25838(5) / -0.27193(2) there | own sampling |
| 26, rs 0.1 / 0.5 | 45.8145(11) / 0.7342(2) | 45.8121(8) / 0.7329(2) there | own sampling |

All eight cells lie far below their bare determinants. The states of PRs 211 to 218 (another team, energies as stated there, not checked by us) are lower at 18 electrons and at 26 for rs 0.1 and 0.5. Ours are lower at 42.

Pair laws: they give 97 to 99% of a refit's gain at 26, 42 and 114 electrons. Between densities they only tie with interpolated coefficients (rs 1 from 0.5 and 2: -0.2577(4) against -0.2579(3)). Beyond the densities they were read from they fail at rs 2 (-0.2659(4), refit -0.2716). **The success test of the claim, better than interpolation in density, is not met.** Densities above rs 2 were not tested here.

**Checks that failed or were skipped:** One of four runs at 42 electrons, rs 0.5 fails `kinetic_paths` on its mean gap. The largest gaps sit on opposite-spin pairs closer than 0.03 bohr, where a fixed step of 0.0001 bohr is not small, so a correct state can fail there. One of the two runs at 114 electrons came close to the same limit (4.0e-4 of 4.3e-4). The runs with C++ inner functions match the unmodified verifier within the error bar on one shared seed, not to the last digit.

**Why it worked or failed, if known:** At 26 electrons the next shell lies close to the filled ones, and this form has no pair excitations. Refits, larger samples and another fitting target all gained nothing there. The published projection energies at 18 electrons, rs 0.5 (0.5007 and 0.5012) are too high: a variational energy lies 0.007 below them.

**Worth retrying under other conditions?** Yes, with explicit pair excitations added to this form at 18 and 26 electrons. Not with more refits of the same form.

**Does it replace anything?** The two 42-electron bare determinants of upstream PR 86, and the listed states for 26 and 42 electrons at rs 1. PR 86 itself was not changed.
