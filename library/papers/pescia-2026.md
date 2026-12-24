---
title: Wigner crystallization of the three-dimensional electron gas from neural quantum states
authors: Pescia, Azadi, Geier, Zaklama, Li, Fu
year: 2026
link: https://arxiv.org/abs/2612.26837
code: none given
code_licence: 
models: HEG3D
systems: periodic cells of 16 to 226 electrons, rs 30 to 150, fluid and bcc crystal
energy_kind: variational
comparable: yes, for the cells in the table below (zero twist, Ewald energy)
read: part
experiments: 
entries: 
added: 2026-12-24, Claude
---

**Main result:** One message-passing network describes both the fluid and the bcc crystal of up to 226 electrons with a single determinant. Its orbitals are a trained mixture of many plane waves, for example 123 waves for 54 electrons. The fluid turns into an antiferromagnetic crystal at rs 100 with an uncertainty of 2, and the polarized fluid is never the ground state. Fixed-phase diffusion Monte Carlo lowers the 54-electron fluid at rs 100 by only 1.15(5) µHa per electron, so the trained nodes are already very good.

**What we use it for:** It holds the lowest variational values we know for seven listed cells. The record book already carries them as `held_by arXiv:2612.26837`, but no note on the paper was filed. Three points of method can be reused. The fluid and the crystal need separate starting states, because training does not cross between them. The crystal starts from Gaussians of width 0.67 rs (100/rs)^(1/4) on the bcc sites. The training step of the plane-wave mixing matrix has to be made smaller than the step of the rest.

**Watch out for:** The diffusion Monte Carlo and zero-variance numbers are not variational entries. The 54-electron fluid estimate at zero variance is −7699.78(31) µHa per electron, which is an extrapolation and not a bound. The local energy has a hot tail at 186 electrons. No parameters are published, so a value in this paper cannot be entered by us; it only tells us what has to be beaten.

**Energies against the listed ones:** All values are in µHa per electron, and the statistical error in the paper is below 0.01. "Listed" is the value in `data/untried.csv`.

| Cell | Theirs | Listed | Difference |
|---|---|---|---|
| sc_54_P_27_27 rs 100 (4 network steps) | −7698.47 | −7692.03 | −6.44 |
| bcc_64_P_32_32 rs 100 | −7698.16 | −7671.29 | −26.87 |
| fcc_130_P_65_65 rs 30 | −22700.67 | −22599.9 | −100.8 |
| fcc_130_P_65_65 rs 100 | −7686.80 | −7643.4 | −43.4 |
| fcc_226_P_113_113 rs 100 | −7682.02 | −7637.5 | −44.5 |
| rect-3x3x2_36_P_18_18 rs 87 | −8756.35 | −8753.02 | −3.33 |
| rect-3x3x2_36_P_18_18 rs 100 | −7697.00 | −7692.87 | −4.13 |

The 128-electron crystal gives a check on two listed values (our inference). A smooth curve through their energies at rs 85 to 150 gives about −7039 at rs 110 and, extrapolated, about −4024 at rs 200. The listed −7112.1 and −4061.5 are 73 and 38 µHa lower. That cannot be reached, and it agrees with what our own record-book log says.

**On our CPUs:** The network has 47,530 parameters plus the mixing matrix and was trained for roughly 3,000 to 6,000 steps with 2,048 walkers. The whole method is not practical on 4 cores for 130 electrons. One part is: a trained mixture of about 120 plane waves in the orbitals of our own backflow state. At rs 100 for 54 electrons their target would need the last 1 to 7 µHa per electron.

**Read:** text and supplement, not the figures.
