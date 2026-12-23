---
title: Strength of the projected 2D field on 14 electrons in 3D
origin: ours
source: 
models: HEG3D
status: derived
checked_how: Claude, 2026-12-23: empirical fit. Recomputed the predictions 0.706, 1.382, 1.869 and the development slope 1.216, and compared with BRIDGE.md, bridge.py line 39 and the stored result files.
code: 
experiments: V-086
added: 2026-12-23, Claude
---

$$
U=\tanh\left[\tfrac12\left(\frac{r_s}{30}\right)^{1.2}\left(F_\perp-\langle F_\perp\rangle\right)\right].
$$

**Symbols:** $F_\perp$ is a local field fitted on 26 electrons in 2D at $r_s=20$, with its pair part projected out on target coordinates. $U$ adds to $\log|\Psi|$.

**Fitted on:** best strengths 0.4804, 1.1666 and 1.5840 for the same 14-electron 3D cell at $r_s=30$, 60 and 80, using energies there. Then predicted at 40, 70 and 90, where the best values came out at 0.668, 1.386 and 1.825.

**Read the claim with care.** [physics.md section 1.2](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md#L36-L46) calls this scaling across dimensions with no new energy labels. The three test cells got no labels, but the power and the prefactor were set on three other densities of the same 3D cell. So it is a test in density, not in dimension. At $r_s=40$ a plain linear power did better, and the best single power afterwards was 1.178. All three trials were stored with `pass: false`, because uniformly random configurations failed the compression screen.

**Holds when:** this donor field, 14 electrons, $r_s$ 30 to 90. Other corrections had other powers (F-107, F-100).

**In the code:** [the rule and its controls](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/bridge.py#L30-L50), [the frozen prediction](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/BRIDGE.md).
