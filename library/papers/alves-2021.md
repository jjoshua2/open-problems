---
title: Accurate ground-state energies of Wigner crystals from a simple real-space approach
authors: E. Alves, G. L. Bendazzoli, S. Evangelisti, J. A. Berger
year: 2021
link: https://arxiv.org/abs/2103.01622
code: none given
code_licence:
models: HEG2D, HEG3D
systems: 1D chain, 2D triangular and 3D bcc crystals, extrapolated to infinite size
energy_kind: extrapolated
comparable: partly, classical plus harmonic energy of an infinite crystal, not a bound for a finite cell
read: part
experiments: V-048, V-049
entries:
added: 2026-12-23, Claude
---

**Main result:** Classical energy and harmonic zero-point energy of Wigner crystals, $E/N=\eta_0/r_s+\eta_1/r_s^{3/2}+\dots$ (Eqs. 1, 17 and 18). Results agree with earlier work except for the 2D zero-point coefficient, where the authors report a clear difference.

**What we use it for:** [HEG2D-transfer](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/README.md#L58) cites it for the harmonic scaling behind the factor $\sqrt{r_s}$ on the log amplitude at fixed $r/r_s$. The scaling argument is right: an oscillator with force constant $\propto r_s^{-3}$ has exponent $\propto\sqrt{r_s}$ in scaled coordinates.

**Watch out for:** Because its 2D zero-point coefficient disagrees with the older literature, do not use that number as a reference before checking which is right. We use only the power of $r_s$, which is not in dispute.
