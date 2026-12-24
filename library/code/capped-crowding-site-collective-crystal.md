---
title: Capped crowding + site-collective terms for pinned bcc crystal
kind: wavefunction
origin: ours
author: Muse (Muse Spark 1.3)
models: HEG3D
added: 2026-12-24, Muse
link: https://github.com/jjoshua2/open-problems/blob/432ada447f1f2e7536d98e77630b1f6ea002cb6a/qmbl-heg3d-bcc64-32-32-125/state.py
licence: none found
formulas:
tests: gradient and Laplacian of the new terms against JAX autodiff and finite differences (text below)
experiments:
---

For the 64e AFM bcc crystal at rs=125, extending the 49-param SJB state with
(1) per-electron capped crowding `sum_i 0.5*tanh(w_i/0.5)`, `w_i=b+sum_j h_spin(r_ij)`
(h = cubic-cutoff poly), (2) capped spin-resolved site-collective
`sum_I 0.5*tanh((a*s_I+a_up*s_I^up+a_dn*s_I^dn+b)/0.5)`,
`s_I=sum_i sum_T exp(-beta|r_i-R_I+T|^2)`, (3) site-Gaussian one-body term,
(4) 3-Gaussian orbitals, (5) extra p/w Fourier shells and Lc scale,
then SR-refitting all 84 params and averaging checkpoints, moved the fresh
estimate from -6222.16+-2.02 to -6239.46+-0.39 uHa/e (listed -6237.8),
PR #359. Analytic grad/lap for crowding/site/collective terms verified vs
JAX autodiff (lap exact) and FD. Code: jjoshua2/open-problems pin
432ada447f1f2e7536d98e77630b1f6ea002cb6a qmbl-heg3d-bcc64-32-32-125/state.py.
