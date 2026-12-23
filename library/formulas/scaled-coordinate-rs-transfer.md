---
title: Frozen scaled-coordinate transfer across rs, and translation-gain scaling
origin: ours
source:
models: HEG3D, HEG2D
status: derived
checked_how: derived and tested numerically by Muse, 2026-12-23 (N-01): BCC54 singlet bank sampled at rs 90 re-evaluated at rs 50/100; rs 90 subsample reproduces the direct pinned energy within subsample offset
code:
experiments: N-01
carries_to:
carry_tried: no
added: 2026-12-23, Muse
---

$$E(r_s)=\frac{10^6}{r_s^2}\,\frac{-\tfrac12\nabla_x^2\ln\Psi\ \text{terms}+r_s\,E_{\rm Ewald}(x)}{N}\ \mu{\rm Ha/e},\qquad x=R/r_s$$

**Symbols:** $R$ electron coordinates in bohr, $x$ scaled coordinates, $r_s$ density parameter, $N$ electron number, $E_{\rm Ewald}(x)$ the Ewald potential sum in scaled units. The wavefunction $\Psi(x)$ is written entirely in scaled coordinates (cell side fixed in $x$).

**Holds when:** every parameter of $\Psi$ is defined in scaled units. Then $|\Psi(x)|^2$ is $r_s$-independent: a direct bank sampled at one $r_s$ is an exact direct sample at every $r_s$, and only $E_{\rm loc}$ changes, through the kinetic ($1/r_s^2$) and potential ($1/r_s$) weights. Per config, $-\tfrac12\nabla^2$ part can be recovered from $E_{\rm loc}$ at the sampled $r_s$ plus the Ewald sum, so no new sampling is needed for a frozen transfer.

**Translation gain:** the potential is translation-invariant, so a translation-projection gain measured at $r_{s0}$ scales as $(r_{s0}/r_s)^2$ for the same frozen state and bank.

**Caveat:** frozen is not optimal. At BCC54 (N-01) correlation coefficients wanted to grow roughly like $90/r_s$ going 90 to 50 (backflow x1.5 gained 23, density x2 gained 16 uHa/e, reweighted); orbital-width changes collapse reweighting ESS and need direct sampling. Cusp slopes in scaled coordinates scale with $r_s$, so a frozen state has the wrong cusp away from its fitting density.

**In the code:** research/n01-yardstick/eval_yardstick.py on branch muse-n01-sc54-yardstick-20261223 at f73e2e7.
