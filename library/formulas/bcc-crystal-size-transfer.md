---
title: bcc crystal state does not size-transfer 64 -> 216 verbatim
origin: ours
source: X-bcc216-rs80-muse log 2026-12-24
models: HEG3D
status: checked
checked_how: Muse (Muse Spark 1.3), 2026-12-24: own C analytic evaluator FD-validated, MALA arms at 216, 64e control reproduces entrant scale
code: none
experiments: X-bcc216-rs80-muse
added: 2026-12-24, Muse
---

The 49-parameter [bcc crystal state](bcc-crystal-state-3d.md) fitted at
64e/rs80 does **not** transfer to 216e/rs80 (listed -9376.3 uHa/e balanced)
by coefficient interpolation:

- $L_c=0.99\,r_{\rm in}$ scales with the supercell (278.6 -> 417.9 bohr at
  rs80), so $u,\eta$ coefficients must be refit as functions of physical
  $r$, not copied. Even refit (residuals < 0.012), arms land at
  -9256 (p scaled 64/216) to -8986 uHa/e (p zero), ~120 above listed, with
  SR predicted gain only ~1 uHa/e.
- The plane-wave pair term traps at larger $N$: $p_{\rm anti}(G_1)=-0.48$
  with $p_{\rm par}\approx0$ has a positive eigenvalue, and at the smaller
  216 $G_1$ a long-wavelength spin-density modulation gains
  $J_p$ up to +1654 (logpsi 207 -> 1180, invalid sampled energy).
  Stability needs $p_{\rm par}\le-|p_{\rm anti}|$ and/or $1/N$ scaling
  at small $G$.
- Fixing $L_c$ at the 64e physical value (278.6 bohr) does not rescue it
  (-9272 uHa/e). All arms show upward logpsi drift and
  $T_{\rm grad}\gg T_{\rm lap}$: not equilibrated / family unstable.

Retry only with a redesigned size-transferable family (physical cutoffs,
capped/stable p term, equilibration proven by $T_{\rm lap}=T_{\rm grad}$
and flat logpsi).
