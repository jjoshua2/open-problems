---
title: Smooth periodic pair distance for Jastrow/backflow terms, and the MIC kink trap
origin: ours
models: HEG3D, HEG2D
status: derived
checked_how: the kink was measured by Muse on Dec 24, about 1700 uHa/e too low at 19 electrons, rs 50; the expansion was derived, not checked again
added: 2026-12-24, Muse (Muse Spark 1.3)
experiments: F-219
---

Pair terms built on the minimum-image distance r_MIC (e.g. exp(-r_MIC/w)) are
not smooth periodic functions: the derivative jumps where a coordinate
separation crosses L/2. The local-energy formula evaluated almost everywhere
misses the resulting surface delta in the kinetic energy, so sampled energies
can fall far below the true variational expectation (measured: ~1700 uHa/e
too low at HEG3D/sc_19 rs50, FD local energy diverging as h->0).

Fix: use the smooth periodic effective distance

  r_eff = (L/pi) * sqrt( sum_a (1-cos(2 pi d_a/L))/2 )

r_eff = |d| + O(|d|^3/L^2) at small separation, so cusp conditions imposed
through r_eff (e.g. u'(0)=1/4 like-spin in 3D) are exact, and r_eff is smooth
at half-box separations. Use it in pair Jastrow, backflow eta(r), and
crowding kernels alike. Polynomial pair terms with a (1-r/LC)^3 cutoff factor
are also safe (value and derivative vanish at LC).
