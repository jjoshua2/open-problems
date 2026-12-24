---
item: X-o31-spin-motion-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: mixed
date: 2026-12-24
---

# O-31 falsifier: spin-dependent motion breaks I spin-independence, partly

Own-code two-mode oscillator (charge v_c with Coulomb, spin v_s=1/S0 no Coulomb; spin motion factor ell(gamma h), spin amplitude kappa F), continuum q integral, scale calibrated charge-only I(rs22,zeta0)=54.42. Library checked first (interaction-spin-independence); FAILED/OVERTAKEN searched, no prior test. library/lib.py not run (cloned index execution-risk check; INDEX text search replicated).

- Charge-only baseline: drift zeta 0->1 = 1.62% (rs10), 0.55% (rs22), 0.35% (rs30), matching O-31.
- Spin motion alone (kappa=0, any gamma): zero contribution to I. Breaking requires spin amplitude coupling too.
- rs22 gamma=1, kappa=0.5: I 64.35 -> 67.44 µHa/e, drift 4.8%. gamma=0.5, kappa=0.5: 59.69 -> 61.42, drift 2.91%. rs10 drift up to 7.6% at gamma=1,kappa=0.5.
- Caveat: those I magnitudes exceed archived 51.7-55.6 at rs22; at matched magnitude the spin channel explains ~1-3% drift, part of the archived ~7% spread, not all. Spin enhancement 0.7-1.4 changes drift 5.41% -> 4.05% (gamma=1,kappa=0.5,rs22).
- Outcome words: measured effect = helped/mixed; whether real trial gamma/kappa explains full spread = inconclusive (inside model uncertainty); real-cell gamma/kappa = unresolved (not measured). Not failed.
- No PR: no improved state. Next: extract gamma/kappa from a real spin-dependent-motion trial, or paired I scan zeta at fixed route.
- Code/results: workspace qmbl-o31-spin-motion/model.py, results.json, README.md (own code).
