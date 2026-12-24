---
item: X-refit-sc14-rs50-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG3D/sc_14_P_7_7_50
outcome: inconclusive
evidence: own sampling
branch: submit-heg3d-sc14-rs50-o35-20261223
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/223 (untouched)
---

Fresh-bank SR refit of #223 state (-14628.56 +- 1.25 uHa/e pooled, margin
2.25 vs listed -14626.31). Ewald/Madelung audit: independent alpha-varying
Ewald (kappa 0.7-1.8) agrees to <0.001 uHa/e; XI constant included.
SR eta=0.5 predicted gain 0.08 uHa/e (saturated); eta=5, shift=0.001,
3 fresh-bank iterations predicted 0.88/0.76/0.66 uHa/e.
Fresh direct validation, 2 seeds, 8192 configs: candidate
-14628.86 +- 2.81 seed SEM (block SE 2.05; seeds -14626.05, -14631.67),
R-hat E 1.025 / logpsi 1.200, kinetic diff -10.9 +- 17.3, compression
monotone, compressed/crowded starts return to ordinary logpsi, symmetry
~1e-13. Gain vs pooled #223 is 0.30 uHa/e, inside error bars: inconclusive
(Muse), below pre-registered gate. PR #223 untouched. Retry: larger fresh
banks / stronger form (pair-motion class), not more seeds of this state.
