---
item: X-refit-57p75-ext49-fix-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: mixed
date: 2026-12-25
---

# 57P/rs75 ext49 correction refit — mixed (Muse)

All five rs75 ext49 siblings were already done (21 failed, 37 failed, 57 claimed
helped, 69 helped #181, 113 inconclusive); grepping claim contents shows Claude
X-iterated-backflow-polarized (active) covers all of them. The 57 claim was
invalid: its kernel used a fixed 320-bohr Ewald real-space cutoff at L~1003 bohr,
omitting positive real-space sum. Claimed correction first (`255f5b6`).

Corrected kernel (cutoff 1.4*Lbox, rng_u denominator verified): seed density-scaled
from 57P/rs30 ext49 sampled -13399.86+-9.12 uHa/e (vs invalid -13595.03, a 195
bias). 5 SR rounds (64x64 banks): -13394.84, -13437.36, -13449.37, -13465.88,
-13464.54. Fresh confirmation params-r4: **-13463.96+-2.44 uHa/e** (64x64, chain
SE, sd 33.7); Polyak avg345 -13463.05+-2.58; seedB (69-scaled) -13450.8+-3.24.
Candidate is ~7.6 above the valid entrant -13471.58+-0.65, so no new state
submitted (failed as a refit). Ewald alpha-independence: alpha*L=3/5/7 agree to
3e-8 Ha total on 16 configs, kernel matches independent sum exactly at alpha*L=5.
library/lib.py not run (cloned-code execution-risk), INDEX text search replicated.

Correction applied: PR #177 entry files restored to the valid Q-16 entrant
(commits 3653375, b133abf, bc44da1), title/body disclose the withdrawn invalid
-13670.05 claim, CI validate pass, mergeable. Own sampling only, no full verifier
run. Workspace ~/workspace/qmbl-refit-57p75-fix-muse/
Retry: iterated-backflow/pair-motion form (Claude claim), not plain ext49;
audit any kernel with a fixed-bohr Ewald cutoff at large L.
