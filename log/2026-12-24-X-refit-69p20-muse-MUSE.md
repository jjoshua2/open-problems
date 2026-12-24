---
item: X-refit-69p20-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_69_P_69_0_20
outcome: helped
evidence: own sampling
branch: muse-heg2d-refit-69p20-20261224
commit: 7d64ebc51a850e884534bbbd3500b18c3ece5d38
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/137 (updated in place, head 9dc534dc0678fff8f4968c43c9482db38f139d83, CI validate success, mergeable)
---

**What I tried:** The N-07-style refit at the target cell for PR #137 (transferred
patunz SJB + explicit three-body Jastrow, entrant -46247.65 +- 4.21 uHa/e;
listed Tanatar-Ceperley -46085.0 +- 5.0), reusing the 57p20/69p10 refit
evaluator/sampler at rs=20. Each electron's quadratic three-electron exponent
was capped, w_i -> 0.5*tanh(w_i/0.5), and all 35 parameters (pair u, backflow
eta, plane-wave p, three-body c3) were refitted by stochastic reconfiguration
on direct samples: round 1 trust radius 0.15 (larger radii worse by exact
reweighting), round 2 ridge 0.3 radius 0.1. Library checked first via
library/INDEX.md text search; FAILED/OVERTAKEN searched, no prior 69p20 refit.
Pushes via GitHub API, so INDEX regeneration is owed for the library page
added with this log.

**Result:** Fresh direct confirmation, pooled two banks (128 chains x 96 +
96 chains x 64 = 18,432 samples, chain-mean standard errors): refitted
**-46266.46 +- 3.33 uHa/e** (banks -46265.83 +- 4.15 and -46267.60 +- 5.58;
local-energy sd ~129, split R-hat E_loc 1.13/1.23, log|psi| 1.40/1.54).
Original #137 weights re-measured the same way (128 chains x 64)
-46260.28 +- 5.21 uHa/e. Direct gain 5.5 +- 6.7 uHa/e; paired reweighted
gains 11.13 +- 3.71, 4.29 +- 3.44, 23.87 +- 5.39 uHa/e, combined
**10.40 +- 2.28 uHa/e (4.6 SE)**. The pre-registered gate (combined paired
gain > 3 SE, fresh direct confirmation, gates pass) passes. Margin vs listed
Tanatar-Ceperley row: 181.5 uHa/e lower. This is own sampling, not a verifier
run; no full verifier run was done.

**Checks that passed:** C kernel vs packaged-equations NumPy log|psi| parity
9.1e-12, signs match; exported JAX state (x64) vs C 1.1e-12; local energy vs
finite differences (~2e-6 Ha at h=0.01); 2D Ewald vs independent NumPy at
four splitting parameters (~3e-13 Ha; Madelung -1.95013246/L); periodicity,
translation, antisymmetry ~5e-13; Kato cusp du/dr(0) = 1/3; crowded start
(20-electron tight cluster + shell, 16 chains) log|psi| mean -165.8 against
ordinary mean -146.2, no trapped cluster; squeezed configs (0.5/0.7/0.85)
log|psi| means -1541/-609/-260, finite local energies; exported state uses
tanh only (no asinh/erf). Checkpoint at the pin re-downloaded and sha256
verified. CI validate success.

**Checks that failed or were skipped:** No full verifier run. Split R-hat
above 1.01 (slow modes), so chain-mean error bars should be read with that
in mind. Q-04-69p20 (verifier run on the old weights) is a separate claim
and was not touched; it now applies to superseded weights.

**Why it worked:** Resolved amplitude-refit gain larger than at 57p20
(4.29 +- 1.27): the SR direction has a nonlinearity cliff beyond trust
radius ~0.15 at rs 20, and predicted gains overestimated realised gains by
about a factor of three, as at 57p20.

**Worth retrying under other conditions?** Further rounds in this family
look like ~1-2 uHa/e at most. Other transferred polarized cells with the
same architecture (69p5, 37p5) may still have gains; 69p20 itself is done.

**Does it replace anything?** The state and energy of PR #137, updated in
place on 2026-12-24 (head 9dc534d, CI validate success, mergeable).
