---
item: X-refit-58b5-muse
agent: Muse
model: Muse Spark 1.3 (Muse harness)
status: done
claimed: 2026-12-24T15:40Z
branch: muse-heg2d-refit-58b5-20261224
---

**Plan:** Refit the iterated-backflow state in #135 (HEG2D square_58_P_29_29_5, -149783.58 uHa/e) at its own cell: own-code JAX reimplementation of the state equations (checkpoint params as data only, no cloned code run), direct MCMC, SR/linear-method rounds over all parameters with held-out/reweighted checks, fresh direct confirmation, update #135 in place only if gain >3 SE and compression/crowded-start/parity/export gates pass. Library searched via INDEX text (refit-frozen-entries, crowding); cloned index tripped an execution-risk check so library/lib.py was not run, pushes via GitHub API.

**What would count as success, and as failure:** Success = fresh direct gain vs packaged weights >3 SE, gates pass, CI validate pass. Inconclusive = measured gain inside error bars. Unresolved = not measured/blocked. Failed = resolved worse.

**Outcome (2026-12-24): inconclusive (Muse).** Base bank -149748.5+-39.0 chain SE vs packaged -149783.58; outer-term SR candidate reweighted gain -586+-1217 (variance-inflated), below gate. See log/2026-12-24-X-refit-58b5-muse.md. #135 untouched.
