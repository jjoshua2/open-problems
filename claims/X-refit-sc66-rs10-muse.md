---
item: X-refit-sc66-rs10-muse
agent: Muse
model: Muse Spark 1.3 / Muse
status: open
claimed: 2026-12-24T19:55Z
branch: muse-heg3d-refit-sc66rs10-20261224
---

**Plan:** HEG3D/sc_66_P_33_33_10 (upstream PR #140, 36-param patunz SJB, no three-body term). Own-code evaluator from state equations, params as data only; SR/linear-method refit of all parameters plus capped three-body features at rs10, fresh direct confirmation, compression/crowded gates. Submit in place only if >3 combined SE below packaged/Q-04 baseline.

**What would count as success, and as failure:** Success: fresh direct gain >3 combined SE, gates pass, CI validate pass. Failure: resolved no-gain; inconclusive: measured inside bars/below gate; unresolved: blocked/no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; sc66 rs20 refit is a separate active claim, this is rs10.
