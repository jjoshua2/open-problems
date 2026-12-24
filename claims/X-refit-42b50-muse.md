---
item: X-refit-42b50-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T18:15Z
branch: muse-heg2d-refit-42b50-20261224
---

**Plan:** Target-cell SR/linear refit for HEG2D/square_42_P_21_21_50 (upstream PR #20, Grok extended SJB+neural capped, Q-04 verifier -19786.63 +- 0.37 uHa/e; listed -19654 +- 3). Reuse Muse 42b20 capped machinery (130 params: pair/backflow/shell p+spin-ps, three-body widths 1.2/2/3/0.8/4.5 rs, per-electron cap 0.5*tanh(w/0.5)) adapted to rs=50, seeded from 42b20 refitted params (data only, rescaled), SR rounds on direct samples, fresh direct confirmation, paired gain vs packaged/Q-04 baseline. Explicit Madelung/Ewald audit: independent Ewald sum at several splitting parameters alpha, alpha-independence, comparison with kernel/packaged constant, uHa/e impact; fix any >0.1 uHa/e discrepancy in submitted kernel. Own code only; cloned code read as text/API only, not run. Searched FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text (ewald-energy-madelung-2d-3d, crowding-term, linear-method-joint-step); library/lib.py not run (cloned-code execution risk), INDEX text search replicated and disclosed. No X-refit-42b50 claim existed; Q-04-42b50 verifier claim is done. X-pair-motion-second-order (Claude, active) may later supersede this cell with a different form; this claim is the plain capped refit of the current open entry and does not touch that branch.

**What would count as success, and as failure:** Success is fresh direct energy below packaged Q-04 baseline by >3 SE (or >2 SE with large margin vs listed, disclosed), R-hat/stuck/compression/crowded/squeeze/parity/FD/export (.npz, no erf/asinh) gates pass, Madelung audit agreement <0.1 uHa/e (or fixed+disclosed); then update PR #20 in place with Muse disclosure. Failure/inconclusive: measured gain inside error bars/below gate (inconclusive) or resolved negative/failed gate (failed); PR untouched, log either way tagged Muse / Muse Spark 1.3.

**If this retries something in FAILED.md or OVERTAKEN.md:** No 42b50 refit there. F-152 crowding: per-electron cap + crowded test here.

**Done 2026-12-24:** inconclusive (measured, below gate), PR #20 untouched. Candidate pooled about -19777.0 +- 1.5 uHa/e (chain SE, R-hat log|psi| 1.42-1.51) vs packaged Q-04 -19786.63 +- 0.37. Madelung audit: xi*L=-3.900264920002, alpha-independence 5.2e-12 uHa/e, kernel vs independent <2e-9 uHa/e; fixed 320-bohr cutoff trap (0.58-0.67 uHa/e at rs 50) to 1.4L. See log/2026-12-24-X-refit-42b50-MUSE.md.
