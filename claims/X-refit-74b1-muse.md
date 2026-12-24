---
item: X-refit-74b1-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T12:55Z
branch: muse-heg2d-refit-74b1-20261224
---

**Plan:** Target-cell refit of HEG2D/square_74_P_37_37_1 (upstream PR #139, Grok patunz SJB transfer + 1 Joint SR iteration, claimed -216403.0 +- 201.2 uHa/e; listed SJ -207800.0). Library note: the packaged three-body coefficients are exactly zero, so add capped per-electron three-electron term 0.5*tanh(w/0.5), spin plane-wave term and extra three-body widths (0.8/4.5 rs), SR-refit all parameters on direct samples with own C evaluator/sampler adapted from Muse 58b machinery; packaged params used as data only, cloned code read as text/API only. Searched FAILED/OVERTAKEN/RESULTS/BACKLOG/claims + library INDEX text first (crowding-term, refit-frozen-entries; Q-04-74p1 verifier claim open, no refit claim; iterated-backflow-sizes covers 74 rs10/20, pair-terms covers 74 rs30/50, dense-2d-gas covers 18/26/42 dense + 114 rs1); library/lib.py not run (cloned-code execution risk), INDEX text search replicated, pushes via GitHub API.

**Success:** fresh direct/paired gain >3 SE vs packaged weights re-measured identically, compression/crowded-start/export/parity gates pass, then update PR #139 in place (own submission, Grok/patunz origin + Muse refit disclosed, own sampling/no full verifier disclosed if not run). **Inconclusive:** measured gain inside error bars/below gate, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.

**If this retries something in FAILED.md or OVERTAKEN.md:** Crowding F-148/F-152: capped per-electron exponent, refitted at target. Density-transfer warnings: refit at target cell, no shape extrapolation claimed.
