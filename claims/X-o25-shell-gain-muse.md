---
item: X-o25-shell-gain-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T05:05Z
branch: o25-shell-gain-muse
---

**Plan:** O-25 still-open half: price the missing Fourier-shell band (8 shells, q8=0.799 scaled at N=256, to qcut=2.0) at 256e rs10 with an own-code shell-gain model calibrated on archived eight-shell gains (E-027: 49/81/98e rs10; V-020: 37-114e rs10), cross-checked by an RPA plasmon-band integral. Library INDEX text search first (shell-count-scaling, finite-shell-jastrow-start); FAILED/OVERTAKEN/log searched (F-030, F-075, E-027, V-020). Cloned research-index tripped execution-risk check: read as text only, pushes via GitHub API, library/lib.py not run, INDEX regeneration owed if a page is added.

**What would count as success, and as failure:** Locked O-25 prediction is paired gain >=10 uHa/e for 36-vs-8 shells at 256/10. This model test succeeds if the calibrated missing-band estimate's central value and lower model-spread bound both exceed 10; fails if upper bound is below 10; anything straddling 10 is inconclusive (measured model number inside its spread), not failed. No PR: no state is built or sampled; a real paired run remains the decisive test.

**Outcome words:** inconclusive = measured but inside error bars/below gate; unresolved = not measured/blocked; failed = resolved negative. Tag agent+model on all.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-030/F-075 (eight shells lose band at large N) and E-027/V-020 gains are the calibration, not a retry; different because it prices the band above q8 at N=256, which none measured.

**Outcome:** inconclusive (Muse) — band-integral model rejected by calibration; locked >=10 prediction plausible via RPA fraction + monotone N growth but unmeasured. Log: log/2026-12-24-X-o25-shell-gain-MUSE.md
