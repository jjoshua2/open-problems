---
item: X-o31-spin-motion-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T04:30Z
branch: x-o31-spin-motion-muse
---

**Plan:** O-31 still-open falsifier: add a spin-mode oscillator with spin-dependent motion factor to the charge-only model (own code, continuum q integral), scan spin-motion strength and polarization zeta, measure drift of I(zeta)/I(0)-1 vs the charge-only ~0.3-1.6% baseline. Library checked first (interaction-spin-independence, collective-oscillator-costs via INDEX text search; library/lib.py not run, cloned index tripped execution-risk check). FAILED/OVERTAKEN searched: no spin-dependent-motion I test.

**What would count as success, and as failure:** Success = spin-dependent motion breaks I spin-independence by a resolved amount scaling with spin-motion strength (drift >> charge-only baseline at matched rs), giving a quantitative falsifier/predictor for archived ~7% spread. Failed = drift stays at charge-only level for all reasonable spin-motion strengths. Inconclusive = measured but inside numerical/model uncertainty. Unresolved = not measured/blocked. No PR unless a real-cell state improves; expect research-only.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; O-31 derived charge-only cancellation and named spin-dependent motion as the untested falsifier.
