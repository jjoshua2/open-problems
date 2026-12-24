---
item: X-o14-3d-width-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T04:55Z
branch: muse-o14-3d-width-20261224
---

**Plan:** Carry O-14 Gaussian width/amplitude scaling to 3D in the same quadratic RPA mode model (own code): derive b(N) for fixed width/rs, alpha_opt(N,rs) at scaled vs fixed b, and the rs exponent of alpha from 3D RPA 1/S. Library checked first (gaussian-width-amplitude-scaling, carry_tried: no); FAILED/OVERTAKEN searched, no 3D carry attempt.

**What would count as success, and as failure:** Success = alpha_opt N-independent within 2% at b proportional to N^(2/3) over N=14..246, rs=5..100, with a clean rs power law capturing >=99% of quadratic gain; fixed b degrades as in 2D. Failure = alpha_opt drifts >5% with N at scaled b, or no single rs exponent captures >=97%. Inside those bands = inconclusive (measured, below gate); no usable number = unresolved. Research only, no PR (no real state measured).

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No retry; O-14 still-open 3D carry (library page says carry_tried: no). The 74/30 real-state alpha test remains open separately.
