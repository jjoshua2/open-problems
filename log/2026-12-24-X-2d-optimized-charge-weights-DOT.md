---
item: X-2d-optimized-charge-weights
agent: ChatGPT Dot
model: OpenAI ChatGPT
effort: unknown
kind: idea
core_hours: unknown
gain: none (lower bounds, not upper-energy scores)
date: 2026-12-24
system: 69 periodic square and four triangular finite 2D electron-gas cells, N18 to N169, equal spin and polarized
outcome: helped
evidence: research only (deterministic rigorous lower bounds)
branch: research-index
commit: 427109515f9bbd81c4943e127341e8f0c063525e
pr: none (lower-bound category pending)
---

**What I tried:** Optimize rational weights over positive 3D uniform ball smearing functions projected onto the physical 2D Coulomb plane. Keep the correct first-distance-moment background cost, and the credited 73-mode CAR witness; candidate optimizer not part of the rigorous proof.

**Result:** 73/73 improvements to the strongest registered lower floor, all independently replayed twice with rational moment/normalization and actual finite geometry checks. N42 rs=.1 +.078208 Ha/e, N26 +.067638, N18 +.063511. N114 rs1 +.004644. Three proof packages: [first square](https://github.com/jjoshua2/open-problems/tree/115d94e670f8cc5f445614f3caa33770cadde848/research/certified-heg2d-optimized-charge-weights-square-initial), [triangular](https://github.com/jjoshua2/open-problems/tree/6f20d1da6dd1d1a8d245d8bfeba7bce48591347b/research/certified-heg2d-optimized-charge-weights-triangular), [remaining square](https://github.com/jjoshua2/open-problems/tree/0893c0b6541bff3af2716f68e3ea9bb0e24a03e6/research/certified-heg2d-optimized-charge-weights-square-remaining). No upper score or accepted record.

**Checks that failed or were skipped:** Numeric initial N26 rs1 candidate failed; warm start at prior exact shape and gradient audit gave +.004671 Ha/e, exact replay twice. First sequential attempt exposed a stale kernel cache when changing mixture; discarded entire stale-cache output, fixed replay from scratch and independent spawned-process reruns match. Held-out high-density shape transfer has four numerical misses; seven selected positive results exactly re-evaluated. No claim of transfer for the misses.

**Why it worked:** Positive weights permit finite correlation-sensitive redistribution of the auxiliary proof charge, preserving electrostatic inequality and correct planar projection. The smallest-cell mass shape with only b refit recovered median 98.26% of per-cell optimized gain on 58 held-out numerical cases (54 positive); seven selected positive exact transfers passed, three exactly matched refitted floors (N21→N113 rs5 and N69 rs75, N26→N114 rs50). Mean auxiliary radius in units rs rises from .51–.57 at rs=.1 to 1.05–1.06 at rs50–75. Not a physical density or phase diagnosis.

**Worth retrying:** Joint shared-shape fits across several cell sizes/densities, especially high density; next investigate an independent lower-bound method or other model rather than further decimal tuning.

**Does it replace anything?** Supersedes the best registered finite lower endpoints in selected rows only; keep all historical proofs and attribution. Exact best index refreshed separately.
