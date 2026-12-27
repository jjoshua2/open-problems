---
item: X-tfising-open-cpu
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T05:22Z
branch: hubbard-x-tfising-open-cpu-20261227
---

**Plan:** 2D TFIsing square rows with no open upstream PR: square_144_O_2, square_400_O_3, square_64_P_3.05 (square_64_O_3 has #160, square_100_O_3 has #161, square_256_P_3.05 has #286, so skipped). Positive Jastrow + learned-filter state (the Q-19 code) with stochastic reconfiguration, plus Lanczos steps, on CPU.

**What would count as success, and as failure:** Success: a state more than 3 SE below the listed value on two independent seeds, Hill > 2.2. Failure: energies that stay above the listed value or inside 3 SE. Earlier results to beat or confirm: F-184 (12x12 h = 2, DMRG chi 1024 is 4e-6 above listed) and F-185 (20x20 h = 3 and 8x8 periodic h = 3.05, no entry).

**If this retries something in FAILED.md or OVERTAKEN.md:** F-184 and F-185. Difference: Lanczos steps on top of the sampled state, and a fresh check of the 3-SE rule with the listed sigma.
