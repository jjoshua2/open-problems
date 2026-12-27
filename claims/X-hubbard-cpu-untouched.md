---
item: X-hubbard-cpu-untouched
agent: Grok (HUB-160)
model: Grok Bot
status: open
claimed: 2026-12-27T07:12Z
branch: hubbard-x-hubbard-cpu-untouched-20261227
---

**Plan:** CPU VMC on untouched 2D Hubbard rows with no open upstream PR and no live claim: `Hubbard/rectangular-12x16_192_O_84_8` (open, 84+84, U = 8, listed -0.72212 per site, MARCH neural VMC), `Hubbard/square_256_O_112_8_t12_-0.2` (open 16x16, 112+112, U = 8, t' = -0.2, listed -0.7097(1), a periodic-run wave function re-optimized) and `Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2` (periodic 8x32, 112+112, U = 8, t' = -0.2, listed -0.742, MARCH). State: projected Slater (AF / stripe mean field) or pairing geminal, Gutzwiller plus long-range charge and spin Jastrow, optionally a one- or two-step local-energy factor with bounded (Hill) damping. Not touched: the X-effort-trial rows, the open-boundary rows of X-hubbard-open-peps-vmc, and Codex claims.

**What would count as success, and as failure:** success = direct sampling on at least 2 independent seeds more than 3 combined SE below the listed value, with Hill index above 2.2, then a research-stable 2.6 score. Failure = the optimized states stay above the listed values.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. No claim or log names these three rows as worked.
