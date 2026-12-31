---
item: X-hubbard-14x16-three-positions
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
model: Claude (Claude Code)
status: paused
claimed: 2026-12-30T23:19Z
branch: claude-u12-response-20261224
index_commit: 3776fb1d040adde1bb72a5c429af984ce3f2b50e
system: Hubbard/rectangular-14x16_224_P_98_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: Q-22 (MISSED.md), X-hubbard-16x16-stripe-shift (success), X-hubbard-three-positions (success), X-hubbard-14x16-joint (the parent, a tie)
baseline: states/u8_14x16.npz at commit eaaa6be39de6619ab669446203351811a54cd0f5, own sampling -0.75835(6) per site, listed -0.758299(43)
change: three copies of the frozen parent shifted by one site across the stripes, fixed weights
gate: 8,192 samples of the parent, 128 chains, fixed beforehand; go on if the energy of the sum minus the parent on the same samples is below -0.00015 per site and beyond 3 standard errors
budget: screen about 20 minutes on 4 cores; if it passes, a resumable research pair (verify.py pair), about three times the cost of the parent
---

**Overlap check.** No open claim names 14x16. 6x64 and 16x16 belong to other claims. This is the first cell of Q-22; the other cells of Q-22 stay free.

**Forecast before the run:** the total gain on other cells is 0.056 to 0.074, so about 0.0003 per site here.

**2026-12-31, 00:05 UTC.** The screen passes narrowly: -0.000156(47) per site. The research pair is started and resumable. See the log.

**2026-12-31, 02:05 UTC: paused** to save usage. First sampler at 24,576 of 131,072 samples: -0.75856(7), listed -0.758299(43). About 15 hours of the pair are left; resume from the saved progress (log).
