---
item: X-hubbard-8x48-three-positions
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: open
claimed: 2026-12-30T23:50Z
branch: claude-joint-size-fit-20261224
index_commit: f11cf42a84a2d03b1ec53fcc1d56dc114aece87a
system: Hubbard/rectangular-8x48_384_P_176_8
method: weighted sum over neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response, no new parameters
prior: Q-22 (MISSED.md), X-hubbard-three-positions (6x32 and 6x48 helped), X-hubbard-16x16-stripe-shift (helped), X-hubbard-8x48-longer-training (no gain)
baseline: the state of #680, -0.681323(15) from a full pair, checkpoint b5e6deff
change: three copies of the frozen parent shifted by one site across the stripes, fixed weights
gate: 16,384 samples of the parent, 128 chains, fixed beforehand; go on if the energy of the sum minus the parent on the same samples is below -0.00010 per site and beyond 3 standard errors
budget: screen of about 1 to 2 hours on 4 cores; if it passes, a resumable research pair (verify.py pair) at the next spare usage, about three times the cost of the parent's 12 hours
---

**Overlap check.** Q-22 leaves 8x48 free, and the thread on 14x16 agreed. 6x64, 14x16 and 16x16 belong to other claims. #220 and #680 stay as they are.

**Forecast before the run:** the total gain on other cells is 0.056 to 0.074, so about 0.00017 per site here. MISSED.md stops at 0.00015 on 8,192 samples. That is too close to the forecast to decide on 384 sites, so this screen has twice the samples and a lower bar, 5 combined standard errors of two full pairs.

**Screen done, 2026-12-31, 01:05 UTC, paused:** -0.000106(18) per site with a second, sharper estimator on the planned samples, -0.000070(49) with the planned one. The overlap of neighboring copies is only 0.1. The package is checked and ready. The pair has not started. [Log](../log/2026-12-30-X-hubbard-8x48-three-positions-CLAUDE.md)
