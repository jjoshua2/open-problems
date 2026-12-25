---
item: X-hubbard-stripe-shift-sum
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
status: done
claimed: 2026-12-24T21:00Z
branch: claude-n04-spin-order-sum-20261223
---

**Plan:** Sum the 6x16 stripe state of #225 (42+42, U = 8) with its two-body response over the 8 shifts along the stripe direction, and train all numbers through the sum. This is the step that [X-hubbard-lattice-averaging](X-hubbard-lattice-averaging.md) named next, on another cell. A shift by 8 only flips the moments, which the sum over spin orders already contains. 6x32 follows only if 6x16 gains. The 8x16 cell at t' = -0.2 stays free. CPU only.

**First test, own sampling:** without training the sum gains about 0.0007 on 6,144 samples. Neighboring shifts overlap by 0.71 to 0.73, the shift by half a stripe period by 0.03.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below -0.75935 (#225) from two full verifier runs, with a run time the leaderboard can measure. Failure is a trained gain below 0.0005.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. N-04 summed the two spin orders and found nothing, this sums the positions of the stripes.

**Update 2026-12-25, 01:45 UTC:** on fresh samples the untrained sum gives -0.76016(13), 0.0008 below #225. 40 training steps through the sum (4,096 samples each) gave -0.75987(14), so training adds nothing here. Two verifier runs of the untrained sum are under way.

**Update 2026-12-25, 08:00 UTC:** 6x16 is done, -0.760047(24) from two verifier runs ([log](../log/2026-12-25-X-hubbard-stripe-shift-sum-CLAUDE.md)). 6x32 is tested next.

**Update 2026-12-25, 14:50 UTC:** closed with 6x16 done. 6x32 was not started and is free to take: `proj.py` on the 6x32 state first, and go on only if the gain is above 0.0002. We expect 10 h or more per verifier run on 4 cores.
