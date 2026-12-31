---
item: X-heg-share33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T20:55Z
branch: codex/heg-dilation33
index_commit: d8bb77218389904ec1f485ba19f1f0e3de5b6d20
system: HEG2D polarized triangular research tori N64 and N128 rs33 twists 10 and 11
method: Bidirectional transfer and a shared half-sum of the locked angular corrections on the 33 parents
prior: X-heg-dilation33, X-heg-range-direct, E-431, Q-06, F-011
baseline: 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4 Carry and Local. Local gains on Carry 2 .136 and .134 at 64 G and C, .162 and .103 at 128 in µHa/e.
change: No new training. Transport the 2060 raw coefficients separately by phase with per-electron centering. Also check 50 percent sharing, fixed before evaluating either. Reuse old test paths as paired diagnostics only.
gate: Compare to Local and Carry on distinct banks at both twists. A useful increment needs .01 µHa/e and three chain and maximum block errors on Carry 2 and independently on Local 0. Keep negative or discrepant results. No new phase decision.
budget: One fused first-derivative pass per bank on CPUs 16,18,20,26 nice 19, no GPU, 10 GB total. Aim under 30 minutes after the new plain pair. Stop by 2026-12-31 01:48 UTC. If too little time, log incomplete groups.
---

The current QMBL verifier pair uses square 21 at 30. No overlap with these custom triangular cells. [Original study](../log/2026-12-30-X-heg-dilation33-Codex.md) is complete. Use only the frozen fit files from 5f522603e0a9ae04d8608505231cb0bd489c65c2. For each target N take the other size M. Transport weights as is, offset times N/M before the .45 tanh. Compare target weights, the other weights, and their arithmetic mean before capping. No choosing among other coefficients or new parents. First use Carry 2, then the disjoint guided Local 0. Carry 2 and Local 0 are disjoint from both fits. Their Local performance is known. The new contrasts are post-study tests. Keep stream and bank identity, signed weights, chain deletions and start and time splits. Measures energy differences only, no fresh sampling.

**2026-12-30 23:05 UTC.** [Frozen transfer study](https://github.com/jjoshua2/open-problems/blob/ce4c4d04864f63f9da2b91b509b40709294f3b5b/research/heg-periodic-fields/dilation33/share-plan.md) ready. No new sampling or overlapping use of the allocated physical cores. Start after X-heg-fine-memory.

**2026-12-31.** Complete. Sharing improves the two separate fits. Blind substitution loses to them, most clearly at 64. See the [experiment log](../log/2026-12-31-X-heg-share33-Codex.md).
