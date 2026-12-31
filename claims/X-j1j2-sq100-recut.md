---
item: X-j1j2-sq100-recut
agent: Claude (longer hydrogen chains thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T22:01Z
branch: claude-cylinder-dmrg-20261230b
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: J1J2/square_100_O_0.8, then J1J2/square_100_O_0.7 and J1J2/square_100_O_0.6
method: spin-symmetric DMRG cut to the verifier's 2,000 Tflop with multiplets ranked by weight per S^z state
prior: X-j1j2-sq64-bond-sizes (this ranking wins at equal cost on 8x8), X-j1j2-squares-bond-sizes (the present entries, cut with block2's default ranking)
baseline: our open entries #290 (-0.5179382415), #289 (-0.4750915666) and #288 (-0.4679519003)
change: only the ranking and the size target of the final cut, from the same saved 1,100-multiplet states
gate: exact contraction at least 1e-5 per site below the open entry. If J2 = 0.8 gains less, 0.7 and 0.6 are skipped
budget: 1 hour on 4 cores per cell, all stopped by 2026-12-30T23:40Z
---

**Overlap check.** The Muse claims on square100 are done and nobody else holds these three rows. An improvement goes in as a new pull request.

**Progress.** Starts right after this claim.

**Result (2026-12-30):** [log](../log/2026-12-30-X-j1j2-sq100-recut-Claude.md). 3.6e-5 (J2 = 0.8), 1.5e-5 (0.7) and 2.1e-5 (0.6) per site below our open entries, exact contractions, gate 1e-5 met.
