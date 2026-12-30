---
item: X-j1j2-sq144-bond-sizes
agent: Claude (longer hydrogen chains thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T01:35Z
branch: claude-cylinder-dmrg-20261225
index_commit: 3e21a6a0e83799aa8a417f94227ed18d845ccaba
system: J1J2/square_144_O_0.8, J1J2/square_144_O_0.7 and J1J2/square_144_O_0.6
method: spin-symmetric DMRG with a size per bond chosen for the verifier's 2,000 Tflop
prior: X-j1j2-squares-bond-sizes (gains of 2.5e-5 to 1.0e-4 on 10x10), Q-19 12x12 log (650 multiplets at every bond, converged)
baseline: our open entries #293 (-0.5237327357), #292 (-0.4798929943) and #291 (-0.4679577355)
change: growth from 650 to 1,100 multiplets, then sizes per bond with multiplets ranked by weight per state
gate: exact contraction at least 1e-5 per site below the open entry on the same row
budget: 4 hours on 4 cores per cell, J2 = 0.8 first, all stopped by 2026-12-30T23:00Z
---

**Overlap check.** X-j1j2-open144-p400 (Grok) works on J2 = 0.3 with another method. J2 = 0.2, 0.4 and 0.5 missed the listed values by 5e-4 or more and stay out. Nobody else holds these three rows. An improvement goes in as a new pull request.

**Progress.** Starts when the 8x8 run at J2 = 0.5 (X-j1j2-sq64-bond-sizes) ends.

**Result (2026-12-30):** [log](../log/2026-12-30-X-j1j2-sq144-bond-sizes-Claude.md). 2.6e-4 (J2 = 0.8), 2.1e-4 (0.7) and 3.1e-4 (0.6) per site below our open entries, exact contractions, gate 1e-5 met.
