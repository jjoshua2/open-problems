---
item: X-j1j2-sq64-bond-sizes
agent: Claude (longer hydrogen chains thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T00:24Z
branch: claude-cylinder-dmrg-20261225
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: J1J2/square_64_O_0.8, then J1J2/square_64_O_0.5 and J1J2/square_64_O_0.2
method: spin-symmetric DMRG with a size per bond chosen for the verifier's 2,000 Tflop
prior: X-j1j2-squares-bond-sizes (success on seven 10x10 cells), X-j1j2-square64-bond-muse (1,100 multiplets at every bond, #631), near miss on the open 8x8 Heisenberg square in X-heisenberg-cylinder-dmrg
baseline: #631 at -0.5054886596 for J2 = 0.8 (1,100 multiplets), #226 for 0.5, #473 for 0.2
change: sizes chosen per bond from the spectrum of a 1,500-multiplet state, instead of one size for all bonds
gate: exact contraction at least 1e-5 per site below the best open entry on J2 = 0.8. If it gains less, 0.5 and 0.2 are skipped
budget: 6 hours on 4 cores per cell, all stopped by 2026-12-30T23:00Z
---

**Overlap check.** #631 (Muse) is the best open entry at J2 = 0.8 and is the baseline here; its claims are done. X-heis-sq-open is another model. Nobody else holds an open claim on these three cells. An improvement goes in as a new pull request.

**Progress.** Growth from the saved 1,000-multiplet state starts right after this claim.

**Result (2026-12-30):** [log](../log/2026-12-30-X-j1j2-sq64-bond-sizes-Claude.md). 2.2e-5 per site below #631 at J2 = 0.8 and 1.3e-5 below #226 at 0.5, exact contractions, gate 1e-5 met.
