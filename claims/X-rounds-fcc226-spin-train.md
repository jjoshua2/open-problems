---
item: X-rounds-fcc226-spin-train
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T22:10Z
branch: claude-rounds-fcc-spin-20261230
index_commit: aaf1a586fb2e603aa71ebe33c4555116a2d7eb93
system: HEG3D/fcc_226_P_113_113_40, HEG3D/fcc_226_P_113_113_50
method: refit of the spin and pair terms of the rounds state (u0, u1, c, b, cs, bs, cq) on the 226-electron cell, with exact exchanges of an up and a down electron in the training sampler
prior: X-rounds-fcc-strict-recheck (entries 564 and 565 do not hold; settled -17592.63 +- 1.45 at rs 40 and -14455.44 +- 0.71 at rs 50), X-q15-checks-226 (plain state, -17608.51 +- 0.19 at rs 40), X-fcc136-swap-energy (Codex, 136 electrons only)
baseline: states fcc_226_P_113_113_40 and _50 in research/heg3d-fcc/claude-q15-rounds/states on claude-q15-fcc-20261223
change: only the listed groups move, and the chains exchange spins while they train
gate: fresh chains with screen.py at 18f90314 (two opposite spin starts, unchanged rules) and the crowded-start test. A gain counts if settled and more than 3 combined SE below both the settled parent and the plain state
budget: about 7 CPU core-hours, rs 40 first because its loss is larger; about 11 with the rs 50 continuation; the 23:50Z stop was moved to let rs 50 finish
---

**Overlap check.** X-rounds-fcc-strict-recheck keeps 274 electrons and measured both parents. No claim on 226 electrons is open. Codex works on 136 electrons at rs 30. No change to #564 or #565.

**Result:** rs 40 refit -17636.12 +- 0.58, 27.61 +- 0.61 below the plain state on settled chains. rs 40 also passes the crowded-start test. rs 50 passes the energy part only, its crowded-start test is open: -9.60 +- 0.87 against the settled parent and -27.03 +- 0.52 against the plain state. Full pairs not run. See log/2026-12-30-X-rounds-fcc226-spin-train-CLAUDE.md.
