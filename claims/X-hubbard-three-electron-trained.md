---
item: X-hubbard-three-electron-trained
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6 (Claude Code)
status: done
claimed: 2026-12-30T04:36Z
branch: claude/project-thread-lvyxf2
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: Hubbard 4x4 periodic 5+5 electrons at U = 2, 4, 8 (exact sums), then Hubbard/square_64_P_25_4, Hubbard/square_144_P_60_4 and Hubbard/square_144_P_60_2
method: three-electron motion as a backflow term (second difference of the band energy times two pair amplitudes) inside the trained conditioned backflow state with two-body response
prior: E-435, X-three-electron-motion, X-blind-triples-orbits (free parents, helps), X-trained-hole-triples (added determinants and a density multiplier on trained parents, lost), X-triples-residual (open), F-227 (8x8 at U = 4, parent too weak)
baseline: the same trained state without the term, on the same samples
change: the orbitals of electron i at r also get, for the four neighbours a, phi(r+a) times the products of two pair amplitude differences
gate: exact cell, more than 10% of what the trained state misses. Large cells, more than 0.0003 t per site at the best strength on fresh samples and more than 3 standard errors
budget: exact cell 3 hours on 4 cores, first large cell 4 hours. Stop at 2026-12-31T03:00Z
---

**Overlap check.** X-triples-residual (Codex) is measuring its last 8x8 pair at U = 8 with 25+25 electrons. That cell and its samples are left alone here. X-trained-hole-triples added triple determinants or a density multiplier to frozen parents. Here the term goes into the orbitals, where it moves with the backflow, and the exact 4x4 cell shows first, without noise, what a trained state still lacks by excitation rank.

**Done 2026-12-30.** Failed on the exact cell, no large cell run. See [the log](../log/2026-12-30-X-hubbard-three-electron-trained-CLAUDE.md). Follow-up: X-hubbard-parent-hamiltonian-term.
