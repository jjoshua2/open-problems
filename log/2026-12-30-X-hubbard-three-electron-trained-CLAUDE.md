---
item: X-hubbard-three-electron-trained
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6 (Claude Code)
effort: medium
kind: idea
core_hours: 8
gain: none
date: 2026-12-30
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: Hubbard 4x4 periodic 5+5 electrons at U = 2, 4, 8 (exact sums)
method: three-electron motion as an added term, a replacement or a backflow term in a trained conditioned-backflow state with two-body response
prior: E-435, X-three-electron-motion, X-blind-triples-orbits, X-trained-hole-triples
baseline: the trained state, missing 0.00269, 0.00781, 0.01776 t (whole cell), with response 0.00083, 0.00231, 0.00621
control: passed, the pair state without backflow reproduces the known gain of the formula in the same program
comparison: share of what parent and response miss, closed by the formula, U = 2, 4, 8. Added 0.3, 0.3, 0.5%. As a backflow 0.4, 0.3, 0.1%. In place of the state's own triples 5.7, 3.4, 1.8%. Gate was 10%
retry: a parent without backflow. Not a trained conditioned backflow
outcome: failed
evidence: exact
evaluator: full configuration sums (theory/lattice/ed.py)
artifacts: research/gas-pair-amplitude/theory/lattice/trained (README, lacks_*.log, refit_*.log)
branch: claude/project-thread-lvyxf2
commit: f67db6ce2
pr: https://github.com/jjoshua2/open-problems/pull/21
---

**Question.** Does the three-electron formula, which closes 72, 61, 29% on a pair state without backflow, help the states that we really use? The large-cell part of the claim was not run, because the exact cell already failed the gate.

**What was found instead.** After the response, one Lanczos step (H on the full state) closes 85, 82, 80% of the rest. Splitting its hops into 29 classes by their surroundings adds one point. H on the bare parent psi0, fitted together with the response, closes 87, 86, 77% and needs one local energy of the parent per amplitude. That is followed up in X-hubbard-parent-hamiltonian-term.

**Other checks at U = 8.** Hops conditioned on two electrons of the other spin, 76 numbers, add 4 points to the 79 of the two-electron terms on the parent. Parent parameters hold 1.4% of the local-energy variance of the full state, so joint training of parent and response has little to give at first order.

**Limits.** One small cell and one filling. The exact state was used only for the shares. A few configurations at zeros of the parent were left out of the response vectors, which can only raise the energies given.
