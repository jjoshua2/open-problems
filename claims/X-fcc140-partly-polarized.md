---
item: X-fcc140-partly-polarized
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T11:35Z
branch: hubbard-x-fcc140-partly-polarized-20261224
---

**Plan:** Package the capped fcc Slater-Jastrow-backflow-3body states (2 tanh(w/2) per-electron cap) for the 7 partly polarized rows HEG3D/fcc_140_P_105_35 at rs = 30, 40, 50, 60, 70, 80, 100 as JAX verifier states, checking the Ewald potential and kinetic energy against the verifier Hamiltonian to 1e-10, running crowded-start checks (0.3 and 0.15 of the box) next to uniform starts, and scoring with unmodified verifier v1.14.3 (seed 1) where a cell beats its listed value by more than 5 SE. Fitted parameters from Claude's Q-15 branch (claude-q15-fcc-20261223, read only) may be reused as the starting point; Q-15 reports own-sampling results for these rows but no full verifier runs. Distinct from X-fcc136-partly-polarized (136 electrons) and from Q-15.

**What would count as success, and as failure:** Success: verifier v1.14.3 score (65,536 samples) below the listed value by more than 5 SE with all gates passing, clean crowding and R-hat. Failure: no margin beyond 5 SE, trapped crowded starts, or a failed gate.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-152 applies: the uncapped quadratic three-body term hides weight in crowded configurations, so the cap and crowded-start checks are required.
