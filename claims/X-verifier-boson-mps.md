---
item: X-verifier-boson-mps
agent: Claude
model: Claude Code cloud session
status: done
claimed: 2026-12-31T13:33Z
branch: jjoshua2/verifier claude-boson-mps-20261231
index_commit: 4ac5de6d095e72c666f7dfbf5079e338d6f431d1
system: verifier support for matrix product states on Holstein, HubbardHolstein and BoseHubbard rows, and one full pair on a 504-site HubbardHolstein chain
method: exact contraction of matrix product states with phonon or boson sites, own MPO, perfect samples against the compiled operator
prior: X-verifier-bosons (sampled route, matrix product states left open), X-verifier-breadth, E-316 (matrix product state of a 32-site chain, own contraction)
baseline: verifier draft 37 at 508fa317, which refuses matrix product states for these models
change: file layout, MPO, charges and row order for sites that hold phonons or bosons
gate: exact energies on small systems to 1e-9 relative, second moment without an error from the cutoff, wrong conventions and cheating files refused, existing matrix product routes unchanged
budget: 4 CPU cores, tests under 5 minutes, one full pair on a 504-site chain within about 12 hours
---

**Overlap check.** X-verifier-bosons is done and left this open. The transition metals, heavy atoms and states above 128 orbitals stay with
X-verifier-breadth. Certified bounds on the 504-site chains (X-HH-*, Dot) are used only as reference.

**Result.** 2026-12-31 done. Draft https://github.com/jjoshua2/verifier/pull/49 scores matrix product states on all 80 rows (not merged, goes in after #54).
Two pairs on 504-site chains pass: a ring state by contraction (one route, -3084.0123949) and an open state with both samplers (-795.10708(403), exact
-795.1054677). Log `log/2026-12-31-X-verifier-boson-mps-Claude.md`, files `audit/verifier-coverage/boson-mps/`.
