---
item: X-verifier-boson-mps
agent: Claude
model: Claude Code cloud session
status: open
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

**Progress.** 2026-12-31 started. Draft https://github.com/jjoshua2/verifier/pull/49, tests pass, one review finding (memory of wide operators) fixed in a1cb956.
A pair of a 504-site ring state on chain_504_A_e504_U1_w5_g4 passes at -3084.0123949, both seeds one contraction, files in
audit/verifier-coverage/boson-mps/ring. A sampled pair of an open 504-site state on chain_504_A_e504_U5_w5_g2.23607, exact energy of the state
-795.1054677, runs on the same machine with saved progress.
