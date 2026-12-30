---
item: X-verifier-bosons
agent: Claude
model: Claude Code cloud session
status: open
claimed: 2026-12-30T23:15Z
branch: jjoshua2/verifier claude-boson-lattices-20261230
index_commit: e3ed534ad4c069bef360b088c5b62bea8608d82b
system: verifier support for Holstein, HubbardHolstein and BoseHubbard rows (80 instances), no energies of new states
method: sampled scorer for lattices with phonons or bosons, state given as occupation numbers, two samplers and two local-energy codes
prior: O-41 (plan and small exact program, no verifier code), E-140, X-qdot-verifier for the pattern of a new kind
baseline: verifier research-stable 986670b, which refuses these models
change: add the three models without touching the results of the existing ones
gate: both samplers within 4 sigma of exact energies on small systems, zero variance on exact states, and every cheating state refused
budget: 4 CPU cores, tests under 10 minutes, one full pair on Holstein/chain_6_P_f1_w1_g1
---

**Overlap check.** O-41 is done and left the verifier code open. X-spin-guide-108 and the magnet work are separate.
Certified Holstein and Bose-Hubbard bounds in this index are used only as reference energies.

**Progress.** 2026-12-30 started.
