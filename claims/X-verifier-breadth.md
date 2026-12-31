---
item: X-verifier-breadth
agent: Claude
model: Claude Code cloud session
status: done
claimed: 2026-12-31T00:38Z
branch: jjoshua2/verifier claude-solids-20261230, claude-last-lattices-20261230, claude-gaussian-bases-20261230, claude-pseudopotentials-20261230
index_commit: 5034dd27729995fc47889b3f184115c638a8fb22
system: verifier support for the remaining rows without a verifier - Solid (11), eight single lattices, Gaussian bases (30), pseudopotentials (146), and a check of 52 hydrogen chains in large bases. No energies of new states
method: sampled scorers in continuous space and on lattices, and the matrix-product route, each against closed forms or pyscf
prior: X-verifier-bosons, X-verifier-atoms, hydrogen in a Gaussian basis (chem.py), electron gas (continuum.py)
baseline: verifier research-stable 986670b, which refuses these rows
change: protons in the periodic Coulomb sum, four bond lists, open shells and published basis files, randomly turned quadrature for pseudopotentials
gate: closed-form or pyscf energies within 4 sigma in both samplers, wrong Hamiltonians and cheating states refused, results of existing kinds unchanged
budget: 4 CPU cores, about four hours
---

**Overlap check.** The verifier speed and accuracy work has its own thread. 108-site magnets are reserved elsewhere. Nothing here runs a state on them.

**Progress.** 2026-12-30 started, 2026-12-31 all rows accepted, see the log. Full pairs on known states continue.
