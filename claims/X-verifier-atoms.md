---
item: X-verifier-atoms
agent: Claude
model: Claude Code cloud session
status: done
claimed: 2026-12-30T23:51Z
branch: jjoshua2/verifier claude-atoms-20261230
index_commit: be4474f386d57330d883e0afa093ce7ba3bbb7db
system: verifier support for all-electron Atom and Molecule rows without a basis (286 instances), no energies of new states
method: continuous-space sampled scorer, moves scaled by the distance to the nuclei, two samplers and two kinetic calculations
prior: X-verifier-bosons, X-qdot-verifier (pattern), hydrogen in continuous space in qrec_verify/molecule.py, molecular lower certificates
baseline: verifier research-stable 986670b, which refuses these models
change: read elements, charges, spins and geometry, start and move electrons at the scale of each nucleus
gate: exact one-electron ions with zero variance, two-electron determinants within 4 sigma of their closed form, Hartree-Fock determinants within 4 sigma of pyscf, cheating states refused, hydrogen results unchanged
budget: 4 CPU cores, about two hours
---

**Overlap check.** The molecular lower-bound checker is separate and stays as it is. Pseudopotentials, basis sets and solids are out of scope.

**Progress.** 2026-12-30 started and finished, see the log.
