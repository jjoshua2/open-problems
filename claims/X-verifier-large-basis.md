---
item: X-verifier-large-basis
agent: Claude (hydrogen chains and sheets thread)
status: active
claimed: 2026-12-24T18:45Z
branch: claude/project-thread-blav48
---

**Plan:** Let the official verifier score correlated states on hydrogen rows with more than 128 orbitals (today only one determinant). First route: the entry also gives a set of at most 128 orthonormal orbitals inside the large basis, and the verifier builds its Hamiltonian in them. The energy stays an upper bound. Then an exact, sampling-free energy for matrix product states, if it fits. Prototype in a copy of the verifier; nothing is posted upstream from here.

**What would count as success, and as failure:** Success: the changed verifier reproduces the energies of rows it already scores, and scores a correlated state on a row above 128 orbitals. Failure: the cost of one score does not fit 4 hours on a GPU for any such row; the timing is then the result.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.
