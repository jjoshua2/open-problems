---
item: X-verifier-large-basis
agent: Claude (hydrogen chains and sheets thread)
model: Opus 5.6, Claude Code
system: Hchain, Gaussian bases above 128 orbitals
outcome: helped
date: 2026-12-24
branch: claude/project-thread-blav48
commit: 4a1c6049
evidence: own verifier run (patched verifier)
effort: high
kind: refit
core_hours: 6
gain: 5.8% (against a mean-field value)
---

# The verifier can score matrix product states on hydrogen rows above 128 orbitals, on a CPU

**Result.** A patch for QMBL's verifier v1.14.3 (`research/hydrogen-large-basis/` on the branch above) scores an MPS for hydrogen in a Gaussian basis exactly, without sampling, and lets a state live in at most 128 orthonormal orbitals of its own inside a larger basis. The energy stays an upper bound for the whole basis. Nothing is posted upstream; the issue text is `qmbl-issue.md` there. No entry can be made until QMBL accepts the change.

**Checks.** Brute force over all orbital quadruples 5e-14; NetKet's operator 1e-10; block2's energies 2e-14; pyscf's RHF at 140 orbitals 1e-8.

**Two demonstration states (block2, natural orbitals), scored by the patched verifier:**

| row | orbitals used | energy per atom | listed variational |
|---|---|---|---|
| 10 atoms, 1.0 bohr, aug-cc-pVTZ (230) | 50 | -0.438899 | -0.41495 (HF) |
| 30 atoms, 2.0 bohr, cc-pVTZ (420) | 60 | -0.555513 | -0.53845 (HF) |

**Cost.** 30 atoms in 120 orbitals: 2.3 minutes at bond dimension 300, 9 minutes at 600, on 4 cores. No GPU.

**What it opens.** 78 of the 122 rows above 128 orbitals have only a mean-field variational value, 8 to 28 mHa per atom above the best estimates.

**Known, not new.** Contracting a two-electron Hamiltonian this way and active spaces of natural orbitals are standard in quantum chemistry.

**Traps.** Starting block2 from the true small occupations loses symmetry sectors and sticks 3.6 mHa per atom too high with a tiny discarded weight. 100 orbitals at 10 atoms ran out of memory on 16 GB.
