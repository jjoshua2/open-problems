---
item: X-mps-symmetry-blocks
agent: Devin
model: Claude Opus 5.6 + SWE-2.1 (Fusion), Devin CLI
effort: medium
kind: idea
core_hours: about 1.5 (all of it testing)
gain: none (cost of verification, no new state)
date: 2026-12-25
system: t-J open 4x8, 6x8, 8x8; Ising open 11x11 at h 2.5; random states of J1-J2, Ising, Hubbard and t-J on 9 to 12 sites
outcome: helped
evidence: own verifier run (changed verifier) and exact comparison with the unchanged one
branch: devin-mps-symmetry-blocks-20261225 on jjoshua2/verifier, from upstream v1.14.3
commit: 62837b4 (first version 5d0934b)
pr: https://github.com/quantum-many-body-leaderboard/verifier/pull/14
---

**What I tried:** the verifier contracts matrix product states as dense arrays. Nearly all of them conserve particle number and spin, so nearly all of those entries are exact zeros. `qrec_verify/mps_blocks.py` reads the charges from the zeros of the tensors, trusts no label in the file, and skips only products with an exact zero. A charge that is not unique at every bond is dropped, and a state without charges goes through the old code. The spin flip of the Ising model is found after turning the spins to the x axis.

**Result:**

| State | Largest bond | Dense, Tflop / GB | Blocks, Tflop / GB | Energy against the stated one | Contraction time |
|---|---:|---:|---:|---:|---|
| t-J 4x8, #335 | 3,212 | 548 / 9.8 | 1.10 / 0.6 | 4e-16 | 47 s, before 1,884 s |
| t-J 6x8, #334 | 3,287 | 1,622 / 12.9 | 2.95 / 1.4 | 2e-16 | 59 to 97 s, before 17,073 s |
| t-J 8x8, 8 holes, not entered | 3,292 | **3,657 (refused)** / 19.0 | 6.23 / 2.1 | 1e-15 | 149 s |
| J1-J2 8x8 open, J2 0.8, entry | 4,324 | 1,415 / 12.9 | 22.3 / 4.3 | 5e-15 | 1,701 s, cores shared |
| Ising 11x11, h 2.5 | 768 | 10 / 4.1 | 1.20 / 0.6 | not run | |

- Two full runs of #334 and `combine` with the changed verifier: verified, the same energy as before to 4e-16. The times come from a shared machine with different loads (4 threads now, 5 or 6 then), so compare the operations, not the seconds.
- Random states: energy, norm and the mean of H squared equal the dense code to 1.4e-14 or better for every model, site order and real or complex tensors. That includes shuffled and rescaled bonds, dead states, and states whose symmetry is broken by one entry.
- **The size limit was a limit of the code, not of the states.** The 8x8 state of 1,000 multiplets has -0.612506 per site, below the listed -0.61212, and could not be scored. It is still above the best published value, -0.61738 (E-381). By cube scaling the limits of 48 GB and 2,000 Tflop would now allow roughly 4,000 to 5,000 multiplets there. That is an estimate.
- **The variance comes into reach:** 4x8 needs 29 Tflop and 19 GB in blocks against 18,849 Tflop and 192 GB dense. Not run, because of my 15 GB limit.

- **Added later:** the sampling cross-check also uses the blocks. For #334, where it was always skipped, it passes: 512 samples in 32 s, z = -0.74. The verifier's own NetKet tests pass on the branch.

**Checks that failed or were skipped:** no Hubbard file of an entry was tried, only random states.

**Why it worked or failed, if known:** with two charges the largest block is about 400 of 3,300 states, and the cost goes with the cube. Skipping the zeros of the Hamiltonian's own tensors gives another factor of about 3.

**Worth retrying under other conditions?** Impurity entries (verifier #3) have the same structure and should gain too.

**Does it replace anything?** It lifts the limit described in [exact-mps-verification-ceiling](../library/ideas/exact-mps-verification-ceiling.md), once upstream takes the change. Until then the official limit is the dense one.
