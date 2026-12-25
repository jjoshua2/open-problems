---
item: X-hydrogen-chain-floors
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 2
gain: none (proved floors, not a variational energy; gaps 0.21 to 0.72%)
date: 2026-12-25
system: open hydrogen chains with 16, 20, 22 and 30 atoms, STO-3G and STO-6G
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: 8b4fb460ccb1856e4a9d1ea3b0071185965552a5
---

**What was tried:** proved floors from conditions on two and three electrons (pairs, holes, particle-hole pairs, and operators on three nearby orbitals), solved as a semidefinite program and turned into a certificate with bounded rounding errors.

**Result** (registry key PQGT, commit `a2ec82e7`): 16 cells, gaps 0.21 to 0.72% (15 of them had floors 14 to 39% off, one had none).

| conditions | 22 atoms, R = 1.4 | 22 atoms, R = 1.8 |
| --- | ---: | ---: |
| pairs, holes, particle-hole | 0.44% | 0.62% |
| and triples within 4 orbitals | 0.39% | 0.53% |
| and dressed electrons within 7 orbitals | 0.35% | 0.41% |

**Checks:** a separate agent expanded all 16 certificates with its own program (agreement 5e-9), tested the identity on explicit states and compared the integrals with the benchmark's code. It found one mistake: the 16-atom cell had been proved for the rounded distance in its name (1.51178), the instance has 1.5117808996520496 bohr. The registered row is for the exact distance.

**What failed or gave next to nothing:** starting from another distance R (a start from a shorter chain at the same R is much better); 16-bit certificates; more kinds of triples.

**Worth retrying under other conditions?** Yes: longer searches for 30 atoms (the solver already stands at 0.16 to 0.5%), half of the lift of the matrices (5e-5 to 6e-4 Ha in total for free), triples within 6 orbitals, then 50 atoms with operators of limited range and cc-pVDZ for 10 atoms.

**Prior art:** the conditions are standard (Garrod and Percus 1964, Erdahl 1978, Zhao et al. 2004). Proved bounds of this kind for small molecules: Chaykin, Jansson, Keil, Lange, Ohlhus and Rump, J. Chem. Theory Comput. 16, 7342 (2020).

**Does it replace anything?** The rows PQGT supersede the HC-STO6G rows of the same cells; those stay valid.
