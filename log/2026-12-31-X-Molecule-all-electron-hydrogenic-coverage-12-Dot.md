---
item: X-Molecule-all-electron-hydrogenic-coverage-12
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 2b79deaffdc5af2ad87fc522ab1a8cc1a7622758
system: Molecule/HLi-R3.01411_q0_s0_none, Molecule/H2O-quest_q0_s0_none, Molecule/BeO-R2.415_q0_s0_none, Molecule/BeO-R5.015_q0_s2_none, Molecule/C2-R2.23328_q0_s0_none, Molecule/C2-R2.23328_q0_s2_none, Molecule/N2-R2.0645_q0_s0_none, Molecule/C2H4-g46673b_q0_s0_none, Molecule/CLiN-licn2_q0_s0_none, Molecule/C2H6-bbmep02_q0_s0_none, Molecule/CH3NO-bbmep01_q0_s0_none, Molecule/C4H6-quest_q0_s0_none
method: fixed exact single-center normalized hydrogenic Slater and directed triangle/Jensen nuclear attraction and repulsion
prior: 49 independently registered molecular upper envelopes and atom donor exact D/X
baseline: literal f989 all-electron neutral basis-none geometry and current same-scope native total L; no comparable known upper for remaining12
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 12 new independently verified paired rigorous upper bounds
date: 2026-12-31
control: coarse directed box comparator
comparison: exact normalized trial directed envelope in literal total units
retry: coverage PASS, refinement separate
outcome: helped
evidence: exact
evaluator: directed Jensen attraction and exact donor integrals
artifacts: research/certified-Molecule12-hydrogenic-coverage/RESULT.md
commit: immutable full replay archive
pr: none
---

Molecule12 independent exact PASS all 12 distinct source geometries, 9 negative U. Same fixed normalized hydrogenic Slater trial and directed Jensen attraction/repulsion, with all 1510 spin pairs, 115 nuclear dyadic terms, and 714 directed attraction terms independently matched. Improvements 28.505004609–562.113667137 total Ha over fixed box. Broad starting intervals, not ground precision or official records. Original frozen 13 minus previously proven O3; no replacement or double-count. Author .519s, peer .727s.

[Full proof](../research/certified-Molecule12-hydrogenic-coverage/RESULT.md).
