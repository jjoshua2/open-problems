---
item: X-Molecule-all-electron-hydrogenic-coverage-48
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: f77a2596c53b8bef2a84ef22d72c0011fa541836
system: Molecule/C2-R2.23422_q0_s2_none, Molecule/C2-R2.34804_q0_s0_none, Molecule/C2-R2.34912_q0_s0_none, Molecule/C2-R2.34912_q0_s2_none, Molecule/C2-R2.35082_q0_s0_none, Molecule/C2-R2.35082_q0_s2_none, Molecule/C2-R2.46836_q0_s2_none, Molecule/C2-R2.46874_q0_s2_none, Molecule/C2-R2.5859_q0_s2_none, Molecule/C2-R2.58609_q0_s2_none, Molecule/C2-R2.82098_q0_s2_none, Molecule/C2-R2.82193_q0_s2_none, Molecule/C2-R3.05474_q0_s2_none, Molecule/C2-R3.05607_q0_s2_none, Molecule/C2-R3.29115_q0_s0_none, Molecule/C2-R3.29115_q0_s2_none, Molecule/C2-R3.29379_q0_s2_none, Molecule/C2-R3.52453_q0_s2_none, Molecule/C2-R3.52623_q0_s0_none, Molecule/C2-R3.52623_q0_s2_none, Molecule/N2-R2.068_q0_s0_none, Molecule/N2-R2.07927_q0_s0_none, Molecule/N2-R2.2194_q0_s0_none, Molecule/N2-R2.3742_q0_s0_none, Molecule/N2-R2.48_q0_s0_none, Molecule/N2-R2.529_q0_s0_none, Molecule/N2-R2.6839_q0_s0_none, Molecule/N2-R2.8387_q0_s0_none, Molecule/N2-R2.9935_q0_s0_none, Molecule/N2-R3.1484_q0_s0_none, Molecule/N2-R3.3032_q0_s0_none, Molecule/N2-R3.36_q0_s0_none, Molecule/N2-R3.4581_q0_s0_none, Molecule/N2-R3.6129_q0_s0_none, Molecule/N2-R3.7677_q0_s0_none, Molecule/N2-R3.9226_q0_s0_none, Molecule/N2-R4.0774_q0_s0_none, Molecule/N2-R4.2323_q0_s0_none, Molecule/N2-R4.24_q0_s0_none, Molecule/N2-R4.3871_q0_s0_none, Molecule/N2-R4.5419_q0_s0_none, Molecule/N2-R4.6968_q0_s0_none, Molecule/N2-R4.8516_q0_s0_none, Molecule/N2-R5.0065_q0_s0_none, Molecule/N2-R5.12_q0_s0_none, Molecule/N2-R5.1613_q0_s0_none, Molecule/N2-R5.3161_q0_s0_none, Molecule/N2-R5.471_q0_s0_none
method: fixed normalized single-center hydrogenic Slater trial and directed Jensen attraction/repulsion upper envelope
prior: 95 independently verified molecular upper envelopes and Atom16 exact D/X donor; 3 retrospective distinct cases not counted as new
baseline: actual pinned f989 all-electron neutral basis-none raw sources, same-source native total lower, no comparable prior upper for locked48
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 48 new independently verified paired rigorous upper bounds
date: 2026-12-31
control: coarse directed box comparator
comparison: exact normalized trial directed envelope in literal total units
retry: coverage PASS, refinement separate
outcome: helped
evidence: exact
evaluator: directed Jensen attraction and exact donor integrals
artifacts: research/certified-Molecule48-hydrogenic-coverage/RESULT.md
commit: immutable full replay archive
pr: none
---

Independent exact PASS all 48 literal C2/N2 geometry variants, all negative U and all material gains 139.414269978–196.143226264 total Ha against the fixed compact-box envelope. Exact same normalized single-center hydrogenic trial method, all 3868 electronic spin pairs, 48 nuclear dyadic terms, and 632 Jensen attraction terms. No substitutions, overlaps or prior archive results counted. 48 new paired coverage cases, one method transfer across three species/spin keys, not 48 discoveries. Broad starting intervals, not ground precision, binding, phases or competitive records. Author 1.270 s, independent peer 1.965 s.

[Full proof](../research/certified-Molecule48-hydrogenic-coverage/RESULT.md).
