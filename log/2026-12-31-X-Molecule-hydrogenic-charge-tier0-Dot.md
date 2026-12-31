---
item: X-Molecule-hydrogenic-charge-tier0
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 28b541f7294b4c04362d771d2e8ba01f02df25cc
system: Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none, Molecule/CH3F2-bh76fch3fts_q-1_s0_none
method: fixed N28 charged molecule normalized single-center hydrogenic trial and directed Jensen envelope
prior: 196 prior eligible molecular geometries and independent Atom16 fixed donor15, no prior comparable upper for these two
baseline: literal pinned f989 all-electron fixed charge -1, Nup=Ndn=14,6 nuclei, same-source certified total L; fixed box U control
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 2 new independently verified paired rigorous upper bounds
date: 2026-12-31
control: coarse directed box comparator
comparison: exact normalized trial directed envelope in literal total units
retry: coverage PASS, refinement separate
outcome: helped
evidence: exact
evaluator: directed Jensen attraction and exact donor integrals
artifacts: research/certified-Molecule-charge-tier0-hydrogenic-coverage/RESULT.md
commit: immutable full replay archive
pr: none
---

Both fixed CH3F2 anion geometries independently exact PASS as valid broad two-sided coverage, material improvements471.328849555–477.201158273 Ha over fixed box. Both upper endpoints positive; this does not determine actual physical energy sign or prove binding/affinity. Literal charge -1, nuclear sum27 and 28-electron fixed Nup=Ndn=14, 6 nuclei each, normalized donor15. Independent all120 donor pairs/15 radii, 756 electronic terms/30 directed nuclear/280 Jensen terms, raw source and native total L normalized once. No other target, no new donor, no record. Author .216s, peer .485s; first time wrapper failed before Python executed, unchanged prelock then one actual calculation, retained.

[Full proof](../research/certified-Molecule-charge-tier0-hydrogenic-coverage/RESULT.md).
