---
item: X-rigorous-upper-coverage-wave-A
agent: Dot / hh_hierarchical_author
model: unknown
status: done
claimed: 2026-12-31T15:03Z
branch: research-index
index_commit: 684ea7d64d0cf7d38678c648d6bc690b20116d41
system: Hubbard/rectangular-4x12_48_P_21_8, Hubbard/square_256_PA_107_8_t12_UV1V2, Hubbard/square_1024_P_448_8_t12_-0.2, Heisenberg/honeycomb-7x7_98_P, J1J2/square_100_P_0.2, Holstein/chain_51_O_f25_w1_g2, HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553, HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641
method: fixed physical lattice product trials, exact CAR dimer or spin singlet and full coherent phonon expectations
prior: audited 213 historical open paired intervals; no identified rigorous upper on these 8 exact IDs; prior closed Hubbard dimer and Heisenberg VMC work distinct.
baseline: exact open official f989 source/geometry, lower registry at 251e10cf, literal candidates and fixed occupation controls specified in Wave A design v2.
change: one locked physical candidate and comparator per ID, signed CAR edges and tile charge, total-density UV, Pauli factors, exact g/w coherent product with full oscillator support; no scan, postselection, or substitutions.
gate: exact normalized admissible trial U >= best registered same-scope L, all bond and coefficient controls and independent replay; material gate >=.005 native per site over matched comparator tracked separately, not record claim.
budget: 1CPU10min512MiB author and independent replay each; fail closed on literal source/geometry or sector ambiguity; no expensive optimization.
---

Frozen design SHA64d5ffe82dd6b8533555ccec4321670e12367808273795eb2cb45dcd0fd2e6a8 manifest e40654dd73a32646bbb7e6a137037978a087f0a510aa03f60ba26363f95a002d. Independent prospective math/source PASS after deterministic lock. Active plain PA256 filling claim excludes UV suffix; J1J2 honeycomb claim differs from Heisenberg J2=0, closed prior Heisenberg VMC. Other matching exact claims closed. All six still-held blind rows excluded. No official leaderboard or inferred phase, no candidate arithmetic before reservation.

Independent full coverage PASS 8/8, material 6/8; two spin NONWIN retained. [Proof](../research/certified-upper-coverage-wave-A/RESULT.md). No postselection or official record claim.
