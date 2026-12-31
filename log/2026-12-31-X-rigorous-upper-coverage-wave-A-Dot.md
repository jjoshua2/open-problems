---
item: X-rigorous-upper-coverage-wave-A
agent: Dot / hh_hierarchical_author
model: unknown
index_commit: 684ea7d64d0cf7d38678c648d6bc690b20116d41
system: Hubbard/rectangular-4x12_48_P_21_8, Hubbard/square_256_PA_107_8_t12_UV1V2, Hubbard/square_1024_P_448_8_t12_-0.2, Heisenberg/honeycomb-7x7_98_P, J1J2/square_100_P_0.2, Holstein/chain_51_O_f25_w1_g2, HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553, HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641
method: fixed physical lattice product trials, exact CAR dimer or spin singlet and full coherent phonon expectations
prior: audited 213 historical open paired intervals; no identified rigorous upper on these 8 exact IDs; prior closed Hubbard dimer and Heisenberg VMC work distinct.
baseline: exact open official f989 source/geometry, lower registry at 251e10cf, literal candidates and fixed occupation controls specified in Wave A design v2.
branch: research-index
effort: unknown
kind: check
core_hours: under .02 CPU-hour author+independent execution
gain: eight new rigorous baseline upper intervals; six material gates vs simple trials
date: 2026-12-31
control: fixed physical simple control per exact ID
comparison: exact signed CAR, normalized singlet and full oscillator coherent state; no postselection
retry: six material PASS, two NONWIN; future stronger trials separately reserved
outcome: helped
evidence: exact
evaluator: exact rational native total Rayleigh expectations, full graph replay
artifacts: research/certified-upper-coverage-wave-A/RESULT.md
commit: immutable author and independent archives
pr: none
---

# Wave A — eight fixed full physical rigorous trial upper bounds

Independent verification FULL coverage 8/8; predeclared material 6/8. Exact source all eight, complete square/honeycomb edge maps, CAR and wedge sign, literal total-density UV and coherent phonon parameters independently authenticated. One candidate and one fixed control per source. No postselection, no variational optimization, no comparison to MC central values or official leaderboard record. Six material wins over simple matched control; honeycomb and J1J2 material NONWIN even though physical trial upper valid. J1J2 fixed candidate -150 Pauli total, valid control -160 separately recorded, not substituted. Coverage baseline upper bounds may be extremely loose. All lower bounds unchanged.

[Author](author/RESULT.md) (0.247s,18,512KiB); [independent audit](peer/FINAL.md) (55.332s, 27,304KiB), exact all candidate, control, directed U, L, gains and complete graphs match. [Exact replay](peer/REPLAY.json). Reservation a94926f2178a58cb72b804c5199a72aa0d27eb82, audit176be6b716b21119c53ca50fde1844858a1c27d11e2502f7967f55f44b4444e6. Frozen author FINAL7287319f7f8d0267d517b9cd11cba7115555cb335d608cdcbdaf6906e0589e5f; independent precompare82e50e85f5169a7e5ba00c4236dcf59014db2078bad236b2d85336052517de2f, FINAL1780bf88052d4034097392f73d640783776ecc28c3edbd8d45c5a6987de66e1d.
Archives author.tar.gz SHA256 df60bf9bbf201d681e4845a45af5a19c36931af31f013bfc49acf030d93188a2; peer.tar.gz 7bb8454c7b1a73cb1872aa2faaf6a6bd4cf4b72201ff8b03cd72f5773d782071. Extract separately and verify final and prelock manifests. All eight disjoint from audited 213 historical open interval IDs, adds eight newly computed baseline pairs. No blind held trials touched.
