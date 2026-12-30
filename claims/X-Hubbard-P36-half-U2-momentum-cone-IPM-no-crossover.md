---
item: X-Hubbard-P36-half-U2-momentum-cone-IPM-no-crossover
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T13:14Z
branch: research-index
index_commit: 1b00f76e16bb1ad72258938fa40f1288150865b8
system: Hubbard/square_36_P_18_2
method: fixed identical exact momentum-diagonal cone LP, direct bundled HiGHS IPM with crossover off and simplex cap zero, one solve; freeze returned dyadic candidate and exact all-row proof
prior: X-Hubbard-P36-half-U2-momentum-diagonal-cone structural full independent pass but SciPy wrapper IPX imprecise/crossover automatic fallback stopped before profile; all eight P/PA16 cones
baseline: literal P36 U2 18+18 t1 source1c47fa790fd124792a7ecf2c6bc18647e31ad052 prior L−41.86836 target−41.8. Frozen first author manifest630e7a12fbb2c5ba4cefdca4857bf72ca67a8487008332f7f517adbb0d1b9b79, CSR indices69e38331909afc6f5cc8c6fa6d339f18cbecf46dcc5d81a9cd38f47642ffc4f1, valuesc3a6c2de0d3dfc480925676ed8042cfd9dd753733beb2340c397e9cac335d06e, ptr08c34d1c881ce053ddb5eb32a777495429a028803f4d22ef2eb1deb9aeea138e. Independent structural all 54964 h, 429 motifs, 210753 local-max cells, exact all69534×7343 CSR/5995992 nnz. First IPM intermediate objective−1.13456833 diagnostic only; no q candidate returned, no exact row test.
change: same immutable CSR, bounds and gamma objective, no altered family/target/tolerances/constraints. Direct bundled SciPy1.17.0 HiGHS1.8.0 _Highs handle rather than linprog wrapper; set and read back solver=ipm, run_crossover=off, simplex_iteration_limit=0; logging fallback abort and simplex interrupt callback, reject any crossover or simplex iterations or fallback announcement, one run only. Preserve same presolve, tolerance1e−8 feasibility and ipm1e−9, pinned CPUs5,6, same time limit remaining. Direct API getSolution col_value/value_valid regardless optimal status; freeze one finite returned interior vector of length7343 from guarded IPM irrespective of solver status or value_valid flag, record both; reject absent/nonfinite or forbidden method. One exact nearest ties-away q_E2^-40; q_-28=2^40, all positivity and bounds unchanged. Reverify all exact literal 54964 histogram row margins 180W signed128 with independent-of-CSR code and independently audited full envelope. No additional candidate or solver.
gate: same exact C PD and all row margins≥0, no simplex/crossover fallback, independent exact rational replay gives rigorous L−41.8 gain .06836t. If any guard, absent finite valid point or negative row, scoped nonwin; no lower change, no infeasibility or FP32/ground equality claim. Original blocker preserved, no optimizer-success requirement substitutes for exact proof.
budget: 2CPU/30min/3GiB own group and aggregate headroom guard, stop or wait if insufficient, one fixed IPM solve, no alternative/target scan/GPU/WSL/public changes. Independent exact replay required.
---

Fresh actual preclaim audit e41ffd36f0ed426ce4f8ceac61a59638680816634d401d8b14f01e1e5cf71f75 clean; original fixed structure independently verified. This is a separately reserved solver-only repair, same mathematical target, not a new physical experiment or retrospective candidate.

Sole IPM guard PASS, frozen q normalization FAIL and 3347 exact negative row margins; no lower change. Independent exact scoped candidate NONWIN confirmed. See research/hubbard-P36-half-U2-no-crossover-nonwin/RESULT.md.
