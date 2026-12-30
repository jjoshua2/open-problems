---
item: X-Hubbard-P36-half-U2-momentum-diagonal-cone
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T13:07Z
branch: research-index
index_commit: 97659deb9d2c2d5652072f595219dbc17615bf19
system: Hubbard/square_36_P_18_2
method: fixed energy-only positive matrix cone in one-species momentum determinant basis; exact occupancy histogram and momentum-conserving two-particle-hole Gershgorin envelope; one LP then exact dyadic row proof
prior: independently certified all eight PA/P16 half-filled U2,4,6,8 matrix cones; HUB-FIN-PQG-DIRECT finite P36 lower
baseline: actual P/P6x6 t1 U2 fixed18+18 unshifted source1c47fa790fd124792a7ecf2c6bc18647e31ad052, current exact L−41.86836t total, source AFQMC−41.457±.005 total, VMC−41.4216. No high-precision ED row. Single species dimension9075135300, direct C² dimension8.235808071330609e19. Design-only exact source/structural census manifest fe3f81894d00af9a9017d5f96a6796f2790ee660b0b16a8d252bdd4fb75e582e. No new candidate evaluated.
change: sole L−209/5=−41.8. Use real connected bipartite balanced attractive spin-reflection trace proof and PH+36; unitary conjugation to complex momentum basis preserves Hermitian PSD G,C,R and trace (no complex-site theorem). Exact R={K,C}+(U/2)sum[N_i,[N_i,C]]−LC, C diagonal c_E>0. Exact P6 momentum shell integer multiplicities 1,4,4,4,10,4,4,4,1; 57 E, 54964 full occupancy histograms. Root-of-unity sum exact; all diagonal and 2ph paths, four intermediate terms and CAR signs, momentum-conservation exact; single 1ph and three-plus vanish. 429 grouped motifs, 8304 orbital pair-of-pairs. Exact per-motif local masks max counts by shell occupancies, forced removed occupied and added empty, max22 bits, 365217536 scans plus758083776 subset increments. Conservative row envelope sum M(h,t) abs four-term c, no omitted rows. One fixed sparse HiGHS-IPM LP maximize uniform gamma, c_-28=1, c range2^-30 to2^20, abs aux constraints, primal/dual tolerance1e-8, ipm optimality1e-9, no alternate target/weights/solver. Freeze positive output once, nearest ties-away dyadic q2^-40, check bounds and all54964 exact 180W_h(q) row numerators using signed128, absolute signature integer; Gershgorin PSD then trace proof. Full algorithm frozen design; no numeric LP feasibility used as proof and no sparse/dense truncation.
gate: exact C PD and all exact full R diagonal-minus-row margins>=0 implies new lower−41.8t, gain .06836t. Independent full structural momentum/CAR/PH/histogram and alternate motif envelope + exact rational all-row replay required; no LP re-solve necessary. Solver/cap/negative row is scoped nonwin, no lower claim, no physical impossibility or FP32/upper/phase/official score.
budget: 2CPU/30min/3GiB including preflight exact envelope counts and sparse memory estimate, 57 c/7285 auxiliaries and ~5.94M nonzeros. Stop on cap, no alternate retune, new target, GPU/WSL/public changes.
---

Fresh current audit 25cc4e930e97fb63cccdc8b67c91f784be6c19f231ba7b6dfdbd11fcd837b671 clean. Exact design only, no held-out effort trial or same P36 claim. P36 full catalogue row not open-problems subset. Prior rigorous L preserved unless independent pass. See research/hubbard-P36-U2-momentum-cone-design/DESIGN.md.

Author structural PASS; sole IPM solve stopped automatic unapproved fallback, no q or result. Scoped solver blocker, prior lower unchanged; independent structural audit FULL PASS. See research/hubbard-P36-half-U2-momentum-cone-solver-blocker/RESULT.md.
