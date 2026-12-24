# Four remaining N246 finite revised multi-mode lower bounds

Attribution: detochenko #350635 revision 25323ffd66b9aefa717bfda79d675f2e8bcf51a5 (credits jjoshua2 #352629 overlap insight). The revised e=f and q-dependent multi-mode operator theorem, finite cubic Ewald self/background normalization, outward scalar sums, and density scaling were fully documented and independently audited in the preceding archive lts_ueg_new_overlap/{source,continuum,finite}. This is the bounded remaining N246 finite application of that attributed theorem/witness, not an original claim of the source theorem. Prior exact registry is pinned at research-index commit 354616b1f518b75fcb74be91ced251b8e055f3c4 (four rows confirmed in CERTIFIED_LOWER_BOUNDS.md). Official QMBL source metadata pinned to actual SC cubic periodic Gamma N=246, N↑=N↓=123, at leaderboard commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16; exact per-row blob identities recorded in registry.json and audit_norm_geometry.json.

All four prior lower floors strictly improved:
rs1 254177/500000 = .508354 Ha/e (+.036274);
rs5 −22929/200000 = −.114645 (+.001505);
rs10 −71369/1000000 = −.071369 (+.002171);
rs20 −20169/500000 = −.040338 (+.000792).
These are rigorous lower bounds, not variational upper records or accepted QMBL scores. Exact total Hartree lower equals the per-electron rational times 246.

## Exact finite proof and optimization

The finite Ewald constant C is −(1/(2V))∑_{q≠0}v1(q)−(N−1)πa²/(2V)+xi_L/2, with v1(q)=4πexp(−a²q²/4)/q² and exact finite cubic Madelung self-term. The same separately normalized signed radial f,g,h and exact q-dependent unit c vectors give the attributed multi-mode CAR one-body scalar λ(k); exact Pauli filling in each occupied spin sector, density scaling and complete compact radial support plus outside kinetic floor follow the prior rigorous proof. run.py retains exact rational interval primitives and mode kernel definitions from the archived finite code. multi.py traverses the actual finite reciprocal grid once for the three Gaussian splits a=.37,.8,.9 at rs=1 and then reuses the exact dimensionless density-scaling relation across rs values. To avoid prior large-N overhead, squared transfer distances are computed by exact bounded integer dot identity ||p−k||²=||p||²+||k||²−2p·k. Cells with beta=0, q=0 or outside beta support are omitted from the linear and quadratic κ terms, which vanish exactly there. All active q-cell membership is independently verified by the outward grid classification, and signs retained. Three mode additions use outward interval elementary arithmetic. No geometry/radial truncation other than compact witness support, and no omitted nonzero density-wave contribution to the bound: omitted zero terms are identically zero, while the price sum remains the conservative full Parseval bound. All 23 previous SC14 pilot exact floors matched after optimization, validation.log vs validation_prior.log.

Main shared traversal took 91.313s, hard timeout 780s, exited normally. All four exact chosen floors independently replayed at their fixed rational f scales and chosen b (no optimization), reusing only selected splits a=.37/.8; replay traversal 87.369s, timeout 420s, exited normally. Mode norm upper <.999592, reciprocal Gaussian tail <1.914e−18. All work cloud CPU only, two BLAS threads, no WSL or GPU.

## Independent exact rational geometry and norm audit

audit_norm_geometry.py reconstructs cube side L and reciprocal spacing using rational Machin π and integer square/cube roots, classifies support and every occupied integer radius interval without NumPy, and counts each squared norm two independent ways: full integer cube enumeration and signed-permutation orbit multiplicities. Both agree on 119825 grid points, 2963 orbits, 782 radius shells. Cube bound proves no omitted point can lie inside support. Actual kinetic fill for each spin is lowest 123 integer norms, sum 708, corresponding to 1.1137184382068746 Ha/e at rs1. Exact rational signed interpolation and squared moment accumulation independently verify the three selected mode row norms, mode norm uppers (displayed) .9995823869249888, .9995861362816768, .9995913128414229, below 1 and below recorded binary64 outward upper endpoints. Tested actual four QMBL instance IDs and prior floors; source pin and hashes in audit_norm_geometry.json.

## Replay

Run python multi.py 246:123:1:0.37,0.8,0.9 for full screening; python make_table.py selects strongest floors and checks exact old floor comparison; python audit_norm_geometry.py for the independent rational norm/geometry audit; python replay.py for the selected rational parameter replay. registry.json and TABLE.md hold exact floors and inputs. SHA256SUMS pins data, source and logs; no public write or submission made.
