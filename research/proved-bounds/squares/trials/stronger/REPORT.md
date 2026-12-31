# Which conditions tighten the floor where the square magnet is hardest (J2 = 0.5 to 0.6)

Test bed 6x6, exact at J2 = 0.5: -0.503810. All floors are per site. "dual" is the solver's own value, an estimate of what the operator set can give (scatter about 5e-5 for the larger sets, 5e-4 or more for the smallest ones, see `t2_gs3`); "floor" is after polish and repair; "proved" is `proof.py` on the original, unreduced problem with the same matrices.

## Result

| set | J2 | proved floor | share of the old gap closed |
|---|---|---|---|
| old standard set (triples 5, quads 2x2, local gs) | 0.5 | -0.511307 | - |
| the same + spin-1 and spin-0 operators on chain-like groups of four | 0.5 | **-0.508771** | 34% |
| old standard set | 0.6 | -0.505253 | - |
| the same + groups of four | 0.6 | **-0.502264** | (exact value not computed here) |

8x8 at J2 = 0.5: the stored certificate proves -0.508840; `mk(nn(5),q1=has(SQ,L4,T4,Z4))` proves **-0.506714** (solver value -0.50647, so a little more is left), in about 12 minutes on one core with 0.94 GB (`l8_noq0` then `l8_more`).

1. **Spin-1 four-spin operators (S_a x S_b)(S_c.S_d) on the 17 connected groups of four within squared range 5 (2x2 square, L, T, Z) give almost everything** (-0.51253 to -0.50909 from the bond-triples set, `s_nn5` to `h_noq0`). The spin-0 ones on the same groups add only 0.0001 on top (h_noq0 against h_light).
2. **The free-moment reduction (below) makes them affordable.**
3. **The solver drops good equalities.** See "Finding in the main solver".

## Ranking by gain per cost

Gains in the dual value at J2 = 0.5. T2 = triples within range 2, T5 = triples within range 5. Ranks 1, 2, 7, 8 and 9 lean on early runs with the equality fault described below, which can shift them by up to 0.0005.

| rank | condition | start | gain | extra operators | cost |
|---|---|---|---|---|---|
| 1 | ground-state condition on spin-0 pairs and chiralities, local (already in use) | T2 | +0.0015 | 8 | none after reduction |
| 2 | collinear triples (0, 1, 2 in a row) | T2 | about +0.002 | 6 | none |
| 3 | spin-1 on T groups | T2 | +0.0017 | 24 | 0.013 to 0.020 s/step |
| 4 | spin-1 on Z groups | T2 | +0.0015 | 24 | 0.019 s/step |
| 5 | spin-1 on L groups | T2 | +0.0023 | 48 | 0.034 s/step |
| 6 | spin-1 on all L, T, Z groups | bond triples of T5 | +0.0034 | 96 | 0.035 to 0.139 s/step |
| 7 | triples with one short bond, range 5 | T2 | about +0.004 | 54 | 0.035 s/step |
| 8 | the other triples in range 5 (no short bond) | bond triples | +0.0004 with groups of four, +0.0012 without | 21 or more | 0.16 to 0.25 s/step |
| 9 | ground-state condition on all spin-0 pairs | T2 | +0.0005; at T5 below 0.0001 | 15 | none |
| 10 | spin-1 on BENT groups (corner plus a diagonal) | T2 | +0.0012 | 48 | 0.030 s/step |
| 11 | spin-1 on parallel or shifted bonds | T2 | +0.0007 | 60 | 0.040 s/step |
| 12 | spin-0 on L, T, Z groups | T2 | +0.0019; after rank 6 only +0.0001 | 48 | 0.044 s/step |
| 13 | ground-state condition on 2x2 groups of four | T2 | 0 to +0.0004 | 3 | slow set-up |
| 14 | operators with only short bonds, S_a (S_b.S_c) with b-c an edge | T2 | worse than taking all three pairings of the same sites | | |

No gain: spin 3 (e), stationarity of more five-spin operators (d), total spin (f), the energy condition (g), spin-1 and spin-2 ground-state blocks at T5 (zero weight in the certificate; at T2 +0.0003), spin-2 three- and four-spin operators once the groups of four are in (`m_two7`: below 0.0001; at T2 about +0.0006), diamonds (2,2,2,2,4,4).

## Why the failures fail

- **Total spin.** The Gram block holds S_tot at k = 0. At the optimum <S_tot^2>/N was 0.00003 to 0.0003, that is zero within convergence. Then positivity forces <O S_tot> = 0 for every O in the block, so the extra equations follow by themselves. (They would also need a separate argument for a ground state of non-zero spin.)
- **Energy as a localising condition.** If E is the ground energy, <H X> = N E <X>. With E fixed the optimum opt(E) at T2 rose from -0.51607 to -0.51574 (E = -0.515) and -0.51507 (E = -0.513). But a floor needs opt(E) > E, and the crossing lies at E = -0.5161: no gain. The relaxed state already has almost no energy variance (1.3 against (N E)^2 = 347).
- **Ground-state blocks.** Nearly every entry of these blocks holds a moment that appears nowhere else, so the entry is free. Only a few entries carry information. That is why larger `local` gives little, and why the reduction is so strong.
- **Spin 3 and more five-spin stationarity** (`k_spin3`, `k_stat`, `s_nn5stat`, rerun with the equality fault repaired) use known moments only and change the value by less than 5e-5.

## The free-moment reduction (`build.reduce`)

Moments that occur only in ground-state blocks and equalities, and all eight-spin moments, enter only through a few combinations. The reduction replaces them by a basis of these combinations and takes each such entry as its own variable. Feasible matrices are the same before and after, and `trial.py` proves each floor in the original problem with the same matrices, so the reduction is not trusted.

| set (6x6) | moments | factor entries | s/step |
|---|---|---|---|
| base(2)+E0(A,2) | 21572 to 2721 | 0.39 M after | 0.129 to 0.015 |
| base(5)+E0(A,2) | 43851 to 32984 | 24.3 M (first version) to 1.8 M | 0.083 to 0.053 (short timing) |
| T2, spin-0 on wider groups of four | 153843 to 32321 | 20 M | 0.06 (short timing) |

`relax.py` here also expands only the entries that are read, in pieces, to save memory.

## Finding in the main solver

`solve.Solver` inverts the Schur matrix of the equalities with `pinv(rcond=1e-10)`. Some equalities contain combinations of moments that no block sees; the 1e-9 regularisation then gives eigenvalues near 1e8 to 1e9, and the cut-off removes the useful ones (1e-3 to 1e-2). `schur.py` shows it: for the standard 6x6 set 40 of 60 equalities fall below the cut-off although the exact rank is 39. The published floors stay valid, but most of the stationarity conditions are not used. With the fix (T2 set) the dual value goes from -0.51659 to -0.51607; at T5 the gain is about 0.0001. All `t*` runs here, and all reduced runs before `g2_t2_515` in the table, have this fault; compare them only with each other.

## Recommended set for 8x8 and 10x10

`mk(nn(5), q1=has(SQ,L4,T4,Z4))`, then `build.reduce`, that is

- spin 1: S_a; S_a x S_b for all pairs; S_a (S_b.S_c), all three pairings, on triples within squared range 5 that contain a nearest-neighbour bond; (S_a x S_b)(S_c.S_d), all six pairings, on the 17 groups of four with distances (1,1,1,1,2,2), (1,1,1,2,4,5), (1,1,1,2,2,4), (1,1,1,2,2,5);
- spin 0: identity, S_a.S_b for all pairs, chirality within range 2, (S_a.S_b)(S_c.S_d) on the 2x2 square only;
- spin 2: pairs only;
- ground-state blocks: spin 0 only, all pairs and chiralities within range 2;
- stationarity as now, with the repaired treatment of equalities.

If 10x10 has room, add the remaining range-5 triples (+0.0004). If it does not, keep the T and Z groups and drop the L groups. Polish at least 300 to 400 steps: with 150 to 300 the larger sets lost 0.0004 to 0.002 of the solver value.

10x10 was not run or sized. From 6x6 to 8x8 the moments went from 36177 to 102273 (reduced) and the step from 0.14 to 0.27 s; memory at 10x10 will probably pass 1.5 GB, so check it first.

## Not tested

Triples beyond range 5 with full pairings, spin-1 on the wider groups together with the L, T, Z set, straight lines of four (range 9), chirality ground-state conditions within range 5 (one early run did not converge), J2 = 0.55 and 0.65, 10x10.

## Checks and caveats

- `check_new.py` / `check_new2.py`: on 16 sites the new operator type 12 (spin 3), spin-0 groups of four in ground-state blocks, L groups, range-5 spin-2 triples and all stationarity rows agree with the exact ground state (`runs/check.out`, all passed). T and Z groups use the same operator types at other sites; the full `check_new.py` did not finish within 110 s. It tests the unreduced tables.
- The reduction is checked by proving each floor in the unreduced problem.
- `proof.py` here counts operators of four spins in ground-state blocks and spin 3; the main file does not.
- The limits asked for were not always kept: `c_q0A` peaked at 2.76 GB and one size test at 2.75 GB, most queues ran with `ulimit -v 4000000`, and short tests sometimes ran next to a trial.
- `f_q01c` is missing in the table because its last printing line failed after the proof: 91528 to 59139 moments, blocks [238, 75, 19, 23], dual -0.508614 at the last solver line, proved -0.508771 (`runs/q10.out`).
- `g_t2_*` are void (the added equalities were dropped by the solver fault); `g2_t2_*` replace them. They assume E and are not floors.
- `t2_gsall` failed for memory; `h_onlyq0`, `f_q0A` and `d_*` other than `d_full5` were not run to the end.

## All runs

| run | J2, L | operators | moments, after reduction | blocks | dual | floor | proved | s/step | peak GB |
|---|---|---|---|---|---|---|---|---|---|
| t2 | 1/2 L=6 | `{'triples': 2}` | 9397 | [38, 27, 37, 17, 8, 4] |  | -0.517326 |  | 0.035 | 0.29 |
| t5 | 1/2 L=6 | `{}` | 34949 | [142, 63, 37, 17, 8, 4] |  | -0.511379 |  | 0.143 | 0.46 |
| t2_warm | 1/2 L=6 | `{'triples': 2}` | 9397 | [38, 27, 37, 17, 8, 4] |  | -0.517317 |  | 0.047 | 0.28 |
| t2_stat | 1/2 L=6 | `dict(triples=2,odd=18,fives=8)` | 9397 | [38, 27, 37, 17, 8, 4] |  | -0.517326 |  | 0.033 | 0.29 |
| t2_spin | 1/2 L=6 | `dict(triples=2,spin3=2,t7far=1)` | 9397 | [38, 27, 37, 17, 8, 4, 4] |  | -0.517294 |  | 0.036 | 0.28 |
| t2_gs3 | 1/2 L=6 | `dict(triples=2,gs7=2)` | 9397 | [38, 27, 37, 17, 8, 16] |  | -0.518108 |  | 0.031 | 0.28 |
| t2_gs33 | 1/2 L=6 | `dict(triples=2,gs7=2,gs3=2)` | 9397 | [38, 27, 37, 17, 8, 16, 4] |  | -0.518178 |  | 0.035 | 0.29 |
| t2_onlyE0 | 1/2 L=6 | `dict(spec=base(2)+E0())` | 7716 | [38, 27, 37, 8] |  | -0.517120 |  | 0.018 | 0.16 |
| t2_none | 1/2 L=6 | `dict(spec=base(2))` | 2566 | [38, 27, 37] |  | -0.518612 |  | 0.011 | 0.12 |
| t2_E0far | 1/2 L=6 | `dict(spec=base(2)+E0(A,2))` | 21572 | [38, 27, 37, 23] |  | -0.517375 |  | 0.129 | 1.07 |
| t2_E0q | 1/2 L=6 | `dict(spec=base(2)+E0(2,2,2))` | 23363 | [38, 27, 37, 11] |  | -0.517272 |  | 0.076 | 1.03 |
| a_none | 1/2 L=6 | `dict(spec=base(2))` | 2566>2566 | [38, 27, 37] |  | -0.518587 |  | 0.014 | 0.12 |
| a_E0 | 1/2 L=6 | `dict(spec=base(2)+E0())` | 7716>2633 | [38, 27, 37, 8] |  | -0.517066 |  | 0.016 | 0.12 |
| a_E0far | 1/2 L=6 | `dict(spec=base(2)+E0(A,2))` | 21572>2831 | [38, 27, 37, 23] |  | -0.516608 |  | 0.023 | 0.13 |
| a_E0q | 1/2 L=6 | `dict(spec=base(2)+E0(2,2,2))` | 23363>2691 | [38, 27, 37, 11] |  | -0.516637 |  | 0.019 | 0.13 |
| a_E0t5 | 1/2 L=6 | `dict(spec=base(2)+E0(2,5))` | 48296>5774 | [38, 27, 37, 44] |  | -0.517791 |  | 0.026 | 0.48 |
| c_nochi | 1/2 L=6 | `dict(spec=[(0,[(0,0),(1,A),(2,2),(10,2)]),(0,[(3,0),(4,A),(9,2)]),(0,[(6,A)])]+E0(A,2))` | 21572>2089 | [38, 23, 19, 23] |  | -0.517224 |  | 0.014 | 0.15 |
| c_q0A | 1/2 L=6 | `dict(spec=[(0,[(0,0),(1,A),(2,2),(10,2)]),(0,[(3,0),(4,A),(5,2),(9,(5,lambda d:d[1]==1 and d[2]<=2))]),(0,[(6,A)])]+E0(A,2))` | 153843>20440 | [38, 111, 19, 23] |  | -0.513975 |  | 0.050 | 2.76 |
| c_t5col | 1/2 L=6 | `dict(spec=[(0,[(0,0),(1,A),(2,(4,lambda d:d[2]<=2 or (d[1]==1 and d[2]==4))),(10,2)]),(0,[(3,0),(4,A),(5,2),(9,2)]),(0,[(6,A)])]+E0(A,2))` | 21836>2472 | [44, 27, 19, 23] |  | -0.514879 |  | 0.014 | 0.19 |
| c_t5b11 | 1/2 L=6 | `dict(spec=[(0,[(0,0),(1,A),(2,(5,lambda d:d[0]==1)),(10,2)]),(0,[(3,0),(4,A),(5,2),(9,2)]),(0,[(6,A)])]+E0(A,2))` | 28242>8930 | [92, 27, 19, 23] |  | -0.512437 |  | 0.035 | 1.01 |
| c_q1A | 1/2 L=6 | `dict(spec=[(0,[(0,0),(1,A),(2,2),(10,(5,lambda d:d[1]==1 and d[2]==1))]),(0,[(3,0),(4,A),(5,2),(9,2)]),(0,[(6,A)])]+E0(A,2))` | 65623>28280 | [134, 27, 19, 23] |  | -0.512996 |  | 0.097 | 0.60 |
| a_E0far_b | 1/2 L=6 | `dict(spec=base(2)+E0(A,2))` | 21572>2744 | [38, 27, 37, 23] |  | -0.516843 |  | 0.015 | 0.13 |
| d_full5 | 1/2 L=6 | `dict(spec=base(5)+E0(A,2))` | 43851>32984 | [142, 63, 37, 23] |  | -0.511169 |  | 0.093 | 0.41 |
| e_T1 | 1/2 L=6 | `mk(bond3(1,5))` | 28242>13307 | [54, 27, 19, 23] | -0.515667 | -0.515681 |  | 0.017 | 0.15 |
| e_T2 | 1/2 L=6 | `mk(bond3(2,5))` | 34659>21989 | [78, 27, 19, 23] | -0.513554 | -0.513567 |  | 0.030 | 0.19 |
| e_T1q0b1 | 1/2 L=6 | `mk(bond3(1,5),q0=bond4(1,5))` | 66156>20614 | [54, 40, 19, 23] | -0.515436 | -0.515483 |  | 0.027 | 0.23 |
| e_T1q1b1 | 1/2 L=6 | `mk(bond3(1,5),q1=bond4(1,5))` | 62469>20514 | [80, 27, 19, 23] | -0.513997 | -0.514013 |  | 0.029 | 0.20 |
| e_T1far | 1/2 L=6 | `mk(bond3(1,10))` | 44248>34727 | [78, 27, 19, 23] | -0.514738 | -0.514743 |  | 0.034 | 0.22 |
| g_t2_515 | 1/2 L=6 | `dict(spec=base(2)+E0(A,2),after=with_energy(-0.515))` | 21572>2744 | [38, 27, 37, 23] | -0.516592 | -0.516843 |  | 0.014 | 0.13 |
| g_t2_513 | 1/2 L=6 | `dict(spec=base(2)+E0(A,2),after=with_energy(-0.513))` | 21572>2744 | [38, 27, 37, 23] | -0.516592 | -0.516843 |  | 0.014 | 0.13 |
| g2_t2_515 | 1/2 L=6 | `dict(spec=base(2)+E0(A,2),after=with_energy(-0.515))` | 21572>2721 | [38, 27, 37, 23] | -0.515740 | -0.515756 |  | 0.014 | 0.13 |
| g2_t2_513 | 1/2 L=6 | `dict(spec=base(2)+E0(A,2),after=with_energy(-0.513))` | 21572>2721 | [38, 27, 37, 23] | -0.515068 | -0.515076 |  | 0.014 | 0.12 |
| a_E0far_c | 1/2 L=6 | `dict(spec=base(2)+E0(A,2))` | 21572>2721 | [38, 27, 37, 23] | -0.516074 | -0.516101 |  | 0.016 | 0.13 |
| s_loc | 1/2 L=6 | `dict(spec=base(5)+E0())` | 34549>32804 | [142, 63, 37, 8] | -0.511236 | -0.511307 |  | 0.093 | 0.39 |
| k_base | 1/2 L=6 | `mk(2)` | 21572>2633 | [38, 27, 19, 23] | -0.516697 | -0.517269 | -0.517270 | 0.013 | 0.11 |
| h_light | 1/2 L=6 | `mk(nn(5),q1=has(SQ,L4,T4,Z4),q0=has(SQ,L4,T4,Z4))` | 76110>41631 | [188, 75, 19, 23] | -0.509010 | -0.509820 | -0.509821 | 0.157 | 0.67 |
| h_noq0 | 1/2 L=6 | `mk(nn(5),q1=has(SQ,L4,T4,Z4))` | 71964>36177 | [188, 27, 19, 23] | -0.509092 | -0.509419 | -0.509419 | 0.139 | 0.53 |
| k_L4 | 1/2 L=6 | `mk(2,q1=has(SQ,L4))` | 34772>12480 | [86, 27, 19, 23] | -0.514435 | -0.514437 | -0.514437 | 0.034 | 0.21 |
| k_T4 | 1/2 L=6 | `mk(2,q1=has(SQ,T4))` | 25593>6611 | [62, 27, 19, 23] | -0.514988 | -0.515067 | -0.515067 | 0.020 | 0.15 |
| k_Z4 | 1/2 L=6 | `mk(2,q1=has(SQ,Z4))` | 25562>6601 | [62, 27, 19, 23] | -0.515231 | -0.515253 | -0.515253 | 0.019 | 0.15 |
| k_BENT | 1/2 L=6 | `mk(2,q1=has(SQ,BENT))` | 34530>12677 | [86, 27, 19, 23] | -0.515459 | -0.515482 | -0.515482 | 0.030 | 0.20 |
| k_PAR | 1/2 L=6 | `mk(2,q1=has(SQ,PAR,SHIFT))` | 42704>16603 | [98, 27, 19, 23] | -0.516031 | -0.516167 | -0.516167 | 0.040 | 0.24 |
| k_DIA | 1/2 L=6 | `mk(2,q1=has(SQ,DIA),q0=has(SQ,DIA))` | 22916>3909 | [44, 30, 19, 23] | -0.516659 | -0.516705 | -0.516705 | 0.016 | 0.13 |
| k_q0c | 1/2 L=6 | `mk(2,q0=has(SQ,L4,T4,Z4))` | 69802>17718 | [38, 75, 19, 23] | -0.514842 | -0.514867 | -0.514867 | 0.044 | 0.32 |
| k_gs | 1/2 L=6 | `dict(spec=mk(2)["spec"]+[(1,[(0,0),(1,2),(2,2)]),(1,[(6,2),(7,2)])])` | 22902>2937 | [38, 27, 19, 23, 17, 16] | -0.516384 | -0.516555 | -0.516555 | 0.016 | 0.17 |
| j60_std | 3/5 L=6 | `dict(spec=base(5)+E0())` | 34549>32804 | [142, 63, 37, 8] | -0.505226 | -0.505253 | -0.505253 | 0.109 | 0.40 |
| j60_new | 3/5 L=6 | `mk(5,q1=has(SQ,L4,T4,Z4),q0=has(SQ,L4,T4,Z4))` | 91528>59139 | [238, 75, 19, 23] | -0.502191 | -0.502264 | -0.502264 | 0.279 | 0.91 |
| l8_noq0 | 1/2 L=8 | `mk(nn(5),q1=has(SQ,L4,T4,Z4))` | 217999>102273 | [202, 41, 33, 37] | -0.506421 | -0.508732 | -0.508734 | 0.269 | 0.94 |
| l8_more | 1/2 L=8 | `mk(nn(5),q1=has(SQ,L4,T4,Z4))` | 217999>102273 | [202, 41, 33, 37] | -0.506471 | -0.506713 | -0.506714 | 0.277 | 0.94 |
| k_stat | 1/2 L=6 | `dict(spec=mk(2)["spec"],odd=18,fives=8)` | 21572>2633 | [38, 27, 19, 23] | -0.516684 | -0.516824 | -0.516824 | 0.013 | 0.12 |
| k_spin3 | 1/2 L=6 | `dict(spec=mk(2)["spec"]+[(0,[(12,5)])])` | 30878>16675 | [38, 27, 19, 23, 40] | -0.516658 | -0.516711 | -0.516711 | 0.020 | 0.14 |
| s_nn5 | 1/2 L=6 | `mk()` | 28242>13301 | [92, 27, 19, 23] | -0.512530 | -0.513143 | -0.513144 | 0.037 | 0.22 |
| s_nn5stat | 1/2 L=6 | `dict(spec=mk()["spec"],odd=18,fives=8)` | 28242>13300 | [92, 27, 19, 23] | -0.512530 | -0.513142 | -0.513143 | 0.036 | 0.22 |
| m_two7 | 1/2 L=6 | `mk(nn(5),q1=has(SQ,L4,T4,Z4),two=((6,99),(7,2),(11,2)))` | 71964>36254 | [188, 27, 37, 23] | -0.509080 | -0.509154 | -0.509154 | 0.151 | 0.54 |
