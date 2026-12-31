# Which conditions tighten the floor where the square magnet is hardest (J2 = 0.5 to 0.6)

Test bed 6x6, exact at J2 = 0.5: -0.503810. All floors are per site. "dual" is the solver's own value, an estimate of what the operator set can give (scatter about 5e-5 for the larger sets, 5e-4 or more for the smallest ones, see `t2_gs3`); "floor" is after polish and repair; "proved" is `proof.py` on the original, unreduced problem with the same matrices.

## Result

| set | J2 | proved floor | share of the old gap closed |
|---|---|---|---|
| old standard set (triples 5, quads 2x2, local gs) | 0.5 | -0.511307 | - |
| the same + spin-1 and spin-0 operators on chain-like groups of four | 0.5 | **-0.508771** | 34% |
| old standard set | 0.6 | -0.505253 | - |
| the same + groups of four | 0.6 | **-0.502264** | (exact value not computed here) |

1. **Spin-1 four-spin operators (S_a x S_b)(S_c.S_d) on the 17 connected groups of four within squared range 5 (2x2 square, L, T, Z) give almost everything** (+0.0033 to +0.0036 from the bond-triples set, whose best value is about -0.51244). The spin-0 ones on the same groups add only 0.0001 on top (h_noq0 against h_light).
2. **The free-moment reduction (below) makes them affordable.**
3. **The solver drops good equalities.** See "Finding in the main solver".

## Ranking by gain per cost

Gains in the dual value at J2 = 0.5. T2 = triples within range 2, T5 = triples within range 5. "Late" means trials that had full stationarity; early ones are marked in the table.

| rank | condition | start | gain | extra operators | cost |
|---|---|---|---|---|---|
| 1 | ground-state condition on spin-0 pairs and chiralities, local (already in use) | T2 | +0.0015 | 8 | none after reduction |
| 2 | collinear triples (0, 1, 2 in a row) | T2 | about +0.002 | 6 | none |
| 3 | spin-1 on T groups | T2 | +0.0017 | 24 | 0.013 to 0.020 s/step |
| 4 | spin-1 on Z groups | T2 | +0.0015 | 24 | 0.019 s/step |
| 5 | spin-1 on L groups | T2 | +0.0023 | 48 | 0.034 s/step |
| 6 | spin-1 on all L, T, Z groups | bond triples of T5 | +0.0034 | 96 | 0.035 to 0.139 s/step |
| 7 | triples with one short bond, range 5 | T2 | about +0.004 | 54 | 0.035 s/step |
| 8 | the other triples in range 5 (no short bond) | bond triples | +0.0004 to +0.0012 | 21 | 0.16 to 0.25 s/step |
| 9 | ground-state condition on all spin-0 pairs | T2 | +0.0005; at T5 below 0.0001 | 15 | none |
| 10 | spin-1 on BENT groups (corner plus a diagonal) | T2 | +0.0012 | 48 | 0.030 s/step |
| 11 | spin-1 on parallel or shifted bonds | T2 | +0.0007 | 60 | 0.040 s/step |
| 12 | spin-0 on L, T, Z groups | T2 | +0.0019; after rank 6 only +0.0001 | 48 | 0.044 s/step |
| 13 | ground-state condition on 2x2 groups of four | T2 | 0 to +0.0004 | 3 | slow set-up |
| 14 | operators with only short bonds, S_a (S_b.S_c) with b-c an edge | T2 | worse than taking all three pairings of the same sites | | |

No gain: spin 3 (e), stationarity of more five-spin operators (d), total spin (f), the energy condition (g), spin-1 and spin-2 ground-state blocks at T5 (zero weight in the certificate), diamonds (2,2,2,2,4,4).

## Why the failures fail

- **Total spin.** The Gram block holds S_tot at k = 0. At the optimum <S_tot^2>/N was 0.00003 to 0.0003, that is zero within convergence. Then positivity forces <O S_tot> = 0 for every O in the block, so the extra equations follow by themselves. (They would also need a separate argument for a ground state of non-zero spin.)
- **Energy as a localising condition.** If E is the ground energy, <H X> = N E <X>. With E fixed the optimum opt(E) at T2 rose from -0.51607 to -0.51574 (E = -0.515) and -0.51507 (E = -0.513). But a floor needs opt(E) > E, and the crossing lies at E = -0.5161: no gain. The relaxed state already has almost no energy variance (1.3 against (N E)^2 = 347).
- **Ground-state blocks.** Nearly every entry of these blocks holds a moment that appears nowhere else, so the entry is free. Only a few entries carry information. That is why larger `local` gives little, and why the reduction is so strong.
- **Spin 3 and five-spin stationarity** use known moments only, and the optimum already satisfies them within 5e-5.

## The free-moment reduction (`build.reduce`)

Moments that occur only in ground-state blocks and equalities, and all eight-spin moments, enter only through a few combinations. The reduction replaces them by a basis of these combinations and takes each such entry as its own variable. Feasible matrices are the same before and after, and `trial.py` proves each floor in the original problem with the same matrices, so the reduction is not trusted.

| set (6x6) | moments | factor entries | s/step |
|---|---|---|---|
| base(2)+E0(A,2) | 21572 to 2721 | not recorded to 0.39 M | 0.129 to 0.015 |
| base(5)+E0(A,2) | 43851 to 32984 | 24.3 M (first version) to 1.8 M | 0.083 to 0.053 (short timing) |
| T2, 80 spin-0 groups of four | 153843 to 32321 | 20 M | 0.06 (short timing) |

`relax.py` here also expands only the entries that are read, in pieces, to save memory.

## Finding in the main solver

`solve.Solver` inverts the Schur matrix of the equalities with `pinv(rcond=1e-10)`. Some equalities contain combinations of moments that no block sees; the 1e-9 regularisation then gives eigenvalues near 1e8 to 1e9, and the cut-off removes the useful ones (1e-3 to 1e-2). `schur.py` shows it: for the standard 6x6 set 40 of 60 equalities fall below the cut-off although the exact rank is 39. The published floors stay valid, but most of the stationarity conditions are not used. With the fix (T2 set) the dual value goes from -0.51659 to -0.51607; at T5 the gain is about 0.0001. All `t*` runs here, and all reduced runs before `g2_t2_515` in the table, have this fault; compare them only with each other.

