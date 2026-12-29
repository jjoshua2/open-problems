# Can part of the short-range gain survive the tail check?

[Plan](https://github.com/jjoshua2/open-problems/blob/a333a7f8fd55334c1d25ffdedc354d04a0713571/claims/X-heg-window21.md) · [coefficients](ablate21.py) · [derivative check](shiftcheck.py) · [endpoint tests](data/ablateBuild.json) · [start reduction](starts21.py)

## Matching the two parametrizations

The 21P/30 four-shell liquid (star) and the short-range extension (regular) share the same evaluator and occupied orbitals. Pad the former's radial vector and matrix axes with two leading zeros. In a packed upper triangle use the rows with first index at least two. The shared centers agree exactly. The additional two centers can use regular's values because all their contractions initially vanish. Interpolate the parameters from that padded point. This is nonlinear in the state, even when all the parameters move by the same fraction.

On 131 points including squeezed and clustered inputs, the signs agreed at both endpoints. The low endpoint had maximum relative discrepancies of 7.48e−10 in the value and drift array, 1.55e−7 in energy and 7.90e−8 in kinetic energy, using absolute error divided by one plus absolute reference. The other endpoint reproduced every array exactly.

The scalar subset consists of the density coefficients c and f, pair splines u and quadratic moment coefficients H, V and W. It preserves every zero when the motion coefficients stay fixed. The complement moves coordinates or changes the corrected determinant, and also affects scalar fields evaluated on later coordinates. A motion-only trial therefore cannot isolate a nodal contribution. At the quarter step the scalar subset changed no signs and the remaining subset changed 12 of 131. This stress set is heavily enriched for artificial inputs.

## Direct screens

The reference is the same [stardraw0](data/stardraw0.json) in each eligible comparison. Each trial has 64 independent chains with 1,024 burn and 1,024 retained samples, alternating broad uniform and perturbed grid starts. The 65 largest absolute deviations from the median define the close-count column, with minimum scaled distance below .6. Hill uses the pinned verifier's two tail fractions. Errors in µHa/e delete chains and recompute cross-masses. A positive gain favors the change. These panels share the reference, so the rows are correlated.

| Fraction scalar / motion | Seed | Close | Hill | Raw bridge gain | Signed gain | Largest block SE of signed gain |
|---|---:|---:|---:|---:|---:|---:|
| [1/4, 1/4](data/starQstress0tail.json) | 21990100 | 49 | 2.321 | excluded | excluded | — |
| [1/2, 1/2](data/starHdraw0tail.json) | 21990110 | 60 | 1.689 | .079 ± .117 | [.121 ± .024](data/ablateH0angle.json) | .0246 |
| [3/4, 3/4](data/starTdraw0tail.json) | 21990120 | 58 | 1.433 | .454 ± .157 | [.169 ± .032](data/ablateT0angle.json) | .0340 |
| [1/4, zero](data/starUdraw0tail.json) | 21990130 | 55 | 3.377 | −1.701 ± .241 | [−1.865 ± .041](data/ablateU0angle.json) | .0416 |
| [Zero, 1/4](data/starMstress0tail.json) | 21990140 | 60 | 2.967 | excluded | excluded | — |

**No step qualifies.** Both positive estimates have Hill below 2. Treat their uncertainties as nominal. The scalar transplant is a decisive loss on this screen. Its independent direct difference was −1.771 ± .474, the separate [uniform and grid signed results](data/ablateUstarts.json) were −1.871 ± .065 and −1.859 ± .049, and the positive gradient-cost form gave −1.859 ± .039. Coefficients fitted after moving the coordinates do not in general describe the best scalar multiplier at the original coordinates. This test says little about a reoptimized amplitude.

The .0004 signed finite-difference stencil missed .05 µHa/e on Q, U and M. The first build stopped at Q. The immediate retry hit the exclusive-write guard. We retained the original receipt, reproduced it exactly and recorded the failures. Packaged log-Hessian AD passed .0001 on T. The other four missed on a high-gradient pilot point and its symmetry copies. An independent [rank-one continuation](pole.md) passed the original error threshold for [H](data/starHpole.json) and [U](data/starUpole.json), while [Q](data/starQpole.json) and [M](data/starMpole.json) missed at .000904 and .000902. Their direct paths are diagnostic only. No energy gain was evaluated for those two.

## The same states by start type

Recompute contrasts by deleting each chain, rebuilding normalization ratios after every deletion, using the compact sufficient statistics. For each of the longer comparisons below the two independent proposal laws (ordinary and guided) get equal weight. See the linked cards for every law and both kinetic balances. These are the original held-out draws. All columns give first minus second, in µHa/e.

| Comparison | Separate chains | Raw bridge | Signed | Signed uniform | Signed grid |
|---|---:|---:|---:|---:|---:|
| [Rounds to star](data/longStarstarts.json) | .162 ± .137 | .209 ± .040 | .259 ± .011 | .275 ± .016 | .243 ± .014 |
| [Equal refit to star](data/longControlstarts.json) | .215 ± .132 | .061 ± .021 | .0588 ± .0035 | .0588 ± .0039 | .0588 ± .0058 |
| [Star to regular](data/longRegularstarts.json) | −.044 ± .126 | .026 ± .069 | .188 ± .015 | .172 ± .011 | .205 ± .029 |

The matched incremental four-shell signal persists in both starts. The difference of separate chains alone is inconclusive. The regular result remains unsuitable for a precise absolute claim. See also [rounds to regular](data/longAllstarts.json) and the [training repeat](data/repShortstarts.json).

## Repeat

Run inside the same environment as [replay](replay.md) with the c33ce403 frozen export, pinned CPU Python and strict four-core limits. Start with fresh output names and the underlying banks from that replay.

```bash
(
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/ablate21.py build
)
(
  export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
  export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
  unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
  for k in starQ starH starT starU starM; do
    python3 -B window21/guard.py "work/window21/${k}points.resources" "$VPY" -B -u window21/point.py work/window21/rounds/state.py "$k" || test -s "window21/data/${k}jax.json"
  done
  for k in starQ starH starU starM; do
    python3 -B window21/guard.py "work/window21/${k}anchor.resources" "$VPY" -B -u window21/pole21.py work/window21/rounds/state.py "$k" || test -s "window21/data/${k}pole.json"
  done
)
(
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/ablate21.py 0 T
  for k in H U Q M; do run_heg window21/shiftcheck.py "$k"; done
  for k in H T U; do run_heg window21/starts21.py "ablate$k" "ablate${k}0"; done
  for c in longStar longControl longRegular longAll; do run_heg window21/starts21.py "$c" "${c}2" "${c}3"; done
  run_heg window21/starts21.py repShort repShort0 repShort1
)
```
