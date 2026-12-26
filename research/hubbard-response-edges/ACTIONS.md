# A correction using the bare state's local energy

**6×16 and 6×32 Hubbard, periodic, 1/8 holes, U = 8. Research screens, 26 December 2026.** The cost of the fitted [mixed step](DIRECT.md) comes from evaluating the full response at each legal hop. A cheaper intermediate option emerged. Keep the full response in the parent amplitude but evaluate the hopping sum of its **bare** component inside the multiplier. The frozen six-coefficient version transferred across seeds and sizes. The full mixed step still gives the larger energy gain.

[Design](https://github.com/jjoshua2/open-problems/blob/f936ba683ac94d2b4a7a045228f254ff3da6a9c0/research/hubbard-response-edges/ACTION_DESIGN.md) · [Fit frozen on the first 6×16 bridge](https://github.com/jjoshua2/open-problems/blob/0d769807692c68bd0584dfb56a473ce27992be99/research/hubbard-response-edges/bare_coeff.csv) · [Trial table](bare_test.csv) · [Follow-up design](ACTION_FOLLOWUP.md) · [Full verifier attempt on the raw triple](triple-pair/README.md)

For a different way to use the full mixed action, see [the cancellation tests](ENVELOPE.md). The larger amplitude change near a small projected sum helped more than the sign change itself on the archived draws.

## What transferred

A positive gain is reference minus trial, in millionths of t/site. The [tables](bare_test.csv) store the opposite sign in t/site. Each ± gives one whole-chain jackknife standard error, conditional on the frozen coefficients. Each column uses 3,200 draws over 40 chains and 800 sampled hops. These are the **same 9,600 draws** as [BRIDGE](BRIDGE.md), with additional calculations on their configurations. The repeat and the larger cell were left out of the fit. Other analyses on them were already known.

| Correction vs raw parent | 6×16 eight, fit group | 6×16 eight, repeat | 6×32 weighted triple |
|---|---:|---:|---:|
| Previous pooled ratio | 4.9 ± 3.3 | 14.2 ± 3.5 | 15.1 ± 2.7 |
| Clipped bare action | 79.8 ± 9.2 | 79.5 ± 9.5 | 76.7 ± 7.4 |
| Planned residual | 81.1 ± 9.1 | 82.7 ± 8.6 | 78.9 ± 6.7 |
| **Frozen six coefficients** | **113.9 ± 14.3** | **116.9 ± 16.1** | **111.8 ± 11.4** |
| Same fit with absolute edge cost | 85.2 ± 15.0 | 57.6 ± 12.0 | 76.7 ± 11.9 |
| Full mixed step | 531 ± 68 | 511 ± 88 | 619 ± 68 |

The planned residual and the fitted version both exceed three SE over raw on each transfer group. **The +3z adjustment alone has no resolved energy advantage** over clipping the bare action. The fit improves over plain clipping by 37.4 ± 8.9 on repeat 6×16 and 35.2 ± 6.1 on 6×32. Against the previous pooled ratio these gains are 102.8 ± 15.2 and 96.7 ± 10.8. All single-chain deletions retained gains over raw of at least 106 and 108 respectively. The repeat gave 102 and 132 in the two time halves, the larger cell 105 and 119. The largest single sampled edge contributed 6.8% and 5.9% of absolute edge cost. The absolute-cost row is a sensitivity check. The physical expectation uses signed hopping.

On 6×32 the same fit gave 111 ± 11 on one position and 109 ± 12 on eight, relative to the corresponding raw sums. It added only 34 ± 34 on top of the triple's mixed step. The corresponding 6×16 increments were −6 ± 36 and 7 ± 60. **Do not stack these gains or add them to a PR energy.** The reference offsets in [BRIDGE](BRIDGE.md) still apply.

## The formula

Let A be the corrected signed sum, B the bare sum with the same translations, L the site count, and H the total Hamiltonian. Let e₀ be the fixed per-site reference, −.760047 for 6×16 and −.758635 for 6×32. The triple weights are 1, √2, 1. The eight-position sum has equal weights.

    z = 1 − B/A                     k = (HB − L e₀ B)/A
    r = 2z                          s = 2 sqrt(L/96)
    b = tanh(k/s)                   u = tanh((k + 3z)/s)
    q = r/(1 + r²)                  v = rq

The planned trial is A(1 − .025u). The fitted trial multiplies A by 1 plus the dot product of [the frozen coefficients](bare_coeff.csv) with (b,u,q,v,uq,uv). The coefficient absolute sum is below .09 and all features are bounded by one. The multiplier preserves the sign and extends the trial to zero wherever A vanishes. [The fit](bare_fit.py) uses the centered local-energy term, the average of signed and absolute edge costs and a .004 diagonal penalty. Replaying the fit checks the stored weights, then uses the stored bytes for transfer. Last-bit changes in floating reduction order had no effect on the displayed contrasts.

[Direct-data regressions](action_regression.csv) found correlations of k with z of −.642 and −.686. Using u in place of b increased the fraction of local-energy variance explained by a one-variable regression from 13.9% to 17.9% and from 11.8% to 13.7%. An energy improvement also depends on the change across a hop. Better prediction alone gives no guarantee.

[The prototype](bare_candidate.py) used **41.6 vs 85.0 CPU milliseconds per row on 6×16** and **57.9 vs 114.9 on 6×32** for bare vs full mixed, on the same 40 rows per cell with one thread. These are [small timing checks](bare_candidate.log) of standalone amplitudes. Each bare evaluation still visits every allowed hop. Neither timing measures end-to-end sampler speed or cost relative to the cached raw host. The prototype rejects singular components and near cancellations. It needs a stable fallback before scoring.

## Testing the sign-changing direction

For A and B put T = 2(A−B) and Q = AT/(A²+T²), with zero at simultaneous zeros. The proposed release trial is A + .055 AQ + .026 TQ − .016 T. The last term can change the sign near a zero of A. For each sampled parent we evaluated every legal hop in [eight homogeneous basis functions](action_study.py). This removes edge subsampling noise for those trials. It leaves uncertainty from sampling the parents. Off-diagonal cross terms with A can use ⟨F, HA⟩ in place of ⟨A, HF⟩. Both have the same expectation by Hermiticity. Putting H on the sampled parent greatly reduced the noise here.

| Full-hop gain vs raw | 6×16, 4,096 parents | 6×32, 2,048 parents |
|---|---:|---:|
| Pooled ratio | 13.0 ± 3.5 | 17.4 ± 3.5 |
| Stronger ratio | 14.7 ± 6.1 | 25.2 ± 6.1 |
| Sign-changing trial | 1.6 ± 8.3 | 27.6 ± 23.6 |
| Same trial with symmetrized cross terms | −48 ± 94 | 106 ± 70 |

The 6×32 parents are every eighth row across all 64 direct chains. With all the direct draws, the one-edge release estimates were −67 ± 89 and 15 ± 75. Redistributing the diagonal and edge terms with [damping](pole.py) changed them to 20 ± 17 and 119 ± 77. The [full tables](action_report.csv) show no compelling benefit. No sampled parent changed sign. These draws provide weak coverage near a true zero, and exact parent nodes carry no sampling mass. The stronger ratio also failed its earlier cross-seed test.

## Additional failures worth retaining

* [Hermitian control](action_control.csv). For any of these real trial functions F the mean of (HF)/A − (F/A)(HA)/A under A² is zero. A scalar control and seven-variable ridge fit on half the 6×16 chains both increased variance of chain means on the other half by about 14% and on 6×32 by 1–2%. Keep the direct estimator.
* [Continuous component selection](action_shape.csv). At the same .1 cutoff, a cubic ramp from .1 to .2 lost 8 ± 8, 5 ± 12 and 9 ± 6 against the hard cutoff. Renormalization did not rescue it. The .05 and .25 sensitivities are archived too.
* [Curvature](action_shape.py). With mixed increment m, the first 6×16 fit added .12320 m² divided by the maximum mixed magnitude. The estimated gains over mixed were 0.4 ± 6.8, 11.0 ± 10.5 and −5.5 ± 7.1. Neither this nor the component ramp passed its transfer gate.

## Reproduce

Use a scratch copy with the [direct](DIRECT_REPLAY.md) and [bridge](BRIDGE_REPLAY.md) arrays, the [16 new action files](action-archive.sha256), Python, NumPy and SciPy. No shared libraries are needed for replay. The [independent audit](action_audit.py) reconstructs raw signed amplitudes and edge ratios separately. It matched the reference and trial energies, gains, absolute-cost contrasts and their standard errors [within 3.4 × 10⁻¹⁶](action_audit.log).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c action-archive.sha256
python action_audit.py
python action_report.py
python bare_fit.py
python action_control.py
python action_shape.py
```

For fresh actions in a separate scratch copy, build the pinned sources first. Remove any cached neighbor directories and bare action arrays **in that disposable copy** or the generators will reuse them. The [signed rebuild check](check_actions.log) compared 1,424 legal neighbors of four parents, with maximum basis-action error below 3.07 × 10⁻¹⁴. The bare-only path agreed with the bare output of the full path.

```bash
python fetch.py
bash build.sh
bash build_neighbor.sh
python check_actions.py
python neighbor.py 16 direct full
python neighbor.py 32 thin full
python action_report.py --pack
python bare_actions.py 16 bridge
python bare_actions.py 16 rep
python bare_actions.py 32 bridge
python bare_fit.py
python bare_candidate.py
```
