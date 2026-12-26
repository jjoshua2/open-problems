# Changing the energy step where stripes cancel

**6×16 and 6×32 periodic Hubbard, 1/8 holes, U = 8, 26 December 2026. Research only.** Allowing a larger correction when stripe translations cancel looks promising. Restoring the old signs at fixed magnitude preserves most of the apparent gain. The main effect on these draws appears to be **how much the magnitude changes near cancellation**. The test cannot resolve a benefit from changing the signs themselves.

[Plan before this comparison](https://github.com/jjoshua2/open-problems/blob/aca72ca9759c260d542f3ebc1b72fe090da0ad9e/research/hubbard-response-edges/ENVELOPE_DESIGN.md) · [Estimator](envelope.py) · [Prototype](envelope_candidate.py) · [Exact controls](envelope_exact.log) · [Unchanged raw triple under full verification](triple-pair/README.md)

## Measured differences

All numbers are **gains in millionths of t/site** on matched configurations, with one chain jackknife SE. Each 6×16 parent is the eight-position sum from #225. Each 6×32 parent is the weighted triple from #287. All draws were reused. The old step is recomputed using the same estimator as the new one. Its estimate can differ slightly from the earlier [different edge balance](BRIDGE.md).

| [Bridge samples](envelope.csv) | Old mixed vs raw | New vs raw | New vs old mixed |
|---|---:|---:|---:|
| 6×16 first | 508 ± 58 | 606 ± 78 | 98 ± 35 |
| 6×16 repeat | 514 ± 84 | 622 ± 110 | 109 ± 59 |
| 6×32 | 606 ± 64 | 625 ± 69 | 19.1 ± 8.6 |

**The planned three-SE test failed on both transfer groups.** All three auxiliary weights gave positive central estimates for the increment in all three groups, but .1 gave only 0.9 ± 14.3 on 6×32. The other weights were .5 (primary) and 1. For the primary estimator every one-chain deletion retained gains over mixed of at least 83, 81 and 13 respectively. Absolute-weight sensitivities in these tables depend on the chosen auxiliary function. The signed energy is the physical quantity.

The larger scale that uses the entire sum of absolute values gained 136 ± 59, 171 ± 110 and 27 ± 16 over mixed. Applying the step before projection gave 13 ± 34, 29 ± 45 and −9 ± 21. Using the root mean square of the terms instead lost 233 ± 46, 253 ± 73 and 209 ± 41. The Euclidean norm alone was also unconvincing.

## What was changed

At a configuration let a be the vector of signed, weighted component amplitudes, including fermion parity. Write A = sum a, L = sites, H = total Hamiltonian and h = H/L. Use the previous [mixed increments](step_coeff.csv) as an odd function m of local energy relative to the fixed e₀ in [the original basis](step_curve.py). Write d = hA − e₀ A.

    old trial = A + |A| m(d/|A|)
    S = (|A| + sum |a|)/2
    new trial = A + D,  D = S m(d/S)

Use a zero increment where the scale is zero. If the terms agree in sign, S = |A| and the formulas coincide. During destructive interference the old increment is capped by a small multiple of |A|. The new cap can stay finite even when A vanishes. This uses the same component actions as the mixed step. It remains expensive. The [prototype check](envelope_candidate.log) covers the ten strongest cancellations at the first origin plus six fixed rows per cell, including two changed signs on each. Maximum log and phase discrepancy was below 2.85 × 10⁻¹⁴. Singular individual components still need a fallback.

## A way to measure node changes without dividing by the parent sum

For a real trial A + D, Hermiticity gives the energy numerator as the sum of (A+2D)hA plus the quadratic term ⟨D,hD⟩. For each origin set C = (A, λa) and r = D²/(C·C). The exact identity is

    ⟨D,hD⟩ = Σₓ rₓ Cₓ·(hC)ₓ
               + ½ Σₓᵧ (−hₓᵧ)[(rₓ+rᵧ) Cₓ·Cᵧ − 2DₓDᵧ].

The bracket vanishes on the diagonal. Expanding the two symmetric sums cancels the inserted term. When λ > 0 the denominator stays positive at a cancellation of nonzero terms. Set r to zero at an all-zero vector if D vanishes there. The sampled implementation requires nonzero individual component amplitudes to reconstruct their actions.

With sampling density ρ and one uniformly chosen legal hop x → y, use the degree at x times the off-diagonal summand without the half, divided by ρₓ + ρᵧ. The two orientations supply the half in expectation. Include the stride when subsampling edges. The code divides vectors by √ρ first and uses the equivalent factor √(ρₓρᵧ)/(ρₓ+ρᵧ). [All 72 small-ring comparisons](envelope_exact.py) with explicit Hamiltonian multiplication agreed within 1.12 × 10⁻¹⁵, including projected zeros. Dropping the bond correction gave errors up to .064 per site. This checks the estimator algebra. It cannot establish mixing on the larger cells.

## Does the sign change explain it?

In the three bridge groups, at least one translation origin flipped on 2, 4 and 75 of 3,200 rows respectively. Multiple origins can be equivalent. These flips carried only .30, .56 and .47 parts per million of the estimated new squared norm. We then [restored the old sign](envelope_signs.csv) while keeping the new magnitude. The gain of the unrestricted trial over that control was **0.1 ± 0.7, 9.8 ± 6.5 and −0.4 ± 1.2**. The sign-restored control still gained 98 ± 35, 99 ± 57 and 19.5 ± 8.5 over mixed. Sparse coverage of a node remains a limitation.

## Additional reused samples

[Earlier mixture runs and direct draws](envelope_replay.csv) give the following paired gains over mixed at λ = .5. Neither set is a fresh holdout. The four mixture seeds were themselves used in developing the mixed step. Direct sampling from A² can miss nodes of A and disproportionately weight a few rows. Its results are diagnostics only.

| Source | 6×16 | 6×32 |
|---|---:|---:|
| Earlier four mixture seeds | 85.6 ± 34.4 | 17.3 ± 7.6 |
| Earlier direct sampling | 103.5 ± 46.7 | 16.9 ± 9.8 |
| Exploratory equal-weight summary of bridge and mixture | 94.5 ± 24.2 | 18.2 ± 5.7 |

The [summary](envelope_summary.csv) was chosen **after** inspecting the results. It gives half the weight to the earlier mixture, half to the bridge, dividing the 6×16 bridge half equally between runs. SEs combine in quadrature assuming independent random streams and conditioning on fixed coefficients. They omit design and selection uncertainty. The direct runs get zero weight. At λ = .1 the 6×32 summary shrinks to 8.9 ± 10.4. This summary cannot replace the original test or establish a record.

## Replay

Use the [bridge](BRIDGE_REPLAY.md), [mixture](JOINT_REPLAY.md), [longer](LONGER.md) and [direct](DIRECT_REPLAY.md) archives in a scratch checkout. The CSVs for individual trials store trial minus reference in t/site. The summary reports gains. The first four commands need only NumPy, SciPy and the study sources and data.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python envelope_exact.py
python envelope.py
python envelope_replay.py
python envelope_diagnose.py
# Optional direct amplitude test after fetching and building the frozen components.
python fetch.py
bash build.sh
python envelope_candidate.py
```

The next useful test is a new matched bridge sample comparing the fixed half scale with mixed and the sign-restored control. Retain the same primary λ and report the other two. Avoid tuning the scale on that sample.
