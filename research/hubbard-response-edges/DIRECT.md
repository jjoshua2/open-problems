# Direct sampling favors the weighted 6×32 stripe sum

**Research only, 26 December 2026.** The unfiltered three-position state passed the [predeclared test](https://github.com/jjoshua2/open-problems/blob/db29b8ef51647a2085a7b464836a36ae437e75cc/research/hubbard-response-edges/DIRECT_DESIGN.md). Direct sampling gave **−0.7590094 ± 0.0000938** per site, lower than [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) by **0.0003744 ± 0.0000960**, or **3.90 combined SE**. This is the practical candidate for a full verifier pair. The earlier [orbit estimate](LONGER.md) of .000285(61) used different draws and a different estimator.

[Protocol, math and builds](DIRECT_REPLAY.md) · [6×16](direct16.csv) · [6×32](direct32.csv) · [Chains](direct_chains.csv) · [Integrity audit](CACHE.md) · [Frozen follow-ups](https://github.com/jjoshua2/open-problems/blob/61977aca674d34d8b3b77712e0a16886e63d8bf5/research/hubbard-response-edges/ADAPTIVE_DESIGN.md)

## Direct means before correction

The 6×16 parent is the actual [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) state with all eight signed translations. The 6×32 parent uses the same parameters as #287 with **three** consecutive signed translations and weights **1, √2, 1**. We sampled each sum's squared amplitude directly. Energies in t/site. Parentheses give one SE in the last digits.

| State | Reported PR | Direct mean | First half | Second half | Difference in combined SE |
|---|---:|---:|---:|---:|---:|
| 6×16 eight | −.760047(24) | −.759896(227) | −.759732 | −.760061 | 0.66 higher |
| 6×32 triple | −.758635(20) | **−.759009(94)** | −.758979 | −.759039 | **3.90 lower** |

After 256 component sweeps and 128 discarded two-sweep corrected updates we kept all 4,096 draws from 32 chains on 6×16 and 16,384 from 64 chains on 6×32. Block acceptance was 81.0% and 90.0%. The late-minus-early difference was −.000329(368) and −.000060(170). Conventional split R-hat on energy was 1.0025 and 1.0020. Removing any single 6×32 chain and recomputing both the mean and SE left the advantage between 3.72 and 4.22 combined SE. [Block diagnostics](direct_diagnostics.log) show that counting draws as independent would understate the errors. We used whole chains.

The PR numbers are reported verifier estimates with sampling uncertainty. We added that uncertainty in quadrature for the direct comparison, assuming independent simulations. The SE excludes possible shared mixing or implementation bias. No new full verifier pair, upstream score or official record. The [old two-position partial score](pair-evidence/README.md) is excluded.

## What transfers to both cells

The following numbers are **millionths of t per site saved relative to the respective direct parent**. Positive means lower. These comparisons share draws, including 2,048 sampled hopping edges on each cell. They are much more precise than comparing absolute energies. In particular the 6×32 improvements here are **on top of the triple**. Do not sum their SEs as if independent.

| Correction | 6×16 | 6×32 | 6×16 absolute edge cost | 6×32 absolute edge cost |
|---|---:|---:|---:|---:|
| Fixed .06, width 1.5 | **415(25)** | **431(23)** | 285(22) | 303(20) |
| Secondary .12, width 1.5 | 580(66) | 616(84) | 60(72) | 107(74) |
| Learned curve, mixed cost | **570(51)** | **561(48)** | 226(45) | 305(44) |
| Learned curve, absolute cost | 451(29) | 435(24) | 287(25) | 308(21) |
| Learned curve, signed cost | 726(122) | 735(135) | −290(126) | 14(134) |
| Cheap pooled response ratio | 12.7(3.5) | 13.8(1.5) | 8.1(3.8) | 10.7(1.5) |

The fixed .06 correction was primary. It gave absolute estimates −.760311(225) and −.759441(92). The learned curves and response ratios are exploratory. We saw the 6×16 fixed-step summaries before designing them. Fits used **only** older orbit samples, with coefficients and test rules committed before evaluating the direct fitted effects. Candidate estimates use reweighting and an edge estimator on the directly sampled parents. These are no substitute for a separate score of a frozen candidate.

**What to take forward.** Learn how aggressively to change amplitudes as a function of the local energy error. The mixed curve improves on .06 by **155(27)** on 6×16 and **130(27)** on 6×32 with an additional matched comparison. Its absolute estimates were −.760466(225) and −.759570(99). On 6×16 that absolute comparison is only 1.85 combined SE below #225. Against .12 it lost 10(24) and 55(42), so we see no clear winner on mean energy alone. The mixed curve retains a larger gain under the absolute-cost sensitivity check. The larger signed-only estimate largely disappears or reverses in that test. Keep its uncertainty visible.

[Fit and replay](step_curve.py) · [knots](step_coeff.csv) · [all contrasts](step_test.csv) · [slow deterministic amplitude](direct_candidate.py)

For L sites, set q = (e − Eref)√(96L), where e is parent local energy per site and Eref is the corresponding reported PR value. Fit one monotone piecewise-linear h of |q| across both sizes. It starts at zero and stays constant past 10. Multiply the full signed sum by 1 − sign(q) h(|q|). Constrain knot increments to be nonnegative and their sum to be at most .24. With ΔN and ΔW denoting changes to numerator and norm, minimize (ΔN − Eparent ΔW)/Wold plus .002 times the squared increment norm. Weight the two cells equally. The mixed fit uses half signed and half absolute cost during fitting, then uses the actual signed cost for testing. Its largest amplitude change is **12.28%**. This still requires a local energy at inference.

## A cheaper option with a working host

Let A be the signed response-corrected sum and B the same signed sum with its Jastrow and determinant but without the two-body response factor. Use r = 2(1 − B/A) and multiply A by

$$
1+\frac{0.018838788047658706\,r+0.007722356410644014\,r^2}{1+r^2}.
$$

The two coefficients were fitted jointly on the old orbits with a mixed-cost quadratic and ridge .001. The extra factor stays within 1.72% of one. A and B come from **one determinant evaluation per translation**. The [standalone builder](pack_inverse.py) exports both signed logs at once, including neighboring moves. It uses homogeneous arithmetic near cancellation and preserves the original nodes. No extra local-energy call. The fixed positive quadratic by itself lost 15.5(11.5) and 24.3(6.7). Keeping the odd term helped. Separate fits gained 11.8(3.1) and 16.1(1.9). The shared rule is more useful for testing transfer.

[Old-orbit fit](inverse_fit.csv) · [direct test](inverse_check.csv) · [host checks](check_inverse.log) · [build hashes](pack_hosts.log)

**Single-position transfer.** We then [froze the test](https://github.com/jjoshua2/open-problems/blob/5c13f301a37841e3f2fc21f54ca392faa44ca368/research/hubbard-response-edges/SINGLE_DESIGN.md) before drawing 48 new chains of 96 rows directly from the original one-position #287 state. At seed 42359, after 256 warm-up sweeps, thinning by three, the parent measured −.758476(227). The pooled ratio gained **11.46 ± 4.21** millionths, 2.72 SE, with 9.47 ± 4.24 under absolute cost. The two halves gained 13.4 and 9.4. **Inconclusive** under the specified three-SE rule. The .06 positive control gained 458(30). The first single-position host test selected a three-term reference by mistake and stopped on a dimension check. The corrected test uses one term. All five [isolated log-amplitude checks](direct-checks/) passed.

[Fresh transfer](single32_check.csv) · [sample and replay](single_transfer.py) · [raw sample](single32_42359.npz)
