# A six-size trial from a single 26-electron input

**Keep the new Coulomb correction together with correctly normalized Fourier transfer.** At 30, the filter lowered the estimated energy on each of six normalized trials. The gain depended strongly on how the starting charge correlations were transferred. The clearest evidence comes from the opposite signs seen with two treatments of the same modes at the same N and spin.

All numbers here are µHa per electron with one estimated sampling SE. Positive gains mean lower energy. The reference for the filter already includes the whole displacement, reciprocal action and quarter-spacing radial correction. This is an incremental gain. The [source](../HEG2D-tangent) incorporates upstream fits at 26/10 and 26/20. The half spin rule was developed at 37. No variational parameter is refitted at deployment.

| N and spin at 30 | Filter gain on normalized input | New energy | Evidence |
|---|---:|---:|---|
| 18 balanced | 5.53 ± 1.15 | −31969.95 ± 10.91 | Fresh repeat |
| 26 balanced | 5.98 ± 1.01 | −31883.79 ± 8.60 | Fresh repeat at source size |
| 29 polarized | 3.78 ± .88 | −31892.87 ± 6.93 | New contrast on saved positions |
| 37 polarized | 3.04 ± 1.29 | −31932.66 ± 12.04 | New contrast on saved positions |
| 42 balanced | 5.03 ± 1.05 | −31897.57 ± 10.38 | New contrast on saved positions |
| 58 balanced | 5.54 ± 1.23 | −31864.16 ± 9.31 | New contrast on size test |

The table assembles a rule after development. It is not six blind forecasts. Source choice still matters. At 29 and 37, using a separate 21-electron polarized input gave −31917.84 ± 9.45 and −31955.71 ± 9.30 with the new filter and older doubled compensation. These estimates are lower than the corresponding single-source means. There is no claim of near-exact ground-state energies.

## How much breadth is useful?

[Before sampling](https://github.com/jjoshua2/open-problems/commit/240cb8b97c7f5a77f0b60ee7b21cd259df4b18c7) we held density and spin fixed and moved to 18 and 58. Both are balanced Gamma closed shells. Use the same spectral corners as [before](METHODS.md). The last column concerns the earlier reciprocal plus radial update against its own base, separate from the spectral corners.

| At 30 | M | A | I | G | Reciprocal + radial |
|---|---:|---:|---:|---:|---:|
| Forecast copied from 26 | −7.87 | −10.96 | 33.63 | 14.81 | Positive |
| 18 | −9.41 ± 1.97 | −13.90 ± 1.96 | 34.53 ± .57 | 11.22 ± 3.08 | 40.67 ± 6.95 |
| 58 | −7.47 ± 1.23 | −11.52 ± 2.21 | 35.41 ± .80 | 16.42 ± 3.39 | 51.64 ± 6.98 |

The largest deviation from 26 was 1.94 combined SE. The separate $150(10/r_s)^{4/3}$ prediction of 34.67 passed the preset ±3 tolerance at both sizes. This tests size stability at one density. It cannot establish the exponent. The quarter-spacing term itself saved 1.870 ± .237 and 1.868 ± .218 on top of reciprocal. The effective weight fraction on the corrected trial fell from .623 to .234. A heat-kernel control fell below .15 at 58. Additional particle counts will need better sampling before a wide scan is attractive.

**Smaller boxes.** Keep the support H at the smaller of source and target half lengths. At 18, truncate by projection rather than cutting through a nonzero function. With $x=R/H$, minimize $\int_0^1 x(\delta u')^2dx$ and $\int_0^1 x^3(\delta\eta)^2dx$. These are the squared changes in radial log-gradient and pair displacement with the 2D area measure, omitting constants. Work in the inherited polynomial spaces with a cubic cutoff. Fix $u'(0)=H\gamma$ in x units and solve the remaining linear projections by Gauss quadrature. The normal equations contain only source functions and geometry. At 58 the source functions fit unchanged. Continue the charge using [full-orbit normalization](METHODS.md) at 30. Above the source mesh retain the projected radial part alone.

**Map stability.** For an image field $d\exp(-b|d|^2)$ the two derivative eigenvalues are $e^{-z}$ and $(1-2z)e^{-z}$ for $z=b|d|^2$. Both lie between $-2e^{-3/2}$ and 1. Apply this interval to the positive and negative speed sums separately, then add absolute image tails. The complete graph identity $\sum_{i<j}|v_i-v_j|^2=N\sum_i|v_i-\bar v|^2$ bounds the assembled operator. [breadth.py](breadth.py) gives step bounds .4154 and .9134 on the retained image branches. They are below one. The finite periodic sum has exponentially small wrap truncation errors. This estimate controls the derivative away from wrap seams and does not prove exact global invertibility of floating point code. The inherited adapter initially limited N to 21–74. We extend the local research wrapper to 18, keeping the original file unchanged.

## Two pieces of the improved amplitude

Keep the [existing notation](../HEG2D-response/RESPONSE.md). Put $p=1+r_s/20$, $s=p\tau$ and $V_t$ equal to the periodic potential with nearest Coulomb singularity softened to $\operatorname{erf}(R/(4\sqrt t))/R$. The old action was $-sV_\tau-L^2|D|^2/(2s)$. Use one time s in the action. Add a smooth long-wave term to give

$$
A_*=-sV_s-\frac{L^2}{2s}|D|^2
-\frac{s}{3}\sum_{k\in K_+}\frac{2\pi}{L^2|k|}\operatorname{erfc}(2\sqrt\tau |k|)e^{-(r_s |k|)^2/4}(|\rho_k|^2-N).
$$

Here $K_+$ uses one member of each nonzero reciprocal pair. This is an input amplitude, with the same physical quarter correction and eight-step map. The bare Hamiltonian is unchanged. The time choice follows the reciprocal prefactors. The **one third is empirical**. The earlier power law and the 2D parallel contact slope do not derive it.

For the Fourier identity write $\operatorname{erf}(R/w)/R=(2/\sqrt\pi)\int_0^{1/w}e^{-a^2R^2}da$. Transform each Gaussian in the plane and substitute $z=|k|/(2a)$. This gives $2\pi\operatorname{erfc}(|k|w/2)/|k|$. A planar Gaussian convolution would instead multiply $2\pi/|k|$ by a Gaussian. A normalized Gaussian hole of width $r_s$ contributes $h=e^{-(r_s|k|)^2/4}$. [Nagy, Zabala and Echenique](https://doi.org/10.1088/1367-2630/11/6/063012) use one or two hole factors in an interaction model. We tested the shapes in a variational amplitude only. On [four development cases](plasma), multiplying the softened factor by $1-h$ lost 29.8–42.3. Squaring that factor did worse. The reverse change at full strength also failed, including overlap at 37/40. The new filter adds only one third of h and broadens the core. The development wide arm uses a Fourier difference, equivalent to changing the periodic image sum up to constants and truncation. The held time arm changes the nearest image as specified above.

## What transferred, and what failed

- [Registered contrasts](https://github.com/jjoshua2/open-problems/commit/a907977327859ca29f639fcb4bc4d7f8ba8f91fd) on already sampled 18, 29, 37, 42, 58 at 30 gave an equal-cell mean of +.26 ± .37 for width alone and +2.15 ± .49 for both changes. The three balanced cells gave +5.30 ± .62 together, and two spin-converted inputs gave −2.58 ± .81. The latter also lost 1.92 ± 1.30 at 29/20, 2.97 ± .66 at 29/40 and 2.16 ± 1.33 at 37/20. These use the older doubled transfer on those polarized cells.
- [Crossed prediction](https://github.com/jjoshua2/open-problems/commit/e6a7703c81f74321376ae4d784b13951cfdac605) failed for both spin-matched polarized states. At fixed target spin, starting from 21 gave gains of 4.84 ± 1.10 and 4.34 ± .90 at 29 and 37. Locally anchored 42 gained 6.00 ± 1.35. Both new balanced repeats passed, with equal-cell average **5.76 ± .76**. Subgroups are descriptive and equal-cell errors exclude between-system scatter.
- [Normalization intervention](https://github.com/jjoshua2/open-problems/commit/8e33f63aeb3386e42b10a2f33b859f0ef4e0b955) predicted the reversal after inspecting the second charge shell. Its ratio to the ideal-shell RPA estimate was .967 and .941 for converted 29 and 37, versus .857 and .853 for spin-matched inputs. The first shell barely differed between sources at fixed N. Changing all eight modes to correct normalization raised the filter gain by **6.23 ± .28 and 5.76 ± .38**. Controls changed by .06 ± .11 at 42 and .44 ± .17 on spin-matched 37. The nodes and displacement were fixed within each comparison. We have not isolated one shell as the cause. [Paired four-corner results](normalized.json).

For two added input log amplitudes F and H, the mixed saving at fixed weight has integrand $-2b(J^{-T}\nabla F)\cdot(J^{-T}\nabla H)$ with $b=10^6/(2NL^2)$. It follows by expanding the squared physical gradient. All terms affine in either amplitude cancel. The remaining contribution to the observed mixed saving comes from the change of normalized weights. [action_split.py](action_split.py) separates these parts by using the reference weights for the quadratic term. For width and long-wave changes on the original five cells at 30 the kinetic piece ranged from 1.73 to 1.88, even where the net gain reversed. This second example of stable coupling with unstable individual costs suggests testing the analogous projected cross term before introducing more spin-specific coefficients. It differs from the older motion-amplitude I.

## Fresh density falsification test

[Locked before sampling](https://github.com/jjoshua2/open-problems/commit/a81b98ed0aebeda92d3a244439edefa9561a48ea) · [Direct result and failed alternatives](blind.json) · [Derivative and compression checks](blind_checks.json)

At polarized 29/35 the starting draws came directly from the normalized trial. This reverses the sampling direction of the 30 ablation. There was no local pilot. The thermodynamic Hamiltonian convention and finite N were fixed.

| Quantity | Forecast | Result |
|---|---:|---:|
| Original motion–amplitude I | 28.23 within 3 | 28.79 ± .43 |
| New filter on normalized transfer | above 2 | +2.30 ± .93 |
| Same filter on doubled compensation | negative | −3.48 ± .88 |
| Change in filter saving | 6 within 2 | **5.78 ± .21** |

The mixed contrast is precise because it uses all four arms on each position. Leave-one-chain-out values ranged from 5.68 to 5.86. The largest split discrepancy was 1.03 SE. All four forecast point criteria passed, though the normalized saving is only .30 above its threshold. The final trial gave −27647.24 ± 9.70 and saved 38.08 ± 5.95 against the starting state. **The simpler long-wave boost alone saved 3.38 ± 1.02** against reciprocal plus radial in this batch, while widening alone lost 2.79 ± .62. The two-part filter is not uniformly best. There is no separately optimized reference at 29/35. Do not infer an exact correlation energy or a universal factor of six from this one test.

## Use and reproduce

From HEG2D-size on the research branch, with the [same environment and dependencies](REPLAY.md), run

~~~bash
bash breadth_replay.sh
~~~

This checks the manifests, compiles the kernels, recomputes statistics from saved arms, verifies recorded pressure and derivative results, and checks generated parameters. To build the physical wavefunction after compilation, from this directory use

~~~bash
source env.sh
python - <<'PY'
from action_state import generate,build
instance,params=generate(29,polarized=True,rs=35)
apply=build(instance)
# sign, log_abs = apply(params, positions_in_bohr)  # shape (batch, 2*N)
PY
~~~

The [research adapter](action_state.py) also supports the six normalized rows at 30. The source at 30 is itself derived from fitted 26 inputs at 10 and 20. Upstream files and metadata are unchanged. Checkpoints carry the radial cutoff in bohr. The adapter uses the inherited dense inverse map. [Cartesian checks](adapter_errors.json) at two transported points per case compare signs, log amplitudes and gradients with the independent forward computation. Maximum absolute gradient discrepancy in fractional coordinates was below 3e−12. The smooth filter changes neither the determinant nodes nor the leading radial cusp. The inherited backflow contact issue remains. The separate nodal patch is excluded here.

For a full numerical rebuild use **a disposable checkout**. Run bash breadth_regenerate.sh to regenerate from the saved raw rows, including the earlier package's input data. Appending --sample also regenerates the five new batches from their seeds. The original hash manifests describe the committed draws. Stochastic rebuilds should be compared statistically. The initial 26 check attempted an eight-shell pressure calculation with four coefficients. Padding the four absent entries with zeros in the diagnostic fixed the shape mismatch and the checks were rerun. No draws or coefficients changed.

Five batches total 9,600 correlated configurations. Each used 24 independent chains with alternating uniform and .14-compressed starts, 4800 warmup moves and 80 retained every 64 moves. No restarts. Sampling targets the specified base. Changes use paired importance weights including the map determinant and physical gradients. We require moving chains, weight ESS fraction at least .15, peak chain mass at most .25, split rank/folded R-hat at most 1.05, start and time splits at most three combined SE, and negative full-density compression screens. Each screen has eight probes and 15 contractions including the volume term. Errors on primary changes use the larger of blocked influence and chain jackknife estimates. The two decomposed contributions use chain jackknives. Passing these finite checks cannot rule out slower mixing.

[All base contrasts](breadth.json) · [Fresh repeats](crossed.json) · [Filter comparisons](action_totals.json) · [Contributions](action_split.json) · [Normalization comparisons](normalized.json) · [Controls](action) · [Initial pressure checks](breadth_checks.json) · [Filters](filter_checks.json) · [Repeats](crossed_checks.json) · [Crossed filters](cross_filter_checks.json) · [Normalization](norm_checks.json)
