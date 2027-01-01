# Can the extra density triangles travel from 128 to 64?

**Yes, with a separately calibrated target background.** At $r_s=33$ on the polarized triangular 64-electron torus, the unscaled donor recovered **67.8 ± 2.3%** of the local refit's improvement in the fluid G and **77.0 ± 1.9%** in the floating crystal C. The fractions propagate covariance through independent delete-one-chain estimates of the whole ratio, conditional on the frozen fits. The prediction was the sign of the improvement in each phase. The numerical fractions are measurements.

[Protocol](plan.md) · [Midpoint rule](endpoints.md) · [Screen](screen64.json) · [Direct and paired results](results4.json) · [Fractions](recovery.json) · [Replay](replay.md)

## One million fresh draws

All energies are µHa/e. Use the same 64 Core at both endpoints within each phase. Measure both increments on every bank with coherent signs. Entries are mean ± chain SE, then maximum common block SE over 8 to 2048 retained steps.

| Paired gradient-price contrast | Fluid | Crystal |
|---|---:|---:|
| Core minus mapped | .09048 ± .00454 (.00432) | .12867 ± .00527 (.00568) |
| Core minus refit | .13351 ± .00487 (.00517) | .16705 ± .00550 (.00610) |
| Mapped minus refit | .04303 ± .00347 (.00343) | .03837 ± .00345 (.00365) |
| Core minus midpoint | .12826 ± .00437 (.00443) | .16765 ± .00510 (.00561) |

Each increment passed the .03 and three-error tests against Core. The target refit won every matched cell. **Averaging missed the gate** against the refit. Its saving was −.00524 ± .00174 G and +.00060 ± .00173 C. The midpoint lies below the endpoint average by .01627 G and .01979 C. Its very small curvature errors do not apply to the absolute energies.

### Direct local energy, independent seeds

| Arm | G | C | G minus C | Largest block error of gap | Gap 10 | Gap 11 |
|---|---:|---:|---:|---:|---:|---:|
| Mapped | −29232.124 ± .139 | −29234.133 ± .151 | +2.009 ± .205 | .228 | +1.985 ± .310 | +2.033 ± .270 |
| Refit | −29232.168 ± .145 | −29234.171 ± .140 | +2.003 ± .201 | .215 | +2.008 ± .293 | +1.999 ± .277 |

Direct raw paired gains over Core on the active chains alone were .0705 ± .0175 and .1302 ± .0235 for mapped G and C, .1291 ± .0207 and .1974 ± .0276 for refit G and C. Independent absolute differences are too noisy to rank the two corrections. No estimator combines direct energies from distinct states.

First-star power at the refit is .02457 ± .00005 G and .08726 ± .00023 C. The extra refitted shape field reduces C power relative to Core by .000187 ± .000005 while lowering its energy, consistent with the direction of the earlier [128 density response](../response33/README.md). A larger density peak is a poor objective for fitting energy. A 60° rotation relates these 64 twists. Full log amplitude, gradient, potential and kinetic traces rotate within $4\times10^{-11}$ on the checked configurations. The 128 twists are inequivalent. The [128 result](../pulse33/README.md) is +.435 ± .138, substantially smaller than +2.003 ± .201 here. System size, shell geometry and training differ. These data cannot establish an intermediate phase or a bulk crossing.

## Transfer equation and evidence

Take real products of three charge Fourier modes at closed triples with no principal-star leg. Sum by sorted radial bin, retaining ordered multiplicities and $1/(12N^2)$. Copy only the last 294 donor coefficients by bin and omit 31 absent on the target. All 263 target bins exist on the donor. On 64, project their gradients off 95 older density directions in an absolute-weight kinetic metric. Recenter on 64 and apply the same unit tanh cap. This tests transport of a radial kernel conditional on the target projection, center, Core and angular background. Both twists use the same coefficients.

Fit Core and a separate complementary shape step at the same Shared tangent. For a sampled source with signed weights $w$ and a bounded common log change $F$, let $W=w e^{2F}$, $K=500000/(64\,33^2)$. For $O$ a new log direction the half-derivative is

$$
\mathrm{Cov}_W(E_{\rm source}+K|\nabla F|^2,O)
+K\langle\nabla F\cdot\nabla O\rangle_W.
$$

This follows by differentiating the common-node energy ratio, with integration by parts in periodic scaled coordinates. [direction.cpp](direction.cpp) computes the second term with $\dot\rho_q=i\sum_i(q\cdot\nabla_i F)e^{iqx_i}$. Values and directional derivatives agree with the full basis on all 2,304 metric configurations to $9\times10^{-16}$ absolute. The force uses Local 0 and 1, metric Carry 2, screen Local 2. Those older banks had known parent energies. The mapped shape vector uses no target-force tuning. Screen savings .086/.145 mapped and .137/.181 refit for G/C, minimum relative weight ESS .896 and peak relative weight 57.62. All four fresh batches were separate from training and screening.

For each active field $H_s$ and desired increment $J$ the estimator on that bank is
$$
\frac{\sum w_s e^{2(J-H_s)}(E_{\rm Core}+K|\nabla J|^2)}
{\sum w_s e^{2(J-H_s)}}.
$$
The crystal endpoints see the same translation-invariant increment. Average these ratios equally across banks and twists. Form the midpoint gradient before squaring. The identity needs the same nodes, exact translation symmetry of the increment and a valid boundary term. The finite signed estimate can fluctuate. These positive amplitude changes preserve the polarized nodes.

## Controls and exceptions

Four batches, two per arm, four cells per batch. Eight independent chains per cell with mixed starts, 8192 discarded and 8192 retained, 7 leap steps, $1+q/(3N)$ bare-gradient guide. Raw $B=T_{\rm Lap}-T_{\rm grad}$ was −1.50 ± 2.25 G and −.84 ± 3.57 C mapped, +.36 ± 2.48 G and +2.33 ± 3.20 C refit. All 53 distinct maximum-influence signed probes passed at .001. Maximum anchor error $3.9\times10^{-14}$.

**Keep the time and start warnings.** Refit G10 early minus late was −1.383 ± .302 then +1.356 ± .202. The corresponding price gains moved +.0197 ± .0280 and +.0437 ± .0316. Refit C10 in batch 2 showed opposite shifts of T and V across starts and a single point accounted for 30.0% of squared price influence. Batch 4 C10 energy time split +1.70 ± .47. The refit equal-twist gap had early minus late −.397 ± .355 and uniform minus ordered −.125 ± .422. Mapped gap splits −.936 ± .508 and −.876 ± .405. All rows retained. For each card see [the diagnostic reader](diagnostics.py), including tail and component splits.

| Across direct cards | G | C |
|---|---:|---:|
| Weight ESS fraction | .984–.985 | .539–.587 |
| Minimum sign, maximum relative weight | 1, 1.57 | .957, 43.37 |
| Energy influence variance | 2328–2384 | 2833–3459 |
| Energy autocorrelation factor | 2.64–3.08 | 1.83–2.14 |
| Effective energy samples/s during direct jobs | 43.7–53.1 | 52.5–65.0 |

Largest energy split R-hat 1.00038. Rates include burn, sampling and evaluation, exclude builds and later audits. Further progress should test a physically new direction or fit the remaining target response against a frozen transferred field. Copying the radial coefficients alone leaves about .04 µHa/e in either phase.
