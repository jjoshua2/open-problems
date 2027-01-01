# Wigner order, quantum corrections and 55 stronger finite bounds

January 1, 2027 · [Original proof package](../wigner-gaussian/README.md) · [Finite results](finite/comparison.csv) · [Checksums](SHA256SUMS)

## What changed

| Question | Conclusion | Evidence |
|---|---|---|
| Does the classical argument work? | Yes, given the cited Gaussian minorant. The quadratic estimate also uses uniform coefficient bounds in its explicit construction. | [Classical review](CLASSICAL.md) and [6,348 subset tests](classical-checks.txt) |
| Does the quantum argument work? | Yes, under its stated inputs. The lower theorem requires shortest scaled period above $3a$. The square trial has a finite-size error. | [Quantum review](QUANTUM_REVIEW.md) and [tests](quantum_check.txt) |
| Can six-neighbor order persist far from a tag? | The same rotation and phase fit a growing window. With sufficiently slow box growth, six allowed Fourier modes have normalized intensity tending to one. | [Proof and obstruction](ORDER.md) and [independent review including distinct matches](ORDER_REVIEW.md) |
| Can we quantify the correction? | A force-field proof avoids first-shell curvature. It gives a finite inequality and an asymptotic lower coefficient above 0.313 in Ha/e. | [Force bound](FORCE.md) and [independent review](FORCE_REVIEW.md) |
| Does a finite certificate beat our ledger? | Yes. All 50 entries with $r_s\ge10$ and five balanced $r_s=5$ entries improve. The other 18 incumbents stand. | [Signed radial split](finite/README.md), [audit](finite/FINITE_REVIEW.md) and [all endpoints](finite/comparison.csv) |

The first two reviews used separate fresh-context AI reviewers against [ba4097d5](https://github.com/jjoshua2/open-problems/tree/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian). The classical reviewer cross-checked the quantum reviewer's new force argument. The quantum reviewer audited the growing-window extension. Another reviewer audited the finite checker, replayed its inputs and independently implemented the finite arithmetic. These are independent runs within one model family. We did not obtain external human peer review or rebuild OpenAI's Lean development. The [OpenAI theorem and construction](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean) remain cited inputs to the analytic comparison.

**Subsequent independent proof:** the [positive-Hessian tensor envelope](POSITIVE-HESSIAN.md) strengthens the conditional asymptotic lower coefficient to >0.442 Ha/e multiplying $r_s^{-3/2}$ (factor $\\sqrt{2}$ over the scalar-force coefficient). Its sufficient finite onset is far too conservative for current benchmark cells; it does not cause the separate 55 finite gains. [Independent registry audit](finite/REGISTRY-AUDIT.md) confirms exactly the 55 endpoint changes across all 1,868 active entries.

The [independently reviewed aggregate negative-curvature inequality](AGGREGATE-ANISOTROPY.md) offers an explicit finite-onset expression without the local-defect counting constant. Its coarse asymptotic limit is weaker (about 0.384); finite competitiveness is not established. The [finite-coefficient diagnostic](AGGREGATE-FINITE-DIAGNOSTIC.md) explains why conservative derivative constants cannot beat the present rows, and identifies an explicit linear trace-tail route for further proof work. That route now has an [explicit linear-in-defect tail lemma](ARBITRARY-SUBSET-TRACE-TAIL.md) with [independent mathematical review](ARBITRARY-SUBSET-TRACE-TAIL-REVIEW.md): it removes a particular square-root derivative penalty at fixed slack, but its constants have not yet been shown competitive at finite density. The subsequent [finite coefficient obstruction](AGGREGATE-FINITE-OBSTRUCTION.md), with [independent review](AGGREGATE-FINITE-OBSTRUCTION-REVIEW.md), rules out reaching the required coefficient at $r_s\le75$ with the present aggregate formula even if all other penalties vanish: the old anisotropy cost alone is too large. Future work must improve that estimate or its conversion into an energy penalty; this is not a no-go result for the Hamiltonian. The independently reviewed [angular quartic refinement](ANGULAR-QUARTIC.md) reduces the worst-case quartic compatibility coefficient from 4 to 31/12 and gives an adaptive quadratic anisotropy-defect inequality. Its improved aggregate formula still cannot reach current finite-record thresholds. [Independent review](ANGULAR-QUARTIC-REVIEW.md). A separate [signed nearest-shell theorem](SIGNED-NEAREST-SHELL.md) identifies a sharp positive-metric factor 2 and sharper signed factor 5/3 on the ideal triangular lattice. Its [independent review](SIGNED-NEAREST-SHELL-REVIEW.md) verifies the stripe equality and an isolated-triangle obstacle: arbitrary near-triangular patches still require boundary/defect control. The next analytical route keeps negative tangential contributions instead of discarding them. That route now has a [regular-patch signed Hessian bound](SIGNED-PATCH-BOUND.md) with an explicit boundary and linear defect penalty, plus a [weighted Taylor descent refinement](SIGNED-PATCH-TAYLOR.md). [Independent review](SIGNED-PATCH-REVIEW.md) verifies graph development, counting and signed Taylor estimates; finite constants are still too costly, and full continuum integration-by-parts/offshell clipping remains open.

The independently reviewed [separated-disk tensor tail](RETAINED-DISK-TENSOR-TAIL.md) gives a direct angular upper envelope for retained distant neighbors, a linear-in-defect bound for discarded labels, and an occupied-annulus Loewner subtraction. The same work proves a parameter-uniform obstruction for the present large-defect-cost signed-patch force formula: it would require a defect-count coefficient below 390, while the current proved coefficient exceeds $4.4\times10^{18}$. This rules out merely tuning that sufficient formula, not improving the underlying physics bound. [Independent review](RETAINED-DISK-TENSOR-TAIL-REVIEW.md).

An [independently reviewed conditional annular occupation lemma](RETAINED-ANNULUS-OCCUPATION.md) uses rotation-free angular arc packing and a stronger biharmonic disk mean to quantify subtraction from the far-tail tensor. It gives a linear-defect occupancy result if a scalar radial gap can be proved. A crude Gaussian cap provably fails the specified diagnostic; sharper Gaussian disk subtraction remains a conditional next step, not a numerical improvement. [Independent review](RETAINED-ANNULUS-OCCUPATION-REVIEW.md).

The subsequent [positive two-scale Gaussian contrast](TWO-SCALE-ANNULUS-CONTRAST.md), independently checked with exact rational exponential enclosures, removes the crude far-neighbor cap from the scalar occupation gate: the contrast is nonpositive for all outer neighbors. For the fixed normalized annulus and Gaussian interval in the proof it guarantees five retained neighbors outside a defect-controlled exceptional fraction and a positive angular tensor minimum. The explicit close-label penalty remains far too large for a finite energy gain. [Independent mathematical review](TWO-SCALE-ANNULUS-CONTRAST-REVIEW.md).

## Reading the limits

For $\ell=\sqrt\pi r_s$ and density-one coordinates let $D$ be the classical energy excess per particle over the triangular array. In a compatible box the ground state has $\mathbb E D\le9/\sqrt{r_s}$. The expected deficit of the weakest of six jointly oriented sample peaks in a tagged square of half-width $R$ is at most $C R^2\mathbb E D$. Thus $R=o(r_s^{1/4})$ can grow. The whole-box statement requires bounded shape and $N\mathbb E D\to0$, for example compatible ground states with $N=o(\sqrt{r_s})$. For growing squares use the extra $C/\sqrt N$ error in the window condition. The result permits a different orientation for each sample. A smooth displacement construction shows that excess on the scale of the first correction can coexist with vanishing whole-cell peaks in much larger boxes. Fixed-density thermodynamic ground-state crystallization remains open here.

The force argument estimates how a local move along the gradient lowers the potential, then uses integration by parts to constrain kinetic energy. For shortest density-one period $>3a$ and $r_s\ge625$ it gives $\ell E_0/N-w_A\ge0.09/\sqrt{r_s}$. If the shortest scaled period and $r_s$ both diverge, the liminf of $r_s^{3/2}(E_0/N-w_A/\ell)$ is at least $\sqrt{\sum_{p\in A\setminus\{0\}}|p|^{-3}}/(4\pi^{3/4})>0.313$. There is no finite onset asserted for this sharper coefficient.

The finite wins use a separate proof with its own unit convention. Of 55 improvements, 35 use a previous certified endpoint, 17 join two new anchors, and three join a free-shell energy to a new anchor. All 11 witnesses were checked at every radius and momentum. Arithmetic rounding lowers each reported energy. The resulting endpoints are **lower** bounds in the research registry. They provide no new variational submission or accepted leaderboard result.

## Reproduce

From this folder, point `MATH` at the cited OpenAI tree (commit `a2bbc6fd79ca59f967fa6599169d1e688ca75185`). Use Python 3.12 with NumPy and mpmath. Omitting both path arguments to the classical script skips just the pinned-source hash check. The finite script requires the build environment described [here](finite/README.md#reproduction).

```sh
sha256sum -c SHA256SUMS
python3 -B classical_checks.py ../.. "$MATH"
python3 -B quantum_check.py
python3 -B order_checks.py
sh finite/replay.sh
python3 -B finite/finite_audit.py
```

[The peak diagnostic](order-checks.txt) enumerates the relevant one-dimensional factors for six deformed sample sizes. It illustrates the obstruction and does not enter the proof. [Control and independent replay details](finite/FINITE_REVIEW.md#replay-and-decision) record the old square-root control and fresh interval runs. [Search traces](finite/search/README.md) retain unsuccessful optimizer steps.

## Negative control on the same 73 cells

[Force comparison](force_comparison.csv) · `python3 -B force_comparison.py`. The new force argument **alone**, even retaining Pauli information, improves zero incumbents. Its closest gap is at least 447.044 microhartree per electron on square 57 at $r_s=75$. The file brackets the computed lower-bound expression, never the true ground energy from above.

In the notation of FORCE, set $A_0=11/50$, $H_0=36\kappa$. Before minimizing in (F1) we have $A_0\le43\mathcal D+2\sqrt{\mathcal D K/H_0}$. For fixed $K$ the least permitted $\mathcal D$ is
$u(K)=[A_0/(\sqrt{K/H_0+43A_0}+\sqrt{K/H_0})]^2$.
Implicit differentiation gives $-u'(K)\le u(K)/K\le A_0/(43K)$. On all rows the free-shell minimum $K_*=2\pi K_F$ satisfies $K_*/(2\ell)> A_0/43$, so $u(K)+K/(2\ell)$ increases on the allowed half-line. Use $K_*$ once in this joint expression. The script checks the period guard and both sides of the comparison with the earlier [triangular bracket](../certified-Wigner-corrected-scalar-calibration/CROSSCOMPARE.json). This diagnostic was added by the coordinator and is separate from the independent signed-certificate audit.
