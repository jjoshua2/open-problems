# Does a shorter local scale give anything beyond a larger step?

The [original fit](wide.md) uses harmonics of neighbors out to two ideal spacings. The second factor, Inner, repeats the basis with a cutoff at 1.44 spacings. A positive gain here is **Wide minus the new energy**. The angular coefficients differ between fluid and crystal and stay fixed across twists, sizes and densities. All energies are µHa per electron. These are exploratory paired tests on earlier trajectories. They use no observations from a long direct simulation of Inner.

[Design](inner.md) · [New fit](innerfit.py) · [Fluid coefficients](data/innerG.json) · [Crystal coefficients](data/innerC.json) · [Independent transfer design](inner-transfer.md)

## Fit and scalar control

At 128/31 use 768 configurations per phase on Wide panel 2 for the kinetic metric. Panels 0 and 1 supply two independent forces, 98,304 observations per force per phase. The smallest normalized eigenvalue is about .00002 in both phases, compared with .03 damping. Keep the damping. The predicted uncapped standard deviations are .068 and .042, so the full estimated directions are inside the .08 bound. The cap .45 limits the change to the log amplitude. The quadratic predictions from the two independent force estimates were **1.106 for the fluid and .594 for the crystal**. These use training data and ignore residual energy curvature.

For an independent control take an additional $\delta A$, where A is the existing bounded Wide log increment. With $g_i=\operatorname{Cov}_i(A,E_{\rm Wide})$, $\bar g=(g_0+g_1)/2$ and $P=K\langle|\nabla A|^2\rangle$, the quadratic change is $2\bar g\delta+P\delta^2$. Multiply $-\bar g/P$ by $\max(0,g_0 g_1/\bar g^2)$ and limit the magnitude to .5. Use zero for vanishing mean force. The resulting multipliers of A are 1.20789 and 1.06530. The predicted gains are .190 and .016. These are alternative trials. Adding their two predicted gains to the Inner improvement would double count correlations.

## A check with two different parent distributions

Let the older Refit or Flex state be $\psi_0$, Wide be $\psi_A=e^A\psi_0$ and Inner be $e^B\psi_A$. Subscripts on brackets indicate the reference law including any signed shifts and guide correction. With $K=500000/(Nr_s^2)$,

$$
 E_{AB}=\frac{\langle e^{2B}(E_A+K|\nabla B|^2)\rangle_A}{\langle e^{2B}\rangle_A}
       =\frac{\langle e^{2(A+B)}(E_0+K|\nabla A+\nabla B|^2)\rangle_0}{\langle e^{2(A+B)}\rangle_0}.
$$

In the first estimate $E_A$ is the local energy of Wide, including its Laplacian. Substituting $E_0+K|\nabla A|^2$ for $E_A$ inside that expectation drops the cross term. Periodic integration by parts proves the equality [for these translation-invariant multipliers](angular.md). The [Wide paths](innerscore.py) change the coordinates and cell by $1/s$ and rescale derivatives. The [original paths](innergrid.py) independently change the squared length in the kernel by $s^2$, add both gradients before squaring, and reproduce the original Wide estimates first. These choices test estimator consistency with the same frozen coefficients. Fit uncertainty is outside these conditional errors.


## Held-out results

[Wide paths, all job groups](data/innerPool.json) · [Refit at 64](data/innerGrid64.json). Each ± is one chain deletion error. Independent jobs are combined with fixed equal weights. The last column is a separately calculated maximum block error on the gap. A row using 31 draws includes only panels 3–5, since 0–2 trained the new factor. All panels at 32 are transfer tests. Absolute comparisons on Wide paths use the same subset for both phases.

| Base and set | Fluid | Crystal | G − C | Gap block |
|---|---:|---:|---:|---:|
|Wide 128/31 repeat|−30964.118 ± .112|−30961.424 ± .106|−2.693 ± .154|.170|
|Wide 128/32 first|−30065.957 ± .138|−30064.985 ± .117|−.972 ± .181|.170|
|Wide 128/32 repeat|−30066.068 ± .146|−30064.961 ± .128|−1.108 ± .194|.186|
|Wide 128/32 combined|−30066.013 ± .100|−30064.973 ± .087|**−1.040 ± .133**|.126|
|Refit 64/32 both R sets|−30077.963 ± .120|−30078.182 ± .119|**+.219 ± .169**|.200|

| Reference | Inner gain G | Scalar gain G | Inner gain C | Scalar gain C | Paired shift toward G |
|---|---:|---:|---:|---:|---:|
|Wide 128/31 repeat|1.095 ± .019|.186 ± .012|.597 ± .011|.023 ± .003|.498 ± .022|
|Wide 128/32 first|1.125 ± .017|.252 ± .010|.584 ± .010|.030 ± .003|.541 ± .020|
|Wide 128/32 repeat|1.161 ± .015|.272 ± .011|.587 ± .009|.032 ± .002|.573 ± .018|
|Wide 128/32 combined|1.143 ± .011|.262 ± .007|.586 ± .007|.031 ± .002|.557 ± .013|
|Refit 64/32 paths, gains over Wide|1.126 ± .017|.196 ± .011|.565 ± .009|.013 ± .002|.561 ± .019|

The 31 result agrees well with the quadratic gain prediction. The measured 32 shift toward G is also similar at the two sizes. The single rescaling control explains only part of that shift. This experiment compares a new radial scale to one additional scalar parameter. It cannot isolate the value of changing the scale from the value of a fresh 597-parameter step. A second fit at the original scale with identical training would be the strongest control.

On Wide at 128/32, the two twist estimates are −1.189 ± .192 and −.891 ± .183. The underlying direct HMC, gradient guide and MALA estimates are −1.149 ± .258, −.966 ± .215 and −1.004 ± .214. The guided law alone supports the direction without relying on the sparse MALA tail. At 128/31 twists give −3.085 ± .237 and −2.301 ± .198. The corresponding sampler results are −2.512 ± .284, −2.736 ± .275 and −2.832 ± .241.

At 64/32 the two twists give +.369 ± .234 and +.069 ± .244. The R repeats give +.007 ± .252 and +.431 ± .225. The remaining margin is unresolved. The two angular ranges together save 7.315 ± .064 and 4.291 ± .040 over Refit. The **positive cross term** contributes 1.176 ± .001 and .461 ± .001. Omitting it would roughly double the inferred incremental fluid gain.

## Checks and limitations

* Across the tested Wide paths the minimum signed ESS fraction is .592, minimum sign .989 to three decimals, maximum relative weight 72.7. The largest block errors for the 31 gains are .019 and .011, and .012 and .008 for the 32 combined gains. At 64 on R they are .016 and .010. R has minimum signed ESS .519, minimum sign .960, and maximum relative weight 43.5 at 64.
* The 31 group retains six flagged jobs, including a crystal energy time contrast in C310, a fluid energy start contrast in G511 and several splits of the smaller contrasts. Six jobs at 32 have flags, including G111 gain start, C111 gain time, G511 energy start and C511 step effects. At 64, G R011 flags starts in every absolute energy. Read the full lists in the corresponding JSON. No flagged job was discarded.
* A common parent law and a finite bound on the additional log change help reweighting. They cannot rule out missing regions or biases of the underlying chains. [Raw and guided kinetic checks](fresh-diagnostics.md) refer to Wide. These estimates of Inner do not directly check its kinetic balance.

## Direct sampling handoff

[Combined evaluator](innerdirect.py) · [Path and signed finite-difference controls](data/innerSmokeAll.json) · [Commands](replay.md#next-independent-run). This new sampler evaluates the derivative of each capped field, and adds both gradients and both log traces to the state **before** applying the kinetic operator. It targets the true combined log amplitude with the original Refit gradient as a cheaper proposal. The optional guide also uses the Refit gradient. The crystal follows the corresponding conditional signed projection. The paired Wide estimate uses its own ordinary local energy and the inverse second-step squared ratio.

Eight smoke jobs passed with 12 chains, burn 24 and 32 retained observations, one direct HMC at twist 10 and one guided HMC at 11 per size and phase. These deliberately short tests are for implementation only. No energy is reported from them. The worst probe errors were .00315 µHa/e in kinetic energy over two finite-difference increments, 2.45 × 10⁻⁸ in scaled gradient, 1.11 × 10⁻¹⁵ between the two length implementations, 1.02 × 10⁻¹³ in proposal reversal and 2.08 × 10⁻¹⁴ in the projected local check. The minimum per-chain acceptance for a single move was .0625. Check long-run acceptance, start, time, kinetic identity, motion and sign before pooling. Full path production is a proposed next test.

One ad hoc command using Python's -c mode imported the older root bridge.py and stopped on a missing gas.so before sampling. The script entry points in the replay set the intended import order. With that import order, the first 128 R grid job completed and its checked card was reused on resume.

## Independent R paths at 128/32

[Full second-law results](data/innerGrid128.json). The R paths originate from Refit at 32. They share the trial parameters but have independent coordinate and shift streams from the fresh Wide paths. Each two-repeat estimate uses 786,432 draws. R minus Wide below compares estimates of the **same** combined trial. The errors condition on the trained coefficients.

| Quantity | R | Wide | R minus Wide |
|---|---:|---:|---:|
|Fluid|−30066.027 ± 0.081|−30066.013 ± 0.100|−0.014 ± 0.129|
|Crystal|−30064.914 ± 0.102|−30064.973 ± 0.087|0.059 ± 0.134|
|Gap|−1.113 ± 0.130|−1.040 ± 0.133|−0.073 ± 0.186|
|Fluid saving|1.121 ± 0.013|1.143 ± 0.011|−0.021 ± 0.017|
|Crystal saving|0.581 ± 0.009|0.586 ± 0.007|−0.004 ± 0.011|
|Shift toward fluid|0.540 ± 0.016|0.557 ± 0.013|−0.017 ± 0.021|

The R gaps are −1.192 ± 0.177 and −1.034 ± 0.191 by twist, and −1.073 ± 0.207 and −1.153 ± 0.158 by repeat. Largest block error on the pooled gap 0.144. The two kinetic cross contributions are 1.160 ± 0.001 and 0.460 ± 0.001. The gains against the original Refit states are 7.427 ± 0.048 and 4.445 ± 0.043. Minimum ESS fraction 0.556, minimum sign 0.991, largest relative weight 37.78.

Three R jobs have warnings. G R010 flags the Refit start, G R011 the gain start, and C R010 the time contrast in all four absolute energies (+1.155 ± .364 in Inner). The second R set has no flags. The two estimates of the gap agree within one combined error. At fixed 32 the difference between the two R gaps, 64 minus 128, is 1.332 ± .213. A size extrapolation from two inequivalent cells would be highly model dependent. Replicating the paired gains does not settle thermodynamic order.
