# How much of the translation gain follows the center of mass?

This is a post hoc check on polarized triangular crystals in the X-heg-cross-motion study. It fits no parameters. From the research root, run

~~~bash
nice -n 18 python3 motion/gainlaw.py
~~~

The script uses only the Python standard library and small JSON files. It requires [the full transfer panel](data/translationTransfer.json) from [projection_transfer.py](projection_transfer.py) with `--panel`, the day summaries and their fit files. It checks model hashes, exponents, job names, twist and seed separation. Output [gainlaw.json](data/gainlaw.json) is created exclusively. Supply `--out` with another path to replay.

## Ideal Gaussian calculation

Define the gain $G=E_{\rm pin}-E_{P=0}$ in µHa/e. For $N$ electrons in $d$ dimensions use $x_i=R_i/r_s$ and the site Gaussian $\exp(-a|y_i-b_j|^2/2)$, where $b_j$ is site $j$, $y_i$ is the backflow coordinate and $a$ is the actual fitted precision [`p[0]`](../release/kernel.cpp#L110-L123). Assume unwrapped coordinates, a translation-invariant envelope, and backflow with translation-invariant displacements summing to zero. For any permutation of the sites, subtracting means from both sets splits the sum of squared distances into a relative part and $N|C|^2$ with $C=\bar x-\bar b$. The same center-of-mass (COM) Gaussian $f(C)=\exp(-Na|C|^2/2)$ factors out of every determinant term.

Projecting onto constant COM motion removes this kinetic energy and leaves the internal state unchanged in the separable limit. Since $|f|^2$ has variance $1/(2Na)$ per axis,

$$
G_{\rm ideal}=
\frac{10^6}{2N^2r_s^2}
\frac{\int |\nabla_C f|^2}{\int |f|^2}
=\frac{10^6 d a}{4N r_s^2},\qquad
\Delta V_{\rm ideal}=0.
$$

One $N$ in the prefactor is the COM mass. The second converts to per-electron units. The normalized overlap at common shift $h$ is $\exp(-Na|h|^2/4)$. For an isolated peak integrated on the covering space with primitive cell volume $A$, the predicted projected norm fraction is

$$
Z_0=\frac{(\int f)^2}{A\int f^2}
=\frac{(4\pi/(Na))^{d/2}}{A}.
$$

Here $d=2$ and [the primitive area](../release/run.py#L55-L64) is $\pi$ in scaled coordinates, giving $Z_0=4/(Na)$. The code integrates the two one-dimensional moments numerically for every trial and checks both prefactors. For each job, **normOverIdeal** is the sample mean of the [ordinary signed weight](../day/sample2.py#L117-L133) or the mean [bounded signed weight](../grid/bounded.py#L13-L68) divided by $Z_0$. The ordinary proposal already incorporates the factor $1/Z_0$ in its weight. Norm ratios are descriptive because the summary files omit their chain errors.

The real trials have nearest images, twist signs, a quintic taper beyond 80% of the cutoff radius (half the box edge for 64, 9.4 scaled lengths for 128), and backflow. Different winding terms can couple COM and internal coordinates even when the envelope is translation invariant. The Gaussian calculation is a benchmark for a nearly separable crystal. Agreement of $G$ alone cannot verify separability.

## Reading the diagnostics

- **cells** compares each observation with the absolute prediction at its own $a$. The initial 128/31 Cross has a distinct training history and stays separate.
- **refitSizeResiduals** compares the two independently measured R0/R1 refits at fixed $r_s$. The residual is $G_{128}-cG_{64}$ with $c=1/2$ for inverse size and $c=a_{128}/(2a_{64})$ for the precision adjustment. These are related tests on the same data. The latter uses both fitted exponents. Check twists 10 and 11 separately alongside their equal average.
- **frozen31Equal** changes only the Hamiltonian for the two 31 refits. With $s=31/r_s$, transfer $G'=s^2\Delta K+s\Delta V$. For the chain jackknife and each common block length separately, recover $2\,\mathrm{Cov}(\Delta K,\Delta V)=\sigma_G^2-\sigma_K^2-\sigma_V^2$ from the paired errors. Thus $\sigma_{G'}^2=s^4\sigma_K^2+s^2\sigma_V^2+2s^3\mathrm{Cov}(\Delta K,\Delta V)$. All target radii reuse the same samples. The script checks the chain estimates against the stored transfers.

Triples give value, delete-chain SE and largest block SE, combining independent sizes at each matching block length. Pairs give value and chain SE. These errors condition on fitted states. The **c** and **b** estimates reuse the same pinned draws, so they cannot be pooled as independent data. See the [ordinary 64/30 R1 twist 11 failure](outlier.md). Every job and its signed ratio, weight ESS fraction and maximum relative weight are retained. Rare large weights can invalidate nominal errors. Two sizes and this narrow density range cannot establish an asymptotic law or a melting transition.
