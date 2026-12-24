# Pinned Stein controls for the polarized grid

[stein.py](stein.py) adds one mode-0 score evaluation per saved configuration, in chunks of 128. It uses the existing CPU kernels. From the research root, after the build, initial, start and frozen stages, the following example calibrates the gas and scores one disjoint 128 twist.

~~~bash
source grid/env.sh
nice -n 18 python3 - <<'PY'
from stein import train, score
p = train(["gridG64r30A10", "gridG64r30A11"])
r = score(["gridFrozen10"], p)
print(p["beta"], r["rawE"], r["correction"], r["E"])
print(r["EBlockSE"], r["ELagSE"], r["warnings"])
PY
~~~

For the crystal, train on gridC64r30A10 and gridC64r30A11. Use the same frozen family coefficients across sizes, twists and densities. Pass four scored summaries in gas 10, gas 11, crystal 10, crystal 11 order to [uncertainty.contrast](uncertainty.py).

## Why the controls integrate to zero

Let $X$ be the original pinned coordinates in units of $r_s$ bohr, $g=\nabla\log|\psi(X)|$ the **full** pinned score, and $K=5\times10^5/(Nr_s^2)$ in µHa/e. For a periodic vector field $F$, integration of $\nabla\cdot(\psi^2 F)$ gives zero mean for $C=K(\nabla\cdot F+2g\cdot F)$. The real twist signs cancel in $\psi^2$. Smooth $F$ leaves at most a simple score pole at a generic determinant zero.

For each unordered pair use $F_i=d f,\ F_j=-d f$ with image displacement $d=x_i-x_j$, $y=|d|^2/R^2$, $u=\max(0,1-y)$ and $f=u^3$. The contribution divided by $K$ is
$$
[4+2d\cdot(g_i-g_j)]u^3-12yu^2 .
$$
All three radii 1.5, 2.2 and 3.3 fit inside the fractional wrapping boundary. The last field is the gradient of $\sum_q(|\rho_q|^2-N)/N$, where $\rho_q=\sum_i e^{iqx_i}$ and $q$ runs over one from each opposite pair in the triangular first star. Each mode contributes
$$
-\frac{2}{N}\left[|q|^2(|\rho_q|^2-N)+2\sum_i (q\cdot g_i)\operatorname{Im}(e^{iqx_i}\rho_q^*)\right]
$$
in units of $K$. The reader verifies the score norm at every draw using $K|g|^2=E_{\rm pin}-(E-T)-B_{\rm pin}$, with pinned kinetic balance $B_{\rm pin}$.

## Fit and evaluation

The gas uses unit weights and the crystal signed translation weights $w$. In both cases the pinned control mean is unweighted. Report rawE $=\sum we/\sum w$, correction $=\beta^\mathsf{T}\bar C$ and E $=\mathrm{rawE}-\mathrm{correction}$. Weighting $C$ by the translation ratio generally changes its mean. This adjustment preserves the population target and leaves ordinary finite-sample ratio bias.

For each 64 A pilot twist compute the covariance of 64-save block means of $z=w(e-\mathrm{rawE})/\bar w$ and $C$, staying within chains. Average the two covariance matrices equally and solve $(S_{CC}+0.02\,\mathrm{diag}(S_{CC}))\beta=S_{Cz}$. The pilot ratios of block standard deviations are in-sample. Only held-out tests show whether the precision transfers. The reader checks for repeated seeds, bank names and coordinate paths against calibration.

The [chain analysis](uncertainty.md) applies separately to the joint vector of adjusted energy, raw energy, correction and four controls. Each chain deletion recomputes both the signed ratio and the pinned mean. Their covariance is retained in chainCovariance, ordered by fields. Lag, block, time and start diagnostics use the adjusted influence $z-\beta^\mathsf{T}(C-\bar C)$. Kinetic checks remain raw. Inspect control means, warnings and tails even when the adjusted error falls. A control shift cannot establish a lower variational state or rescue a trapped chain.
