---
title: Charge and spin structure factors: normalization, free values, gradients and what grows with N
origin: standard
source: smith-2024, drummond-2009
models: HEG2D, HEG3D
status: checked
checked_how: free values and covariances against exact determinantal sampling of 5+5 free fermions (3e5 samples), gradient identity by finite differences, quadrupole by direct bond sums; tested numerically by Claude, 2026-12-23; normalization compared with Smith 2024 Eq. 7
code: spin-response-tools
experiments: F-011, F-012, F-022, F-024, E-013, F-018, V-010
added: 2026-12-23, Claude
---

$$
S_c(q)=\frac1N\langle|\rho_c(q)|^2\rangle,\qquad S_s(q)=\frac1N\langle|\rho_s(q)|^2\rangle,\qquad S^{free}(q)=1-\frac{|\mathcal K\cap(\mathcal K+q)|}{|\mathcal K|}
$$

$$
|\nabla S_s(q)|^2=2q^2\left[S_s(q)-\frac{\mathrm{Re}\{\rho_s^{*2}(q)\,\rho_c(2q)\}}{N^2}\right]\quad\text{per configuration}
$$

Free covariance of two spin powers, the same occupied set $\mathcal K$ for both spins, inversion symmetric:

$$
C_{pq}=\delta_{pq}S^{free}(p)^2-\frac2{N^2}\sum_{\eta=\pm1}\sum_kn_kn_{k+p+\eta q}(1-n_{k+p})(1-n_{k+\eta q})
$$

**Symbols:** $\rho_c=\sum_je^{iqx_j}$, $\rho_s=\sum_j\sigma_je^{iqx_j}$, $q\ne0$. $\mathcal K$ is the set of occupied momenta of one spin, $n_k$ its indicator, $N$ counts both spins. Keep one of each $\pm q$.

The infinite gas limit of the free value is in [ideal-shell-structure-factor](ideal-shell-structure-factor.md).

**What size scaling tells you**

| Quantity | No order | Long-range order |
|---|---|---|
| $S(G)$ at an ordering vector | stays of order 1 | grows like N |
| $S(G)/N$ | falls like 1/N | tends to a constant |
| global bond order $\langle\Psi_6^2\rangle$ | falls like 1/N | tends to a constant |

A pinned crystal has $S_c(G)/N>0$ by construction. So does a spin state with an imposed winding: our 128-electron singlets have $S_s(q_{min})/N\approx0.175$ because the texture is built in. Only a state that was free to choose counts as evidence.

**Holds when:** comparing sizes, compare at the same physical $q$ or at the same Bragg vector. The smallest $q$ changes with $N$. Fully polarized states have $S_s=S_c$ at $q\ne0$. A total spin singlet has $S_s(0)=0$, a good check. Smith and others use the same $S$, defined through the pair correlation function.

**Spin quadrupole.** With $w(r)=\frac{r^2}{1.8^2}\left[\frac{(1-r^2/R^2)_+}{0.75}\right]^3$, $R=3.6$, cell area $\Omega$:

$$
\frac1N\sum_{i<j}\sigma_i\sigma_jw(r_{ij})e^{2i(\theta_{ij}+\pi/6)}=-\frac{2\pi}\Omega\sum_{G>0}\frac{48R^4J_6(RG)}{1.8^2\,0.75^3(RG)^4}\,e^{2i(\varphi_G+\pi/6)}\,[S_s(G)-1]
$$

The free value on the 64-electron half-twisted triangle is not zero ($-0.0174-0.0199i$, reproduced). A nonzero mean is therefore no sign of nematic order.

**In the code:** [spectra/spin.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/spin.py#L11-L18), free covariance [lowq/exchange_cov.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/exchange_cov.py#L19-L32), many densities pooled [lowq/pool.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/pool.py#L4-L30).
