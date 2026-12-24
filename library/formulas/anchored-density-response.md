---
title: Subtract the reference gradient when transporting a scalar amplitude in density
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex tested the integral identity and made reverse paired tests on fresh triangular chains at rs 30 and 33 during Q-06, 2026-12-23
code: triangular-charge-fields
experiments: Q-06
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Codex
---

Use scaled positions $X=x/r$ with density radius r in bohr. For N electrons set $a=r_0/r$ and $K_r=5\times10^5/(Nr^2)$ for µHa per electron. Let T and V be kinetic and potential local estimators per electron at reference $r_0$. Use the mean of endpoint kinetic terms in a signed translation integral. For a common translation-invariant log-amplitude increment u and a vector of further scalar features F, half the gradient of the [reweighted energy](reweighted-energy-identity.md) is

$$
b_r=\mathrm{Cov}_{r}(F,a^2T+aV+K_r|\nabla u|^2)
+K_r\langle\nabla F\cdot\nabla u\rangle_r.
$$

Here gradients act on X. Brackets use the normalized reference quadrature weights times $e^{2u}$ and covariance means the corresponding centered product. Differentiate the numerator and denominator with respect to the coefficients in $u+v^TF$ at $v=0$. This argument assumes unchanged nodes. The metric is $G_{ij}=K_r\langle\nabla F_i\cdot\nabla F_j\rangle_r$.

Q-06 used $v=-0.85[G+0.08\,\mathrm{diag}(G)]^{-1}(b_r-a^2 b_{r_0})$, up to a diagonal floor, with $b_{r_0}$ computed on the same samples at zero increment. The subtraction reduces correlated noise if the parent is stationary. It biases the step when a residual gradient remains. If u vanishes, the gradient difference reduces to $a(1-a)\mathrm{Cov}_{r_0}(F,V)$. These damping values are empirical.

At $r_0=32$ the [density update](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/rsfit.py#L54-L140) uses nine smooth radial pair coefficients and two density strengths, after scaling the cusp with r and smooth pair and density coefficients with $\sqrt{r/r_0}$. Training data are shared across target radii. [Reverse paired checks](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/rsfit.py#L142-L173) isolate the incremental saving from new coefficients. See the [charge mesh](crystal-density-mesh.md).

**Other problems**

Our inference for HEG3D is to keep the Coulomb scaling and change the periodic features and cusp slopes. The numerical damping and initialization require independent tests.
