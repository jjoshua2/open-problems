---
title: Signed endpoint kinetic energy, Stein controls and pinned kinetic diagnostics
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Codex compared independent endpoint-gradient and native Laplacian energies at BCC54, tested directional step halving and reconstructed the pinned residual by components at 128 in Q-06, 2026-12-23
code: bcc-singlet-oracle
experiments: Q-06
carries_to: Hchain
carry_tried: no
added: 2026-12-23, Codex
---

### Signed translation average

Use the [translation projector](translation-projected-energy.md) for a real, smooth signed amplitude $\psi$. Positions $X$ are in units of $r_s$ bohr. All gradients run over all coordinates of $N$ electrons. Define $\psi_j=\psi(X+ju/2)$ for $j=-1,0,1$ with the same shift $u$ for every electron. Draw $u$ from density $\rho$ on a verified translation cell and sample $X$ with density proportional to $D=\sum_j\pi_j\psi_j^2$ using anchor probabilities $\pi_j$. With $g_\pm=\nabla\log|\psi_\pm|$, use

$$
w=\frac{\psi_-\psi_+}{\rho(u)D},\qquad
K=\frac{5\times 10^5}{Nr_s^2},\qquad
E=\frac{\mathbb E[w(V+K g_-\cdot g_+)]}{\mathbb E[w]} .
$$

$E$ and the translation-invariant potential $V$ are in µHa/e. Integrate $-\psi_-\Delta\psi_+$ by parts in $X$ to get $\nabla\psi_-\cdot\nabla\psi_+$. The product is periodic for matching real boundary signs. The projector must have nonzero norm. Keep both endpoint signs, including any fermion sign on folding the cell. Compare this kinetic term with the weighted mean of the two endpoint [Laplacian energies](local-energy-kinetic-estimators.md) on the same draws. The [2D implementation](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/sample2.py#L138-L180) saves their difference.

For any smooth periodic vector field $F(X,u)$, integrate the divergence of $\psi_-\psi_+ F$ at fixed $u$. The Stein control

$$
C_F=K[\nabla\cdot F+(g_-+g_+)\cdot F],\qquad \mathbb E[wC_F]=0
$$

uses the gradient of the signed product away from its zeros. The sampling mixture cancels in the weighted integral. For example, take the pair contribution $F_i=-F_j=d f(r)$ with minimum-image displacement $d=x_i-x_j$, $r=|d|$ and a smooth compact radial function $f$ supported inside the image boundary. In $p$ spatial dimensions this gives divergence $2p f+2r f'$. The [BCC controls](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L220-L245) also use gradients of reciprocal density powers.

Fit coefficients on disjoint chains by regressing $w(E_{\rm draw}-\hat E)$ on $wC_F$, where $E_{\rm draw}=V+K g_-\cdot g_+$ and $\hat E$ is the training ratio. Freeze them before subtracting the fitted control from test energies. Report the raw and adjusted ratios and the control mean together. In [Q-06](../code/bcc-singlet-oracle.md) the 3D control averaged $0.91\pm0.74$ µHa/e on the independent tests. The adjusted energy differed from the native estimate by $-0.097\pm0.351$ µHa/e.

### Pinned diagnostics

Under the original pinned density $\psi^2$, put $\ell=\log|\psi|$, $g=\nabla\ell$ and $q=g\cdot g$. For any additive component $f_j$ of $\ell$, apply the same divergence argument to $-\nabla f_j$. The **full** score $g$ enters every component.

$$
R_j=-K[\Delta f_j+2g\cdot\nabla f_j],\qquad
\mathbb E_{\psi^2}R_j=0,\qquad
\sum_j R_j=-K(\Delta\ell+2q)=T_L-T_G .
$$

$T_L$ and $T_G$ denote the pinned Laplacian and gradient kinetic estimates. Each component needs vanishing boundary flux, including at internal zeros. The [component test](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/diagnose.py#L54-L97) differences successive scalar blocks and puts the remaining score in the orbital term. A smooth pair component has at most a simple pole at a generic determinant node. The raw sum can have an infinite second moment there.

For a separate diagnostic use $F=-Hg$, $H=(1+q/(5N))^{-1}$ and $e=g/\sqrt q$. Applying the product rule gives

$$
R_H=-KH[\Delta\ell+2q-2(1-H)e^T(\nabla^2\ell)e],\qquad
\mathbb E_{\psi^2}R_H=0 .
$$

Set the final curvature term to zero at $q=0$. This suppresses the simple-node singularity. The [directional difference](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/sample2.py#L87-L101) estimates curvature from $g(X\pm h e)$ with $h=2\times10^{-5}$. Check sign crossings and halve the step on a subset. The pinned sampling law stays fixed, unlike the [kinetic guide](kinetic-guide-distribution.md).

In [one polarized 128/32 twist-11 pool](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/flux11.json#L2-L65), the pair component was $7.03\pm1.57$ µHa/e by chain means. [Reconstruction and full-score finite differences](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/flux_auditP11.json#L291-L305) test arithmetic. Equilibration requires separate checks with blocking, independent chains and changed proposals. These residuals give no additive correction to the projected energy.

**Other problems**
Our inference for a hydrogen chain is that the pinned divergence test carries over with a decaying boundary flux and the kinetic prefactor in the chosen coordinates. Fixed nuclei break continuous translation symmetry, so the translation projector needs a separate symmetry argument.
