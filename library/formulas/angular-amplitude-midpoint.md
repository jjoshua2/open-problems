---
title: Midpoint test for transferring angular amplitudes
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-31. Compared paired deletion estimates with the covariance reconstructed from all three differences on signed paths at 64 and 128, twists 10 and 11.
code: shared-angular-update
experiments: Q-06
experiment_log: X-heg-share33
carries_to: HEG3D
carry_tried: no
added: 2026-12-31, Codex
---

Consider a sum $f_N$ of local scalar features and an amplitude multiplying a fixed signed parent. Test a size law in scaled coordinates. For a fit $(b_M,c_M)$ on M electrons use $a_M=b_M^\top f_N - Nc_M/M$ at N. The slopes per local environment are held fixed and the centering offset is extensive. This transfer rule is a hypothesis. It requires identical feature conventions, including density, backgrounds and cutoffs. Center before applying the cap. A global shift inside a nonlinear cap can change the physical state.

Set $h(x)=0.45\tanh(x/0.45)$. Compare log increments $h(a_N),h(a_M),h((a_N+a_M)/2)$ on the **same N-electron parent**, with energies L, O and S in µHa per electron. For J equal to the endpoint mean minus the middle energy, two identities are

$$ L-S = J + (L-O)/2,\qquad
\operatorname{Var}(J)=\tfrac12[\operatorname{Var}(L-S)+\operatorname{Var}(O-S)]-\tfrac14\operatorname{Var}(L-O). $$

All differences must use the same joint data. The variance identity applies to matched jackknife pseudovalues or matched linear block influences. A positive J can coexist with a worse transported endpoint. The shared update beats Local if $J>(O-L)/2$. Do not optimize the mixing fraction on test paths.

For each of the three fields on a reference with log increment $u_0$, apply the [gradient cost](two-range-gradient-price.md) to $D=u-u_0$ and use signed weight $w e^{2D}$. Compute J also for just the three kinetic costs with their respective weights. Its difference from the full J measures the part from tilting reference local energies. This decomposition depends on the reference. If gradients were uncapped and weights were the same, the quadratic contribution would be $K\langle |\nabla(a_M-a_N)|^2\rangle/4$, $K=10^6/(2Nr_s^2)$. Different tilts and saturation invalidate that shortcut.

[Three fields](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share33.py#L41) · [joint differences](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share33.py#L71) · [independent variance check](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/midpoint.py#L19) · [results](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share.md). The algebra carries to other scalar multipliers. A 3D application would need the appropriate rotational invariants and separate support checks.
