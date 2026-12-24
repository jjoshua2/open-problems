---
title: Woodbury reduction of the projected determinant drift
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex Q-06, 2026-12-23, direct versus reduced signs, log magnitudes and gradients on three 112-row batches in day/data/planeChecks.json
code: projected-slater-kernel
experiments: Q-06
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

$$
\det M(t)=\det M_0\det T(t),\qquad T(t)=I_m-\delta C_B,
$$
$$
d\log|D|=\mathrm{tr}\!\left[(W_A+C_A K W_B)dA+
(HW_B S-KW_B)dB\right].
$$

**Derivation and symbols**

Use the balanced [collinear pencil](collinear-singlet-pencil.md) with \(N=2m\), dimensionless real orbital tables \(A,B\) of size \(N\times m\), down-row selector \(P_d\), identity \(I_j\) of size \(j\), angle variable \(t\in[0,1]\) and integrated determinant \(D\). Set \(S=P_d-I_N/2\), \(\delta=t-1/2\), \(M_0=[A,SB]\), \(W=M_0^{-1}\) and \(C=WB\). Subscripts \(A,B\) on \(W,C\) select their first and last \(m\) rows respectively. Then \(M(t)=M_0-\delta B[0,I_m]\). The matrix determinant lemma gives the first equation. With \(R=T^{-1}\), Woodbury gives inverse row blocks \(W_A+\delta C_A R W_B\) and \(R W_B\).

For quadrature nodes \(t_l\) and weights \(w_l\) on the unit interval, define the signed average of any matrix function \(F\) by
$$
\langle F\rangle=
\frac{\sum_l w_l\det T(t_l) F(t_l)}{\sum_l w_l\det T(t_l)},\qquad
H=\langle R\rangle,\quad K=\langle\delta R\rangle.
$$
Take the signed average of \(\mathrm{tr}(M^{-1}dM)\) for orbital differentials \(dA,dB\) at fixed nodes. The \(B\) block differentiates as \((S-\delta I_N)dB\), which gives the minus sign in the drift. Apply the backflow Jacobian and add the envelope gradient to obtain the full coordinate score per unit of \(r_s\) bohr.

**Validity and checks**

The [implementation](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/reduce.h#L3-L62) needs a nonsingular midpoint and reduced matrices, and nonzero \(D\). It falls back to the [direct path](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/compile2.py#L22-L31) on inversion failure, a minimum absolute LU pivot below \(10^{-9}\) of the largest, or signed mass magnitude at most \(10^{-6}\) of absolute mass. Full Laplacians still use direct quadrature.

The [paired check](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/test_plane.py#L6-L43) includes recolorings, perturbed and translated coordinates. At 64 twist 10 and 128 twists 10 and 11, [saved batches](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/planeChecks.json) agree on every sign, with maximum log-magnitude error below \(1.2\times10^{-12}\) and componentwise score discrepancy divided by one plus the absolute direct component below \(3.2\times10^{-11}\). These are sample checks, with no uniform guarantee near a zero.

**Other problems**

Our inference is that BCC54 can use the same dimension-independent algebra after testing its conditioning. For Hubbard, the determinant reduction applies to site tables and can provide orbital parameter derivatives. Discrete hopping ratios need their own update and sign checks.
