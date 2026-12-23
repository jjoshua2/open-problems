---
title: Determinant of one flow step from local blocks and one positive random probe
origin: ours
source: finkenrath-2013, hasenbusch-2018
models: HEG2D
status: derived
checked_how: determinant identity to 1e-14 on random translation-invariant matrices with 5 and 9 particles; mean and variance formulas matched with 400000 probes, by Claude, 2026-12-23
code: flow-volume-estimator, particle-mesh-flow
experiments: E-166
added: 2026-12-23, Claude
---

$$
\det A=\det T\ \frac{\prod_i\det D_i}{\det S},\qquad D_i=\frac N{N-1}(A-Q)_{ii},\quad S=U^TDU
$$

$$
T=L^{-1}(A-Q)L^{-T}+WW^T,\qquad D=LL^T,\quad W=L^TU\,\mathrm{chol}(S)^{-T},\quad \mathrm{tr}\,T=2N
$$

$$
\det T=\mathbb E\left[e^{(|z|^2-|C^{-1}z|^2)/2}\right],\quad C=Te^{I-T},\qquad
\log\frac{\mathbb E R^2}{(\mathbb E R)^2}=-\frac12\sum_j\log\left[1-(1-c_j^2)^2\right]
$$

$$
\mathrm{tr}(A^{-1}Y)=\mathbb E\left[\mathrm{tr}(D^{-1}Y)+w^T(A^{-1}-D^{-1})Yw\right],\quad w=P\xi
$$

**Symbols:** $A=I+H/8$ is the symmetric positive Jacobian of one step in $2N$ dimensions. $U$ holds the two uniform translations, $AU=U$, $Q=UU^T$, $P=I-Q$. $z,\xi$ are independent standard Gaussians. $c_j=t_je^{1-t_j}\le1$ for the eigenvalues $t_j$ of $T$, so the estimate $R$ is always between 0 and 1. $Y$ is the change of $A$ along the carried gradient.

**Why it helps:** the determinant becomes local $2\times2$ blocks plus matrix-vector products. The noise starts at fourth order in $T-I$. A plain Gaussian probe with $C=A$ has infinite variance once an eigenvalue reaches $\sqrt2$.

**Holds when:** $A$ is symmetric, positive and leaves translations alone. That is true for a displacement that is the gradient of a pair potential. For $d$ dimensions replace 2 by $d$. All statements are for exact arithmetic and exact solves.

**Tested on:** saved configurations of three cells with 37 to 50 electrons (E-166): about 0.1 % typical noise for the eight-step product, up to 11 % for clouds split in two. **No run has used it to replace the dense determinant** and no speed gain has been measured.

**In the code:** [wave_block.py prepare](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_block.py#L13-L23), [wave_block.py block_step](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_block.py#L25-L52), dense check [wave_block.py dense](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_block.py#L54-L75).
