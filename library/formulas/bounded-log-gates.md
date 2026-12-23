---
title: Bounded and slowly growing gates for log amplitude corrections
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: series order of each gate tested numerically by Claude, 2026-12-23; first and second derivatives were checked by finite differences in the source (stiffness/data/gates.json)
code: three-body-patch, spin-direction-patch, moved-node-evaluators
experiments: E-121, V-101, V-084, F-117, V-016, F-141
added: 2026-12-23, Claude
---

$$
\text{tanh: }\tanh v,\qquad C_A(v)=\frac{v}{[1+(v/A)^6]^{1/6}},\qquad \ell_n(v)=\mathrm{asinh}(v)+\sum_{j=1}^n c_j u^{2j+1}
$$

$$
u=\frac{v}{\sqrt{1+v^2}},\qquad c_j=\frac1{4^j}\binom{2j}{j}-\frac1{2j+1}\quad\left(c_1=\tfrac16,\ c_2=\tfrac7{40},\ c_3=\tfrac{19}{112}\right)
$$

With $h=(1+v^2)^{-1/2}$ and $b_n=(2n+1)c_n$ (and $b_0=0$), the curvature is

$$
\ell_n''=-u^{2n+1}h^2\left[1+(2n+3)b_nh^2\right]
$$

**Symbols:** $v$ is the centered raw correction, $A$ the cap (1.5 in 2D, 6 in the 3D 14-electron states). For a scale $s$ use $s\,\ell_n(v/s)$.

**Holds when:** you want to add a positive factor and keep nodes and cusp. $\tanh$ bounds the factor and departs from $v$ at third order. $C_A$ bounds it and departs at seventh order. $\ell_n$ is unbounded but grows like a logarithm, departs at order $2n+3$ and has slope at most 1. For the Laplacian use $\nabla^2\ell=\ell'\nabla^2v+\ell''|\nabla v|^2$.

**Watch out for:** every gate here acts on a sum over the whole cell. It couples distant regions, so scale and offset must be reset when $N$ changes. A gate per electron lost energy (F-117). A bounded gate changes any probability by at most $e^{4}$ for one $\tanh$, which limits new clumping but does not cure a parent that already clumps (F-141).

**In the code:** $C_A$ [unified/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/state.py#L35-L35), $\ell_n$ and its derivatives [stiffness/gates.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/gates.py#L6-L14), $\ell_3$ [stiffness/spin_patch.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/spin_patch.py#L52-L54).
