---
title: Three-site amplitude factors on a lattice: direction, count and axis difference
origin: ours
source: kwon-1998, holzmann-2003
models: Hubbard
status: derived
checked_how: all terms and their change under a hop compared with literal recounts, and the split and the pair identity tested on complete bases of 10 and 16 sites, by Claude, 2026-12-23
code: threebody-lattice-tools
experiments: N-10
carries_to: tJ, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

$$
\log|\psi|\to\log|\psi|+\sum_{B,A,A'}\lambda^c_{BAA'}\sum_i B_i\,V^c_i[A]\cdot V^c_i[A'],\qquad V^c_i[A]=\sum_{v}c(v)\,A_{i+v}
$$

$$
\text{direction: }c(v)=v,\qquad \text{count: }c(v)=1,\qquad \text{axis difference: }c(\pm\hat x)=1,\ c(\pm\hat y)=-1
$$

**Symbols:** $A,A',B$ are the charge $q=n-1$, the spin $s=n_\uparrow-n_\downarrow$ or $p=q^2$ (1 on an empty or doubly occupied site). Allowed contents are those even under a spin flip: $B=q$ or $p$ with $qq,ss,pp,qp$, and $B=s$ with $sq,sp$. That is 10 numbers per channel. The longer-range version uses rings $|v|^2=2,4$, or $c(v)=v\,e^{-v^2/8}$ and $e^{-v^2/8}$ for $1<|v|^2\le16$. There the spin is multiplied by $(-1)^{x+y}$, otherwise its sum cancels.

**The three channels are complete** for nearest neighbours: together they span every product of a centre and two of its four neighbours, up to pair terms, that the square symmetry allows.

**The centre must carry a weight.** For $B=1$ the sum is $\sum_{jl}A_jA'_l\sum_ic(j-i)\cdot c(l-i)$, a plain pair term. The part with $j=l$ is a pair term for every $B$. So refit all pair factors together with the new ones, or the gain is counted twice.

**Direct copy of the electron gas:** direction, $B=A=A'=q$. It is worth nothing here, see [the log](../../log/2026-12-23-N-10-CLAUDE.md).

**One hop** changes $V$ only on sites within range of its two ends, so the cost doesn't grow with the cell. No determinant is needed: store every term of the kinetic local energy once and multiply it by $e^{\Delta}$.

**Holds when:** it is an ansatz, so any coefficients give an upper bound. The fitted coefficients are for U = 8 on 6x48 with backflow. They worked unchanged at 1/12 and 1/8 holes.

**In the code:** nearest neighbours [big.cpp](https://github.com/jjoshua2/open-problems/blob/625dc0712bb218089d3b79e7a511112901e32214/research/threebody-lattice/big.cpp), longer ranges [ext.h](https://github.com/jjoshua2/open-problems/blob/625dc0712bb218089d3b79e7a511112901e32214/research/threebody-lattice/ext.h) and [ext.py](https://github.com/jjoshua2/open-problems/blob/625dc0712bb218089d3b79e7a511112901e32214/research/threebody-lattice/ext.py), coefficients [results/lam1_n132.npy](https://github.com/jjoshua2/open-problems/blob/625dc0712bb218089d3b79e7a511112901e32214/research/threebody-lattice/results/lam1_n132.npy).

**Other problems** (our inference, not tested): for t-J drop the doublons, so $p=-q$ and fewer contents remain. For J1-J2 only spins remain, and a product of three spins is odd under a flip, so the first allowed term has a fourth site.
