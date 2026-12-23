---
title: The single R backflow term and its matched amplitude
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: field and coefficients read against the evaluator; periodicity, translation and exchange sign of the 74 and 114 electron states tested numerically by Claude, 2026-12-23; the source checked JAX against native kinetic energy
code: mixed-outer-layer
experiments: E-005, E-104, F-003, V-073, V-075, F-007, F-014, F-114
added: 2026-12-23, Claude
---

$$
y_i\to y_i+c_R\sum_{j\ne i}R_{ij},\qquad R=T\,e^{-T}\,\nabla t_6,\qquad T=2t_6(x_{ij})\approx x_{ij}^2
$$

$$
\text{3D form:}\quad y_i\to y_i+\sum_{j\ne i}\left(c_GG_{ij}+c_RR_{ij}+c_PP_{ij}\right)
$$

**Symbols:** coordinates in units of $r_s$; $c$ are dimensionless; $G,R,P$ as in [distinct-neighbor-field](distinct-neighbor-field.md). The displacement goes into the Slater coordinates only. The amplitude keeps its own fields at the original positions.

**Matched amplitude.** Moving the nodes shifts the best amplitude. With nodal step $t$, amplitude metric $M$ and mixed block $D$, add $\delta a=-M^{-1}Dt$ and use the effective nodal block $B-D^TM^{-1}D$. The amplitude shift alone gains nothing, it is there to match the displacement.

**Holds when:** 2D squares at 74 and 114 electrons, $r_s=30$, with $c_R$ about 0.04 to 0.05 (paired gain resolved at 114, not at 74), and the 3D 54-electron cube at $r_s=90$ with $(c_G,c_R,c_P)=(-0.1012,0.1313,0.0038)$. In 3D the first two terms cancel at $x\approx0.88$ and dropping $R$ costs the most. $P$ can be left out of the displacement (E-104). A sign-changing radial factor and a doubled step both lost (F-003).

**In the code:** [winding/rtrial.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/rtrial.py#L8-L18), weights [winding/data/rweights.json](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/data/rweights.json), 3D [competition/adcheck.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/adcheck.py), local fit with the matched step [competition/localfit.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/localfit.py).
