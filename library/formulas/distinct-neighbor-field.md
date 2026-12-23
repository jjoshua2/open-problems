---
title: Three-electron field with repeated neighbors removed
origin: standard
source: kwon-1998, kwon-1993, holzmann-2003
models: HEG2D, HEG3D
status: checked
checked_how: compared with Kwon 1998 Eqs. 5 to 8 (cond-mat/9803092) and Holzmann 2003 Eq. 19; identity, explicit triple sum and one-electron update tested numerically by Claude, 2026-12-23; the 1993 paper itself was not opened
code: three-body-patch, mixed-outer-layer, heg-cpu-sampler
experiments: V-089, V-091, V-093, V-012, V-007, V-004, V-074, V-076, V-090, F-101, F-112, F-013, F-115, F-116
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

$$
Z[h]=\sum_i\left(\Big|\sum_{j\ne i}h_{ij}\Big|^2-\sum_{j\ne i}|h_{ij}|^2\right)=\sum_i\sum_{j\ne l}h_{ij}\cdot h_{il},\qquad \log|\psi|\to\log|\psi|+\lambda Z
$$

With several radial shapes $h^a$ use the full symmetric matrix $W$:

$$
\mathrm{tr}(WZ)=\sum_{ab}W_{ab}\sum_i\left[\Big(\sum_j h^a_{ij}\Big)\cdot\Big(\sum_l h^b_{il}\Big)-\sum_j h^a_{ij}\cdot h^b_{ij}\right]
$$

The three shapes in our best large 2D and 3D states, with $T=2t_6\approx x^2$, $s=\nabla t_6$ and $r=\sqrt{T+0.30^2}$:

$$
G=s\,e^{-T},\qquad R=T\,G,\qquad P=\frac{s}{r}\left(\frac{3.5}{1+2.5\,r}\right)^2
$$

**Symbols:** $h_{ij}=-h_{ji}$ is a vector along the pair, $x$ in units of $r_s$, $\lambda$ and $W$ are dimensionless log amplitude coefficients. $j\ne l$ counts both orders. $t_6$ and $s$ are in [periodic-distance-and-gaussian-field](periodic-distance-and-gaussian-field.md). $P$ is the smoothed Pade field with core 0.30.

**Same thing as the published form.** Kwon, Ceperley and Martin multiply by $\exp[-\sum\tilde u-(\lambda_T/2)\sum_l G(l)\cdot G(l)]$ with $\tilde u=u-\lambda_T\xi^2r^2$ and $h=\xi(r)\,r$. The $\xi^2r^2$ piece in $\tilde u$ is exactly our removed diagonal, so $\lambda=-\lambda_T/2$. Their fitted $\lambda_T$ is negative for $r_s\ge5$, so their sign agrees with our positive $\lambda$. Holzmann writes it as $+(\nabla W)^2$. More on signs in [three-body-square-signs](three-body-square-signs.md).

**One-electron move, linear cost.** Store $D_i=\sum_jh_{ij}$. For a move of $i$ let $e_j=h'_{ij}-h_{ij}$, $\delta D_i=\sum_je_j$ and $\delta D_j=-e_j$. Then

$$
\delta Z=\sum_k(2D_k+\delta D_k)\cdot\delta D_k-2\sum_{j\ne i}(h'_{ij}+h_{ij})\cdot e_j
$$

**Holds when:** $h$ is odd in the pair vector. Rescaling $h\to ch$ rescales $\lambda\to\lambda/c^2$, so a coefficient means nothing without its field. Removing the diagonal does not remove all pair content: for a uniform center the pair part is $(N-2)\Omega^{-2}\sum_{G\ne0}|h_G|^2(|\rho_G|^2-N)$ with $h_G=\int h\,e^{-iGx}dx$ (checked numerically). That is why the field has to be [projected](projected-three-body-start.md) before use.

**In the code:** [lowq/portable.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/portable.py#L8-L31) for $G,R,P$ and $W$, update in [lowq/portable.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/portable.py#L50-L58) and [exchange/increment.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/increment.py#L43-L55), C++ with Laplacian [lowq/polar.h](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/polar.h).

**Other problems** (our inference, not tested): replace the vector to each neighbour by a signed direction weight times the hole, doublon or spin number on that site.
