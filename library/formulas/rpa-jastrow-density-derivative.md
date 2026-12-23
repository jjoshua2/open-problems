---
title: How an RPA charge Jastrow coefficient changes with density
origin: ours
source: kwon-1993, drummond-2008
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: re-derived, and a finite difference agrees to 1e-10. The starting coefficient is the same as Drummond et al. Eq. 63 after converting units. Compared with base.py lines 112 to 128. The note cites Kwon et al. 1993 Eq. 5, which could not be opened.
code: cusp-carrier-density-transfer
experiments: E-055, E-061
added: 2026-12-23, Claude
---

Take the [RPA coefficient](rpa-charge-jastrow-2d.md) $c_k=-\frac{1}{2N}\big[\sqrt{S_0^{-2}+z}-S_0^{-1}\big]$ with $z=8\pi n/k^3$. At a fixed Fourier mode $z\propto r_s$ and $S_0$ doesn't change, so

$$
\frac{d\log|c_k|}{d\log r_s}=\frac12\left(1+\frac{1}{\sqrt{1+z\,S_0^2}}\right).
$$

**Symbols:** $c_k$ multiplies $|\rho_k|^2-N$ in $\log|\Psi|$, one of each $\pm k$ pair. $n=1/(\pi r_s^2)$, $k$ in inverse bohr, hartree units. $S_0$ is the structure factor of the free determinant.

**What it says:** the power runs from 1 at weak coupling to 1/2 at strong coupling. That is the reason to scale smooth Jastrow terms by $\sqrt{r_s}$ at low density, as in [the density transfer](jastrow-density-transfer.md).

**Holds when:** long waves. Sums over $k$ depend on where you cut them off, and the note shows how much. For the short range use the exact zero-energy pair solution instead: $\Psi\propto I_{2\ell}(2\sqrt R)$ in 2D, and $d\log(\Psi/R^\ell)/d\log R=\sqrt R\,I_{2\ell+1}(2\sqrt R)/I_{2\ell}(2\sqrt R)$.

**In the code:** [the derivative with shell overlaps](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/base.py#L112-L128).
