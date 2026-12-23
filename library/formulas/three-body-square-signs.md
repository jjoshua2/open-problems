---
title: Sign of the squared vector sum in published three-body Jastrows and in ours
origin: paper
source: holzmann-2003, taddei-2015, kwon-1998
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: read Holzmann et al. Eqs. 14, 19, 23 and 25 and Taddei et al. Eqs. 1 to 4 in the text extracts, Kwon et al. 1998 Eqs. 5 to 8 through an online extract, and compared with our code. Kwon et al. 1993 could not be opened.
code: spectral-capped-adapter
experiments: E-040, E-047, F-044, F-049, F-095, V-045
added: 2026-12-23, Claude
---

All use a vector sum $G_i=\sum_j\xi(r_{ij})(r_i-r_j)$. What reaches $\log|\Psi|$ is:

| Source | Term in $\log\lvert\Psi\rvert$ | Sign |
|---|---|---|
| Holzmann et al. 2003, Eqs. 14 and 19 | $+\sum_i(\nabla_iW)^2$ | positive |
| Kwon et al. 1998 (3D), Eq. 5 | $-\tfrac12\lambda_T\sum_iG_i\cdot G_i$ | set by the fitted $\lambda_T$; negative $\lambda_T$ for $r_s\ge5$, so positive |
| Taddei et al. 2015, Eqs. 1 and 3 | $-\sum_iG_i\cdot G_i$, at every level | negative for real $\xi$ (helium-3) |
| Our extended Slater-Jastrow-backflow states | $+\tfrac12w\sum_i\lvert F_i\rvert^2$, $F_i$ the backflow displacement | positive in the fits, needs [the cap](capped-displacement-square.md) |
| Our added layers | $-\kappa\sum_i\lvert D_i\rvert^2$ at the starting point | negative |

**Why the last two differ:** Holzmann's square is a second-order gain from fluctuations at one point. Our added layer pays the free-particle cost of getting from one point to another, see [the time formula](imaginary-time-displacement-amplitude.md). They are different objects, and flipping the sign of the second one is very costly (F-049).

**Related formulas in Holzmann et al.:** $W=-\sqrt\lambda\,k_FY$ (Eq. 25) links the three-body term to the backflow potential $Y$ through a time $1/(\lambda k_F^2)$, and $\eta(r)=-y'(r)/r$ (Eq. 18). In their units $\lambda$ is the diffusion constant, $1/2$ for an electron in hartree.

**Watch out for:** a positive square with no bound can favour crowded configurations. Run [the compression scan](compression-probability-bound.md) on any state that has one. The exact power also matters when a layer is repeated: scale the square with $t$, not $t^2$ (V-045).

**In the code:** [positive, capped](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py#L151-L155), [negative, layer](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-transfer/state_transfer.py#L25-L27).
