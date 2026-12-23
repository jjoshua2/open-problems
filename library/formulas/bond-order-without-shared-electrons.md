---
title: Bond-orientational order with shared electrons removed
origin: ours
source: smith-2024
models: HEG2D
status: derived
checked_how: disjoint-bond sum against explicit enumeration tested numerically by Claude, 2026-12-23; the balanced random-spin averages were checked by enumeration in the source
code: spin-response-tools
experiments: F-028, F-026, F-018, E-013, E-014, E-020, E-023, F-012, F-023
added: 2026-12-23, Claude
---

$$
Q=\sum_{i<j}q_{ij},\qquad
|Q|^2_{disjoint}=|Q|^2-\sum_i\Big|\sum_{j\ne i}q_{ij}\Big|^2+\sum_{i<j}|q_{ij}|^2
$$

$$
\Psi_6=\frac1{6N}\sum_i\sum_{j\ne i}w_{ij}e^{6i\theta_{ij}},\qquad
C^{conn}(r)=\mathrm{Re}\left[\langle R_iA_j^*\rangle_r-\langle R_i\rangle_r\langle A_j^*\rangle_r\right]
$$

**Symbols:** $q_{ij}$ any complex pair quantity: $w_{ij}e^{6i\theta}$ for sixfold order, $\sigma_i\sigma_jw_{ij}e^{2i\theta}$ for the spin axis. $A_i$ is a local order parameter on the six nearest neighbors. $R_i=A_i-E_{free}(A_i\mid\text{positions, all other spins})$ removes what exchange alone would give. The average at distance $r$ uses only pairs of centers whose neighborhoods share no electron (more than $6.6r_s$ apart for the six nearest).

**Why it matters:** two bonds that share an electron are correlated in any liquid. They make $\langle|\Psi_6|^2\rangle$ fall as $1/N$ with a sizable prefactor. At $r_s=20$ this explained almost all of the signal (F-028).

**Random-spin baseline.** For balanced labels at fixed positions, the mean of the product of two bond signs is 1 for the same bond, $-1/(N-1)$ for bonds that share one electron, $3/[(N-1)(N-3)]$ for separate bonds.

**Holds when:** both marginal means use the same pair selection as the product. Subtract them: a half twist or an odd choice of the last orbital favors an axis and fakes long-range order. For decay $r^{-\eta}$ in 2D the mean over a fixed fraction of the cell falls as $N^{-\eta/2}$.

**Not the same as Smith 2024:** that paper reads short-range spin anisotropy from the spin pair correlation function of a neural state at 56 electrons. Our local contrast is a different observable on different states, so agreement or disagreement is only qualitative.

**In the code:** disjoint sums [order/spatial.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/order/spatial.py) and [lowq/order.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/order.py), distant sixfold [exchange/six.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/six.py), exchange reference [shells/exterior.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/exterior.py#L11-L72).
