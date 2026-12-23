---
title: Leading finite-size corrections for the 2D electron gas
origin: paper
source: drummond-2008, gori-giorgi-2004
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: Drummond et al. (arXiv 0806.0957v1) Eq. 60 puts a structure-factor prefactor meant for k in units of k_F into a formula with k in inverse bohr. The potential correction is off by 2^(3/4) rs^(-3/2). Their kinetic correction, Eq. 64, is right. Found separately by the worker on that paper. Checked against the plasmon limit, against Gori-Giorgi et al. Eq. 8 and by the equality below.
code: 
experiments: 
added: 2026-12-23, Claude
---

Per electron, in hartree, for a square cell and a gas-like state:

$$
\frac{\Delta T}{N}=\frac{\Delta V}{N}=\frac{C}{\pi\,(\pi N)^{1/4}\,(2r_s)^{3/2}\,N},\qquad C=3.9852 .
$$

Both are added to the finite-cell value, and both fall as $N^{-5/4}$.

**Symbols:** $\Delta V$ corrects the Ewald potential energy, $\Delta T$ the kinetic energy missing from the long-wave two-body Jastrow. $C=3.9590$ for a hexagonal cell.

**What the paper prints:** with cell area $P$ and $S(k)=\gamma k^{3/2}$, Eq. 59 gives $\Delta V=CN\gamma/P^{5/4}$ per cell. That is correct. It then takes $\gamma=2^{-3/4}r_s^{-1/2}$ from Gori-Giorgi et al. But their Eq. 8 has $q=k/k_F$ with $k_F=\sqrt2/r_s$. In bohr the prefactor is

$$
\gamma=2^{-3/2}\,r_s .
$$

| $r_s$, $N=50$, per cell in hartree | 1 | 10 |
|---|---:|---:|
| Eq. 60 as printed | 0.2131 | 0.000213 |
| Eq. 59 with $\gamma$ in bohr | 0.1267 | 0.004006 |
| $\Delta T$, Eq. 64 | 0.1267 | 0.004006 |

**Why the second row is right:** the correction comes from long-wave density oscillations, and an oscillator's zero-point energy is half kinetic and half potential. With the corrected $\gamma$, $\Delta V=\Delta T$ exactly. It also agrees with $S=k^2/(2\omega_p)$, see [the RPA page](rpa-charge-jastrow-2d.md). I recomputed the lattice constant: 3.986 at the smallest regulator, still falling towards 3.985.

**How much it matters:** the printed formula is 1.7 times too large at $r_s=1$, right only at $r_s=\sqrt2$, 19 times too small at 10 and about 100 times too small at 30. The paper's remark that the correction dies off very fast with $r_s$ comes from this. Fits of the form $E_N=E_\infty-c/N^{5/4}$ with free $c$ are not affected, as in Drummond and Needs, arXiv 1002.2101. Nothing in our code uses Eq. 60. Only the arXiv text was opened, and one search found no erratum. The [paper page](../papers/drummond-2008.md) adds a comparison with published energies that also favours the corrected value.

**Holds when:** twist-averaged, large $N$, no crystal. Exchange and shell effects come on top.
