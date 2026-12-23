---
title: Finite-size errors in continuum quantum Monte Carlo calculations
authors: N. D. Drummond, R. J. Needs, A. Sorouri and W. M. C. Foulkes
year: 2008
link: https://doi.org/10.1103/PhysRevB.78.125106
code: none given
code_licence:
models: HEG2D, HEG3D
systems: finite periodic cells, general theory with 3D and 2D gas tests
energy_kind: extrapolated
comparable: no: about removing size errors, our entries keep them
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Shows how size errors enter through missing small wavevectors. In 3D the leading error per electron falls as 1/N. **In 2D it falls as $N^{-5/4}$**, not the $N^{-3/2}$ used before (Sec. VII). Gives constants for square (3.9852) and hexagonal (3.9590) cells. Read from arXiv 0806.0957.

**What we use it for:** The 2D size law, and the statement that the small-k structure factor goes as $k^{3/2}$.

**Watch out for:**

- **Eq. (60), the 2D exchange-correlation correction, looks wrong as printed in the arXiv version.** It uses $S(k)=\gamma k^{3/2}$ with $\gamma=2^{-3/4}r_s^{-1/2}$. That value holds when k is in units of the Fermi wavevector (it is Eq. (8) of [gori-giorgi-2004](gori-giorgi-2004.md)). Eq. (59) needs k in inverse bohr, where $\gamma=2^{-3/2}r_s$. The paper's own Eq. (63) gives the second value.
- With the right value the exchange-correlation correction equals the kinetic one, Eq. (64):

$$\Delta V=\Delta T=\frac{C_{2D}}{\pi(\pi N)^{1/4}(2r_s)^{3/2}}$$

- Printed Eq. (60) is this times $2^{3/4}r_s^{-3/2}$: 1% of it at rs 30, and 1.7 times too large at rs 1. These are totals for the cell, so divide by N for the energy per electron.
- **Our checks.** We recomputed the constant for the square cell from the lattice sum and got 3.985, so Eq. (59) is fine. We also compared with the twist-averaged energies of [azadi-2024](azadi-2024.md): from N = 62 to infinity they move by 141 µHa at rs 10 and 30 at rs 30. Twice Eq. (64) gives about 122 and 24. Eq. (64) plus the printed Eq. (60) gives about 64 and 12.
- We have not seen the journal version, so the slip may be fixed there. No code of ours uses Eq. (60).
