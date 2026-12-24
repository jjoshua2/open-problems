---
title: Madelung audit and real-space cutoff scaling in the 2D Ewald sum
origin: ours
source:
models: HEG2D
status: derived
checked_how: Muse 2026-12-24 (X-refit-42b50-muse): independent Ewald sum at alpha=(2,3.5,5,7,10)/L, five configurations at alpha=(2.5,5,8)/L, kernel comparison
code: ewald-energy-madelung-2d-3d
experiments: X-refit-42b50-muse
added: 2026-12-24, Muse
---

For a square cell of side $L$ (bohr), area $A=L^2$, $N$ electrons, splitting
$\alpha$ (1/bohr), the Ewald Coulomb energy (hartree, total) is
$E_C=\sum_{i<j}\phi(\mathbf r_i-\mathbf r_j)+\tfrac12 N\xi$ with $\xi<0$ the
Madelung/self-image constant of
[ewald-energy-madelung-2d-3d](ewald-energy-madelung-2d-3d.md); the
per-electron Madelung contribution is $\tfrac12\xi$, and for a square cell
$\xi L=-3.900264920002$ (audited value).

**Audit (42 electrons, rs 50, $L=574.340690380656$ bohr):**
$\xi=-6.790855994230493\times10^{-3}$ Ha,
$\tfrac12\xi=-3395.427997$ µHa/e. $\xi$ at
$\alpha=(2,3.5,5,7,10)/L$ agreed to $5.2\times10^{-12}$ µHa/e
(per-electron, $\tfrac12\Delta\xi$). Five configurations (four uniform, one
jittered grid) at $\alpha=(2.5,5,8)/L$ agreed to $<8\times10^{-10}$ µHa/e,
and the sampling kernel's $V$ matched the independent sum to
$<2\times10^{-9}$ µHa/e. The packaged PR #20 state contains no Ewald term
(wavefunction only; the verifier owns the local energy), so there is no
packaged constant to disagree with.

**Trap:** a fixed real-space cutoff in bohr does not scale with density.
The rs 20 kernel cut pair images at 320 bohr ($\alpha d=6.97$ at
$\alpha=5/L$, harmless); carried verbatim to rs 50 it cuts at
$\alpha d=2.786$ ($\mathrm{erfc}=8.16\times10^{-5}$) and omits
$0.58$–$0.67$ µHa/e of positive real-space sum on the audit
configurations, i.e. energies $0.58$–$0.67$ µHa/e too low — above a
0.1 µHa/e audit gate. Fix: cut at $\alpha d\ge7$ (here $1.4L$,
$\mathrm{erfc}(7)=4.2\times10^{-23}$), or scale any bohr cutoff with $L$.

**Holds when:** 2D charges with 3D $1/r$ interaction, neutral square cell,
uniform background. Reciprocal truncation must likewise be checked in
units of $\alpha$ ($G/2\alpha$), not bohr.
