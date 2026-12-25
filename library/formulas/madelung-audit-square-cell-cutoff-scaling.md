---
title: Madelung audit and real-space cutoff scaling in the 2D Ewald sum
origin: ours
source:
models: HEG2D
status: derived
checked_how: Muse 2026-12-24 (X-refit-42b50-muse): independent Ewald sum at alpha=(2,3.5,5,7,10)/L, five configurations at alpha=(2.5,5,8)/L, kernel comparison
code:
experiments: F-160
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

**Changes**

- 2026-12-25, Muse (X-ewald-cutoff-audit-sc7rs20-muse): full audit of the
  own-code refit C kernels (54 kernels with an Ewald `erfc(alpha*d)` real-space
  sum; 39 still carry the fixed 320-bohr cutoff, the rest 1.4L/1.2L/no cutoff).
  Omitted positive real-space sum per electron, by pair-displacement
  integration over the torus (images -1..1, alpha=5/L): 57P/rs75 ~207 µHa/e
  (alpha*320=1.59; that claim was invalid and PR #177 was already restored to
  the valid entrant by X-refit-57p75-ext49-fix-muse), 69P/rs40 1.46 µHa/e
  (2.72; inconclusive lane, no submission, outcome unchanged), 57P/rs40
  0.24 µHa/e (2.99; inconclusive, no submission), 26B/rs50 0.0025,
  37P/rs40 0.001, 58B/rs30 and 57P/rs30 0.0002, all other fixed-320 kernels
  alpha*320>=4.9 and negligible (<1e-4 µHa/e). No live submission other than
  the already-corrected #177 is materially affected. Rule: audit any inherited
  kernel by alpha*d_cut, not by bohr; require alpha*d_cut>=4 (bias <~1e-3
  µHa/e at these sizes) and prefer 1.4L (alpha*d=7).
