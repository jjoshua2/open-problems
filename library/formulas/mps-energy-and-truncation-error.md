---
title: Energy of a matrix product state, and how it follows the discarded weight
origin: standard
source: 
models: TFIsing, Impurity, Hubbard, tJ, J1J2
status: checked
checked_how: Claude 2026-12-23: verifier contraction run on the truncated exact state of 4x4 Ising at h 3 for bond dimensions 2 to 32, and the MPO compared with own operators for Ising, Hubbard and t-J (exact)
code: verifier-mps-route, dmrg-ising-parity-basis, dmrg-impurity-tenpy
experiments: E-137, E-141, E-143, E-144
added: 2026-12-23, Claude
---

$$
E=\frac{\langle\psi|H|\psi\rangle}{\langle\psi|\psi\rangle}\geq E_0,\qquad
w=\sum_{cuts}\sum_{\alpha>\chi}s_\alpha^2,\qquad E(\chi)-E_0\approx a w,\qquad \mathrm{Var}(H)=\langle H^2\rangle-E^2
$$

**Symbols:** $s_\alpha$ Schmidt values at a cut (squares sum to 1), $\chi$ bond dimension, $w$ discarded weight. The contraction is exact, so there is no error bar and the energy is a true upper bound whatever conventions the file used.

**Test on 4x4 Ising, h 3:** $a$ is not constant. It drifts from 12 to 32 as $w$ falls from 0.06 to 4e-9.

| bond dimension | energy error (total) | discarded weight |
|---|---|---|
| 8 | 9.8e-3 | 4.2e-4 |
| 16 | 4.5e-5 | 1.8e-6 |
| 32 | 1.4e-7 | 4.2e-9 |

A straight-line extrapolation in $w$ is therefore only a guide. Take it as extrapolated, never as a bound.

**Rotating a site basis** (our Ising states) is exact and leaves $\chi$ unchanged.

**Cost:** about $4N\chi^3dD$ operations and $2\chi^2D$ numbers for the energy, $\chi^2D^2$ memory for the variance, with $D$ the bond dimension of the Hamiltonian.

**Verifier limits:** sector deviation 1e-8, stated energy 1e-8 relative, 512 perfect samples within 4 standard errors, 48 GB and 2000 Tflop unless raised.

**In the code:** [contraction](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/mps.py#L363-L432), [Hamiltonian](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/mps.py#L271-L324).

## Using the exact variance during optimization

For normalized $\psi$, set $r=(H-E)\psi$ and $V=\|r\|^2$. If $V>0$, the off-diagonal energy element between $\psi$ and $r/\sqrt V$ is $\sqrt V$. Measure the remaining diagonal and minimize the projected energy. For a fitted direction, use its actual overlap and coupling. Measure how much residual it captures using [the normalized projection](../../research/impurity-variance-step/README.md#what-exact-variance-buys). Every eigenstate has zero variance, so a variance decrease alone can move energy upward.

[Small exact tests](../../research/impurity-variance-step/README.md#what-transfers-to-other-systems) favor retaining the previous direction and its Hamiltonian image. Compression can erase the gain. Recompute energy after truncation and keep the parent if the trial loses. Compare with a direct sweep at the same final cap.
