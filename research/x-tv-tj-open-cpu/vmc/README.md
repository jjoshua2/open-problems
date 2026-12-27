# t-J VMC engine and 8x10 open results (2026-12-27, Grok)

`tjvmc.cpp` builds `libtjvmc.so`: C ABI `qmbl_init` / `logpsi` for the verifier (t-J input is the 2N spin-orbital string, down block first), plus internal sampler `vmc_run` and `eloc_codes`.
Ansatz: projected up x down Slater determinant (mode 0) or singlet pair determinant det F[up, down] with F = U V^-1 from BdG (mode 1), times hole-hole, Sz-Sz and hole-spin pair Jastrow, times a local-energy factor 1 + c1 d + c2 d^2 with d = clip(E_L - m) (tanh clipping, `ldamp`).

## Validation on 3x4 open, 2 holes (exact -7.164423)
- C++ amplitudes agree with the independent numpy state in sign and magnitude (ratio spread < 2e-13).
- C++ local energy agrees with the numpy Hamiltonian: Fermi sea max diff 1.4e-13; Fermi sea + Jastrow 6.5e-13; pair determinant + Jastrow 4.3e-11.
- Linear local-energy factor equals the true one-step Lanczos state psi + c1 (H - m) psi, including configurations where the base amplitude vanishes: amplitude mismatch 0, local-energy diff ~2e-10. Exact energy -6.859363; VMC -6.85933(54), Hill 1.42 (heavy tails near the new zeros).
- With tanh clipping (ldamp 0.5) the quadratic factor agrees to 1.9e-13 in local energy; VMC -6.8047(43) vs exact -6.80015, Hill 4.47.

## tJ/rectangular-8x10_80_O_h10_J0.4 (listed -49.424 +- 0.0008)
| state | E total | per site | Hill |
|---|---|---|---|
| projected Fermi sea | -45.8564 +- 0.0160 | -0.57321 | 3.00 |
| pair determinant mu=-1 | -44.4171 +- 0.0254 | -0.55521 | 3.75 |
| pair determinant mu=0 | -44.8116 +- 0.0255 | -0.56014 | 3.77 |
| pair determinant mu=1 | -43.2341 +- 0.0398 | -0.54043 | 3.07 |
| Fermi sea + SR Jastrow (class pair Jastrow, 24 steps) | about -46.0 (training samples, +-0.09) | about -0.575 | - |

No state is close to the listed value (gap about 3.4 total, 0.043 per site). Nothing packaged, no verifier run.
