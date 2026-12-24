# Flow-layer states with a cheaper derivative

The states of #63, #96, #151 and #158 with the same weights (`params.npz`, same checksum) and the same log psi. Only the derivative rule of `recover`, the inverse of the eight-step coordinate map, is written differently. The old rule solved with the full matrix `jax.jacfwd(forward)(x)`, and a Laplacian differentiated through that matrix once per coordinate. The new one differentiates only the product of that matrix with one vector.

| Folder | Pull request | Operations per verifier run, before | after |
|---|---|---|---|
| refit-69p40 | #151 | 1.2e17 | 7.2e15 |
| refit-113p5, refit-113p10 | #96, #63 | 8.1e17 | 3.3e16 |
| refit-114b50 | #158 | 8.4e17 | 3.3e16 |

The operations are counted from the traced program, for the verifier's reverse-over-reverse Laplacian and 65,536 samples. Nothing was timed on a GPU.

`check.py` compares log psi with the old code, and the kinetic energy with our separate C++ kernel (see the kernels in this branch).

Checked on December 24: log psi is identical on four configurations per state, and the kinetic energy agrees with the C++ kernel on two, to 1.8e-13 (69 electrons), 1.9e-12 (113, rs 10), 2.4e-12 (113, rs 5) and 1.2e-13 hartree (114).
