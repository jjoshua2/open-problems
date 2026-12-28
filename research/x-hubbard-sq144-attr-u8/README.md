# X-hubbard-sq144-attr-u8-cpu: Attractive 2D Hubbard 12×12 (U = −8, 63↑ + 63↓)

CPU variational study of `Hubbard/square_144_P_63_-8` (12×12 periodic square lattice, `t = 1`, `U = -8`, `63↑ + 63↓`, `n = 0.875`).
Listed records (Gu et al., PRX Intelligence 1, 023001, 2026):
- Variational VMC (ACE, 16 conv layers): `-4.0159 / site` (`-578.2896`)
- Projected FN-GFMC (ACE): `-4.0161 / site` (`-578.3184`)
- Variational VMC (SCALE, 1 conv layer): `-4.0141 / site` (`-578.0304`)

## Ansatz & Solver
- `bcs_attr_vmc.cpp` (136 params): `D_4`- and translation-invariant s-wave singlet BCS pair determinant `det(F(r_up - r_dn))` (27 params, `F(0)=1`) × Gutzwiller `g N_d` (1 param) × 4-channel two-body Jastrow (`n-n`, `s-s`, `p-p`, `n-p`, 108 params), with single-electron + pair-hop Metropolis updates and Stochastic Reconfiguration.
- `bcs_attr_vmc_v2.cpp` (154 params): adds 18 three-/four-body local-environment Jastrow terms (NN/NNN doublon-holon-singlon and spin-singlet pair-breaking environments) and exact 1-step Lanczos `1 + alpha (E_0 - E_shift)` (`ftype=0`) and bounded-exponential `exp(alpha * C * tanh((E_0 - E_shift)/C))` (`ftype=1`).

## Verifier Agreement (`research-stable 2.6`, `/workspace/hubbard/verifier-rs26`)
Verified against `qrec_verify.hamiltonians.build(inst)` (NetKet `ParticleNumberAndSpinConservingFermioperator2nd`):
- v1 (136 params, linear Lanczos, 12 configs): `sign 12/12`, `max|dlog|psi0|| = 7.11e-15`, `max|dE_loc0| = 6.82e-13`, `|dE_loc1[0]| = 1.08e-11`.
- v2 (154 params, linear Lanczos, 12 configs): `sign 12/12`, `max|dlog|psi0|| = 1.24e-13`, `max|dE_loc0| = 3.18e-12`, `|dE_loc1[0]| = 2.77e-11`.
- v2 (154 params, bounded-exp, 8 configs): `sign 8/8`, `max|dlog|psi0|| = 1.21e-13`, `max|dE_loc0| = 2.62e-12`, `|dE_loc1[0]| = 5.23e-12`.

## Two-Seed Direct-Sampling Results (own sampling, E/site)
| State | Seed 1 | Seed 2 | Pooled E/site | var/N | Hill | vs ACE (-4.0159) |
|---|---|---|---|---:|---:|---:|
| Host v2 (154 params, 25.6k/seed) | -4.011945(121) | -4.011689(98) | **-4.011790(76)** | 0.0258 | 3.17 / 3.13 | +0.004110 (+54.0 SE) |
| 1-step Lanczos `alpha=-0.085` (6.4k/seed) | -4.014527(154) | -4.014267(185) | **-4.014421(118)** | 0.0090 | 2.68 / 2.39 | +0.001479 (+12.5 SE) |
| 1-step Lanczos `alpha=-0.100` (6.4k/seed) | -4.014452(239) | -4.014358(224) | **-4.014402(163)** | 0.0140 | 2.47 / 2.45 | +0.001498 (+9.2 SE) |
| Bounded-exp `alpha=-0.100, C=15` (6.4k/seed) | -4.013792(285) | -4.013640(236) | **-4.013702(182)** | 0.0189 | 2.30 / 2.29 | +0.002198 (+12.1 SE) |

Outcome: **failed** (resolved negative against listed ACE `-4.0159/site`, while beating 1-layer NQS SCALE `-4.0141/site` by `-0.000321(118)`). Nothing packaged or submitted.
