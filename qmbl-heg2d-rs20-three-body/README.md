# HEG2D r_s = 20: patunz Slater-Jastrow-backflow + explicit O(N^2) three-body / four-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

Three states, one per instance. Each multiplies patunz's Slater-Jastrow-backflow state by a positive, explicit Jastrow factor.

- `patunz_state.py` (in both code folders): patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in each `states/<instance>/params.npz` are byte-for-byte
  patunz's checkpoint `checkpoints/<instance>.npz`.

## `ext3b4b/`: square_21_P_21_0_20 and square_37_P_37_0_20 (fully polarized)

    psi(R) = psi_patunz(R) * exp( sum_a c3[a] S_a(R) + sum_b cext[b] F_b(R) )

- `features3.py`: 15 diagonal three-body features `S_(m,w)` with `m in {1, 2, 3, 4, 6}` and `w in {1.2, 2.0, 3.0} r_s`.
  The scalar `m = 0` terms are not used, because with them the state fails the compression test.
- `features_ext.py` with `ext_families.json` = `["xwidth", "bispec", "quartic"]`: 45 further O(N^2) features,
  15 cross-width three-body couplings (`xwidth`, width pairs (1.2, 2.0), (1.2, 3.0), (2.0, 3.0) r_s),
  15 bounded cubic bispectrum four-body invariants (`bispec`) and 15 bounded quartic four-body terms (`quartic`).
- `state.py:build`: entry point.
- `square_21_P_21_0_20`: all 60 Jastrow coefficients fitted jointly from the patunz state by a kinetic-metric (stochastic
  reconfiguration) ridge fit pooled over 3 independent 4,096-sample sets.
- `square_37_P_37_0_20`: the 15 three-body coefficients are those of our earlier three-body-only candidate for this instance
  (direct VMC -13.6 +- 10.5 microhartree per electron vs listed, -1.30 sigma); the 45 `cext` coefficients were then fitted
  on top of that state by a pooled kinetic-metric ridge fit over 3 independent 2,048-sample sets.
- patunz's 36 base parameters were not changed in either state.

## `spin3b/`: square_42_P_21_21_20 (unpolarized)

    psi(R) = psi_patunz(R) * exp( sum_a c3[a] F_a(R) )

- `features_spin3.py`: 60 spin-resolved three-body features, 15 spin-blind `S_(m,w)` followed by 45 spin-resolved
  `Spp, Saa, Spa`, for `m in {1, 2, 3, 4, 6}` and `w in {1.2, 2.0, 3.0} r_s`; `Spp + Saa + Spa = S_(m,w)` identically.
  The submitted state stores the 45 spin-resolved coefficients and leaves the 15 spin-blind slots zero (to avoid collinearity).
- `state.py:build`: entry point.
- The 45 coefficients were fitted by a hierarchical kinetic-metric ridge fit (regularization 0.1 on the spin-blind
  combinations, 10 on the spin-difference combinations) on 1,024 samples of patunz's state; patunz's 36 base parameters
  were not changed.

All added features are periodic, smooth, node-safe (they multiply psi by a positive factor), and O(N^2) to evaluate.

## Checks

Each state passes the compression audit (squeezing all electrons; chains started squeezed spread out and return to the
spread-start energy), agrees with an independent NumPy evaluation of log|psi| to about 3e-14 on 64 configurations, and
passes the official `logpsi-check` against the 16 configurations stored in `states/<instance>/configs.npz`
(which hold this state's own log|psi|).

Licence: Apache-2.0 (see LICENSE), as for patunz's code and checkpoints.
