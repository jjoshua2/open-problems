# HEG2D: patunz Slater-Jastrow-backflow + spin-resolved O(N^2) three-body Jastrow + O(N^2) extension Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_patunz(R) * exp( c3 . F_spin3(R) ) * exp( cext . F_ext(R) )
```

- `patunz_state.py`: patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in each `states/<instance>/params.npz`
  are byte-for-byte patunz's checkpoint `checkpoints/<instance>.npz`.
- `features_spin3.py`: 60 explicit, periodic, smooth, node-safe O(N^2) three-body Jastrow features for
  unpolarized 2D HEG (square cell): 15 spin-blind `S_{m,w}` followed by 45 spin-resolved `Spp, Saa, Spa`,
  with angular indices `m in {1, 2, 3, 4, 6}` and Gaussian widths `w in {1.2, 2.0, 3.0} r_s`
  (`Spp + Saa + Spa = S_{m,w}` identically).
- `features_ext.py`: 45 explicit O(N^2) extension features (families listed in `ext_families.json`):
  15 cross-width three-body couplings (xwidth), 15 bounded bispectrum four-body invariants (bispec) and
  15 bounded quartic four-body terms (quartic). For `square_26_P_13_13_30` only the 15 xwidth coefficients
  are nonzero.
- `state.py:build`: the entry point.

States:

| instance | checkpoint sha256 | fitted by |
|---|---|---|
| square_26_P_13_13_20 | bac68714959bb6a34be0d945ef883b47902169a467643a380f5130965999fdea | two steps of 2-fold chain-split cross-validated kinetic-metric ridge (SR) on samples of the state, starting from patunz's state |
| square_42_P_21_21_30 | 964f337dc4cdd5c894d1fb847425838f3143fbdf73aed11767d75378da9ac80d | two steps of 2-fold chain-split cross-validated kinetic-metric ridge (SR) on samples of the state, starting from patunz's state |
| square_26_P_13_13_30 | 5c43c28e2a4178e0c35836da0c8fa975bc5d3a7b30cbe9375ecc19df82e6b35b | one further SR step (spin-resolved three-body + xwidth) on samples of the spin-resolved three-body state of PR #42 |

patunz's 36 base parameters were not changed. The scalar `m = 0` terms are omitted because with them the
states fail the compression test.

Licence: Apache-2.0 (see LICENSE), as for patunz's code and checkpoints.
