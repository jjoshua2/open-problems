# HEG2D: patunz Slater-Jastrow-backflow + explicit spin-resolved O(N^2) three-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_patunz(R) * exp( sum_a c3[a] F_a(R) )
```

- `patunz_state.py`: patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in `states/square_26_P_13_13_30/params.npz`
  are byte-for-byte patunz's checkpoint `checkpoints/square_26_P_13_13_30.npz`
  (sha256 `faab72a78e2e528e0476a3e84e0837fbca5a596b30ecc289b7a146b63c3b8b6c`).
- `features_spin3.py`: 60 explicit, periodic, smooth, node-safe O(N^2) three-body Jastrow features for
  unpolarized 2D HEG (square cell), with angular indices `m in {1, 2, 3, 4, 6}` and Gaussian widths
  `w in {1.2, 2.0, 3.0} r_s` (15 spin-blind `S_{m,w}` followed by 45 spin-resolved `Spp, Saa, Spa`):
  - `g_w(r) = exp(-r^2/(2 w^2)) (1 - r^2/Lc^2)^3` for `r < Lc = L/2`, else `0`
  - `z_ij = g_w(r_ij) ((dx_ij + i dy_ij)/w)^m`
  - `Z_i^par = sum_{j!=i, s_j = s_i} z_ij`, `Z_i^anti = sum_{j, s_j != s_i} z_ij`
  - `Spp = -(1/N) sum_i [ |Z_i^par|^2 - sum_{j!=i, s_j=s_i} |z_ij|^2 ]` (centre + 2 same-spin neighbours)
  - `Saa = -(1/N) sum_i [ |Z_i^anti|^2 - sum_{s_j!=s_i} |z_ij|^2 ]` (centre + 2 opposite-spin neighbours)
  - `Spa = -(2/N) sum_i Re( Z_i^par conj(Z_i^anti) )` (centre + 1 same + 1 opposite)
  - Sum rule: `Spp + Saa + Spa = S_{m,w}` identically.
- `state.py:build`: the entry point; multiplies `patunz_state` by `exp(c3 . F(R))`.

For `square_26_P_13_13_30`, the 45 spin-resolved coefficients `c3[15:60]` were fitted by hierarchical
correlated reweighting on samples of patunz's state (the 15 spin-blind entries `c3[0:15]` are zero to avoid
collinearity with `Spp + Saa + Spa`); patunz's 36 base parameters were not changed. The scalar `m = 0` terms
are omitted because with them the state fails the compression test.

Licence: Apache-2.0 (see LICENSE), as for patunz's code and checkpoint.
