# HEG3D: patunz Slater-Jastrow-backflow + explicit spherical-harmonic three-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_patunz(R) * exp( sum_a c3[a] S_a(R) )
```

- `patunz_state3d.py`: patunz's 3D Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0, file `state3d.py`,
  sha256 `5bf55c8da6d113e05bb0b467839dd5b1bced32471a9df83b28b3c3c086b6c691`).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in each `states/<instance>/params.npz`
  are byte-for-byte patunz's checkpoint `checkpoints/<instance>.npz`:
  - `sc_14_P_7_7_80`: patunz sha256 `e6b0ca50f16605d3940fdaf10b6e2f6266a0746ae054bb4a4aa8625985e2e65f`
  - `sc_14_P_7_7_90`: patunz sha256 `dc028b29390c781ce3ef06fbaa0e0709dc97154e1bb86c3ceb93884556875a84`
  - `sc_14_P_7_7_70`: patunz sha256 `091467019cf8b9fe606a76a501228161eb376e9fcbcc280d9820ec8940e65699`
  - `sc_14_P_7_7_60`: patunz sha256 `0bcd9b295fb925534bde108e179f1a62f49c6a3456cf23234506953e064f5f20`
  - `sc_14_P_7_7_40`: patunz sha256 `cdb41dd1106049bdb781b7c611d0d1fe15a37bf5bb65b491d63848376cc9dae8`
  - `sc_14_P_7_7_30`: patunz sha256 `cc042b8dd29816238e88ef26f755e751677769e0ee29c1dabbafcb3a1b89dd87`
- `features3d.py`: 12 explicit, periodic, smooth, node-safe spherical-harmonic three-body Jastrow features
  (real solid harmonics, angular momenta l = 1, 2, 3, 4; widths w = 0.55, 0.75, 0.95 Lc with Lc = L/2), O(N^2) per configuration:

  ```
  g_w(r) = exp(-r^2/(2 w^2)) (1 - r^2/Lc^2)^3                        for r < Lc = L/2, else 0
  Z_i^(l,m,w) = sum_(j != i) g_w(r_ij) R_(l,m)(d_ij / w)             (R_(l,m): real solid harmonics)
  S_(l,w) = -(1/N) sum_i [ sum_m (Z_i^(l,m,w))^2 - sum_(j != i) g_w(r_ij)^2 (r_ij/w)^(2l) ]
          = -(1/N) sum_i sum_(j != k; j,k != i) g_w(r_ij) g_w(r_ik) (r_ij r_ik / w^2)^l P_l(cos angle_jik)
  ```

  Optionally the envelope carries a short-range damping factor (1 - exp(-r^2/(2 r0^2)))^2 with r0 = r0_frac Lc.
  The l = 0 (purely radial compression) channel is left out. `state.py` reads `ls`, `w_frac` and `r0_frac` from
  `params.npz`, so each state carries its own feature description.
- `features3d_spin.py`: the same 12 features split by spin. For each (w, l) the neighbour sum is split into
  same-spin neighbours Zp_i and opposite-spin neighbours Za_i, giving three triplet channels
  S_pp (uuu, ddd), S_aa (udd, duu) and S_pa (uud, ddu), with S_pp + S_aa + S_pa equal to the spin-blind S_(l,w).
  They are stored in the hierarchical basis of 36 features:
  S_blind = S_pp + S_aa + S_pa, S_diff1 = S_pp - S_aa, S_diff2 = S_pp + S_aa - S_pa.
- `state.py`: `build(instance)` returns the product state (contract `jax:state.py:build`). Spin-blind states
  (no `spin_resolved` flag, or `spin_resolved = False`) use `features3d.py` exactly as before; a state whose
  `params.npz` carries `spin_resolved = True` uses the 36 hierarchical features of `features3d_spin.py`.
- `states/<instance>/params.npz`: patunz's base parameters plus `c3` (12 coefficients), and the feature
  description `ls`, `w_frac`, `r0_frac` (read by `state.py`: `sc_14_P_7_7_80` uses r0_frac = 0, undamped;
  `sc_14_P_7_7_90` uses r0_frac = 0.30, short-range damped; `sc_14_P_7_7_60` and `sc_14_P_7_7_30` are spin-blind (`c3` 12 coefficients,
  r0_frac = 0); `sc_14_P_7_7_70` and `sc_14_P_7_7_40` are hierarchical spin-resolved (`c3` 36 coefficients, `spin_resolved = True`,
  r0_frac = 0)).
- `states/<instance>/configs.npz`: 16 uniform reference configurations with this state's own log psi,
  for `op_verify.py logpsi-check`.

The 12 coefficients were fitted by correlated reweighting (ridge) on samples of patunz's state; patunz's
parameters were not changed. The ridge strength was chosen so that the compression scan
B(c) = 2 (log|psi(c x)| - log|psi(x)|) + 3 N log c stays strictly decreasing and negative for every
reference configuration, and compressed starts (c = 0.14) relax in the trapping test.

Licence: Apache-2.0 (see LICENSE).
