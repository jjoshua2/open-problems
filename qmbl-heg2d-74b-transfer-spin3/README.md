# HEG2D 74-electron unpolarized square cell: transferred patunz Slater-Jastrow-backflow + spin-resolved O(N^2) three-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_SJB(R) * exp( c3 . F_spin3(R) )
```

- `patunz_state.py`: patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
- Base parameters: patunz publishes no checkpoint for N = 74. The 36 base parameters
  `u_par, u_anti, eta_par, eta_anti, p` start from his unpolarized checkpoint
  `checkpoints/square_42_P_21_21_<rs>.npz` at the same r_s. The radial Jastrow `u` and backflow `eta`
  profiles are re-expressed on the larger 74-electron cell by a least-squares fit that keeps their physical
  shape (same value as a function of distance, with the (r - Lc)^3 cutoff moved to the new L/2), and the
  plane-wave Jastrow coefficients `p` are kept. All base terms are periodic and C^2 across the cell boundary.
- `features_spin3.py`: 60 explicit, periodic, smooth, node-safe O(N^2) three-body Jastrow features for the
  unpolarized 2D HEG (square cell): 15 spin-blind `S_{m,w}` followed by 45 spin-resolved `Spp, Saa, Spa`,
  with angular indices `m in {1, 2, 3, 4, 6}` and Gaussian widths `w in {1.2, 2.0, 3.0} r_s`
  (`Spp + Saa + Spa = S_{m,w}` identically). Each feature uses a Gaussian times (1 - r^2/Lc^2)^3 for r < L/2
  and is zero beyond, so it is periodic and C^2 across the cell boundary. The 15 spin-blind coefficients are zero.
- `state.py:build`: the entry point (`jax:state.py:build`).
- Optimization: two iterations of variance-guarded Fubini-Study joint stochastic reconfiguration over the
  base parameters and the 45 active spin-resolved three-body coefficients, on the target instance.

| instance | checkpoint sha256 |
|---|---|
| square_74_P_37_37_30 | 106548bb6dfedff70fe19e678df438927d0600d8d57d15eb87172f8d64be7015 |
| square_74_P_37_37_5 | 22003c1368f7964664a407e5b3fc9ca2b223471fb6fea41db57c45e25e4ebec8 |
