# HEG2D: patunz Slater-Jastrow-backflow + explicit three-body Jastrow (r_s = 10 sweep)

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_patunz(R) * exp( sum_a c3[a] S_a(R) )
```

- `patunz_state.py`: patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in each `states/<instance>/params.npz`
  are byte-for-byte patunz's checkpoint `checkpoints/<instance>.npz`:
  - `square_26_P_13_13_10`: patunz sha256 `d669e008ffd7c2a4a6e4773dfcd762a9849e149860dc8d1190f033b2506cf56d`
- `features3.py`: explicit, periodic, smooth three-body Jastrow features (O(N^2) to evaluate),
  `S_{m,w} = -(1/N) sum_i [ |Z_i^{m,w}|^2 - sum_{j!=i} g_w(r_ij)^2 (r_ij/w)^{2m} ]`,
  `Z_i^{m,w} = sum_{j!=i} g_w(r_ij) ((x_ij + i y_ij)/w)^m`,
  `g_w(r) = exp(-r^2/(2 w^2)) (1 - r^2/Lc^2)^3` (r < Lc = L/2), w in {1.2, 2.0, 3.0} r_s.
- `state.py:build`: the entry point; it multiplies the two. `c3` holds the 15 coefficients with
  m in {1, 2, 3, 4, 6}, ordered by width then m. The scalar m = 0 terms are not used.

For each instance, the 15 coefficients were fitted by correlated reweighting (kinetic-ridge fit with a
2-fold chain split for the ridge choice) on samples of patunz's state; patunz's own parameters were not changed.
The m = 0 terms are left out because in earlier tests they made compressed starts stay trapped.

Licence: Apache-2.0 (see LICENSE), as for patunz's code and checkpoint.
- `states/square_26_P_13_13_10/`: HEG2D/square_26_P_13_13_10 (15 m>=1 three-body coefficients, sha256 8de8a27358202581aeac0efa9f4b53bc9238b5916416eea622f0d55357c76937)
