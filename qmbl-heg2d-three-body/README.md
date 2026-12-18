# HEG2D: patunz Slater-Jastrow-backflow + explicit three-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

```
psi(R) = psi_patunz(R) * exp( sum_a c3[a] S_a(R) )
```

- `patunz_state.py`: patunz's Slater-Jastrow-backflow state, copied unchanged from
  https://github.com/patunz/qmbl-heg2d at commit 7ea9812f993ef36a26f9329a588ad6525f91a86e (Apache-2.0).
  The 36 base parameters `u_par, u_anti, eta_par, eta_anti, p` in each `states/<instance>/params.npz`
  are byte-for-byte patunz's checkpoint `checkpoints/<instance>.npz`:
  - `square_21_P_21_0_30`: patunz sha256 `1f7bdffceda8bf90124aba2f733fda4ced913c6c9449da0d9e0c9f104e10d65d`
  - `square_21_P_21_0_40`: patunz sha256 `7691f40509fdb0cc97fc38f7ab3bba83d26fee7f942179ff95cecbb632f685bd`
  - `square_37_P_37_0_30`: patunz sha256 `8acea1fd0e7e4213c3210c9d869f80931982b05c654927a21fbfac93d2164e6a`
  - `square_26_P_13_13_20`: patunz sha256 `c998f5480bc93d0abc57e3eb9e6f4b6b1f0340e90a63ae0914dcdd32aac88e84`
- `features3.py`: 18 explicit, periodic, smooth three-body Jastrow features (O(N^2) to evaluate),
  `S_{m,w} = -(1/N) sum_i [ |Z_i^{m,w}|^2 - sum_{j!=i} g_w(r_ij)^2 (r_ij/w)^{2m} ]`,
  `Z_i^{m,w} = sum_{j!=i} g_w(r_ij) ((x_ij + i y_ij)/w)^m`,
  `g_w(r) = exp(-r^2/(2 w^2)) (1 - r^2/Lc^2)^3` (r < Lc = L/2), w in {1.2, 2.0, 3.0} r_s, m in {0, 1, 2, 3, 4, 6}.
- `state.py:build`: the entry point; it multiplies the two.

For each instance, the 15 coefficients with m >= 1 were fitted by correlated reweighting on
samples of patunz's state (the three m = 0 coefficients are zero); patunz's own parameters were not changed.
The m = 0 terms are left out because with them the state failed the compression test.

Licence: Apache-2.0 (see LICENSE), as for patunz's code and checkpoint.
- `states/square_42_P_21_21_30/`: HEG2D/square_42_P_21_21_30 (15 m>=1 three-body coefficients, sha256 ef32fec68aa487d6797b8bd24b10ef4f9d0f4612e1eb37866270b324b488b98b)
