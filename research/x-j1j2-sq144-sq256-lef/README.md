# X-j1j2-sq144-sq256-lef (checkpoint 2026-12-25 22:29 ET)

Research only. Projected d-wave pair state times two exact Lanczos steps, code copied from `research/square-j1j2`.

Rows: J1J2/square_144_P_0.6, square_256_P_0.6, square_196_P_0.6, square_144_P_0.5, square_256_P_0.5, square_144_P_0.48.

## Checks
- All six rows: not solved, verifier supported (`scripts/targets.mjs`, upstream main f021cf7c3).
- square_144_P_0.6: J1 and J2 bond lists equal the v1.14.3 `spin_lattice` lists.
- Host local energy vs v1.14.3 (NetKet connected elements, JAX entry state, k = 1e9): max |dE| 9.5e-13 (S.S. total) on 48 configurations. The parity process peaked at 1.73 GB RSS because it loads NetKet; the sampling jobs stay near 40-150 MB.

## J1J2/square_144_P_0.6 (listed -0.47715 per site)
- Trained pair state, measured host -0.473160(147).
- Two Lanczos steps, reweighted: -0.477247(77), held-out -0.477094, t 0.5602, s 0.0633.
- Direct seed 11 still running at this checkpoint.
