# X-j1j2-sq144-sq256-lef (checkpoint 2026-12-25 22:41 ET)

Research only. Projected d-wave pair state times two exact Lanczos steps, code copied from `research/square-j1j2`. Energies per site, S.S. units.

Rows claimed: J1J2/square_144_P_0.6, square_256_P_0.6, square_196_P_0.6, square_144_P_0.5, square_256_P_0.5, square_144_P_0.48.

## Checks
- All six rows: not solved, verifier supported (`scripts/targets.mjs`, upstream main f021cf7c3).
- square_144_P_0.6: J1 and J2 bond lists equal the v1.14.3 `spin_lattice` lists.
- Host local energy vs v1.14.3 (NetKet connected elements, JAX entry state): max |dE| 9.5e-13 (S.S. total) on 48 configurations. That parity process peaked at 1.73 GB RSS because it loads NetKet. Sampling jobs peaked at 41-146 MB.

## J1J2/square_144_P_0.6 (listed -0.47715)
- Trained pair state, measured host -0.473160(147).
- Two Lanczos steps, reweighted: -0.477247(77), held-out -0.477094, t 0.5602, s 0.0633.
- Direct seed 11: -0.477167(76). Direct seed 22: -0.477310(59).
- Combined inverse-variance: -0.477256(47), 0.000106 below listed, 2.28 SE. Not more than 3 SE below, so not packaged and op_verify was not run.

## J1J2/square_144_P_0.5 (listed -0.496989)
- Trained pair state, measured host -0.488450(194). Training was still dropping at step 160.
- Two Lanczos steps, reweighted: -0.493292(351), held-out -0.493169. About 0.0037 above listed. Direct seeds not run.

## J1J2/square_256_P_0.6 (listed -0.47656)
- First 160 training steps: measured host -0.469588(156).
- Continuation still running; step 60 of the continuation is -0.47260.

No row is more than 3 SE below its listed value. No PR opened.
