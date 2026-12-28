# X-j1j2-sq100-frust-cpu: Frustrated 10x10 Periodic J1-J2 (J2 = 0.44, 0.46, 0.48, 0.6)

CPU VMC study of projected singlet BCS pair states + exact two-step Lanczos (`POLY`-scaled polynomial branch) and joint SR optimization (`refit2.py`) on the four unclaimed frustrated 10x10 periodic J1-J2 rows.

## Key findings
- **Boundary condition effect on L=10 (L = 2 mod 4):** Switching from C4-breaking `bc=1,-1` to C4-symmetric closed-shell `bc=1,1` lowered bare BCS host energies by 546–1,241 µ/site across all four rows.
- **Alternative J2=0.6 hosts:** `plaq+` (-0.4633), `plaq-` (-0.4659), collinear stripe (-0.4638), `bcs2` (-0.3943), and `sup=2x2` (`sym=1` -0.4728, `sym=0` -0.4726) did not beat `bc=1,1` BCS (-0.4730).
- **Operator cross-check against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`):** Exact 400-bond match (200 J1 + 200 J2) on all four rows; host local energy agreement between C++ `libpair.so` and `verifier-rs26` `spin_lattice` is 2.6e-13 to 1.9e-12 (S.S total).
- **Direct two-seed measurements (400 x 32 = 12,800 samples/seed, half stored + half random starts):**

| Row | Listed (S.S/site) | Seed 11 | Seed 22 | Pooled | Diff vs listed | Hill (s11 / s22) |
|---|---:|---:|---:|---:|---:|---:|
| `square_100_P_0.44` (POLY=1.0) | -0.512730 | -0.512709(79) | -0.512785(37) | -0.512771(34) | -41.3 µ (-1.23 SE) | 1.41 / 1.75 |
| `square_100_P_0.44` (POLY=0.85) | -0.512730 | -0.512669(29) | -0.512691(31) | -0.512679(21) | +50.7 µ (+2.40 SE) | 2.25 / 2.53 |
| `square_100_P_0.46` (POLY=0.85) | -0.507440 | -0.507389(31) | -0.507432(26) | -0.507414(20) | +25.8 µ (+1.29 SE) | 1.93 / 2.16 |
| `square_100_P_0.48` (POLY=0.85) | -0.502310 | -0.502311(20) | -0.502284(26) | -0.502301(16) | +9.0 µ (+0.57 SE) | 2.23 / 2.07 |
| `square_100_P_0.6` (POLY=0.85) | -0.478390 | -0.478385(78) | -0.478452(66) | -0.478424(50) | -34.0 µ (-0.68 SE) | 1.65 / 2.05 |

None of the four rows clears the >3 SE record gate with Hill >= 2; nothing was packaged for submission and `op_verify.py score` was not queued.
