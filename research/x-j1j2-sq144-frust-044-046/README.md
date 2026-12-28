# X-j1j2-sq144-frust-044-046: Frustrated 12x12 Periodic J1-J2 (J2 = 0.44, 0.46)

CPU VMC study of projected singlet BCS pair states + exact two-step Lanczos (`POLY`-scaled polynomial branch) and joint SR optimization (`refit2.py`) on the untouched, unclaimed rows `J1J2/square_144_P_0.44` and `J1J2/square_144_P_0.46`. Code copied from `hubbard-x-j1j2-sq100-frust-20261228` (`research/x-j1j2-sq100-frust/code`).

## Key findings
- **Boundary condition on L=12 (L = 0 mod 4):** the antiperiodic-in-y closed shell `bc=1,-1` beats the periodic `bc=1,1` host by ~7.1 m/site (0.44: -0.509974 vs -0.502898; 0.46: -0.504650 vs -0.497785), and stays better after two Lanczos steps.
- **Operator cross-check against research-stable 2.6** (`/workspace/hubbard/verifier-rs26`): exact 576-bond match (288 J1 + 288 J2) on both rows; host local energy agreement 9.7e-13 (0.44) and 2.0e-12 (0.46), S.S total.
- **Direct two-seed measurements** (`POLY=0.85`, 400 x 32 = 12,800 samples/seed, half stored + half random starts), S.S per site:

| Row | Listed | Seed 11 | Seed 22 | Pooled (inverse-variance) | Diff vs listed | Hill (s11 / s22) |
|---|---:|---:|---:|---:|---:|---:|
| `square_144_P_0.44` | -0.51225 | -0.512076(24) | -0.512098(31) | -0.512084(19) | +165.8 µ (+8.73 SE) | 2.27 / 2.52 |
| `square_144_P_0.46` | -0.50697 | -0.506571(131) | -0.506647(36) | -0.506642(35) | +328.3 µ (+9.46 SE) | 1.54 / 2.01 |

Both rows are resolved above the listed CNN values. Nothing was packaged and `op_verify.py score` was not run.

## Reproduce
```
cd code
python fit.py sq-12x12-0.44 ../runs/fit_0.44_bc1-1.npz init=bcs sup=1x1 sym=1 bc=1,-1 steps=150 S=3000 chains=32 seed=42 log=50
python two.py sq-12x12-0.44 ../runs/fit_0.44_bc1-1.npz ../runs/two_0.44_bc1-1.npz 250 64
python refit2.py ../runs/two_0.44_bc1-1.npz ../runs/refit_0.44_bc1-1.npz sup=1x1 bc=1,-1 sym=1 steps=15 S=1024 chains=32
POLY=0.85 python measure_poly.py ../runs/refit_0.44_bc1-1.npz 400 11 32 ../runs/meas_refit0.44_p85_s11.npy
python check_bonds144.py; python verify_rs26_check144.py
```
