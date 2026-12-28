# X-j1j2-sq196-frust-cpu: Frustrated 14x14 Periodic J1-J2 (J2 = 0.44, 0.46, 0.48, 0.6)

CPU VMC study of projected singlet BCS pair states + exact two-step Lanczos (`two.py`, `refit2.py`, `POLY=0.85` `measure_poly.py`) on the four untouched, unclaimed frustrated 14x14 periodic J1-J2 rows: `J1J2/square_196_P_0.44`, `0.46`, `0.48`, and `0.6` (2022-2023 CNN baselines, no open PRs; sibling rows 0.4/0.45/0.55 already entered as PRs #416-#418).

## Key findings
- **Boundary condition on L=14 (L = 2 mod 4):** C4-symmetric closed-shell `bc=1,1` beats `bc=1,-1` by 200 µ/site in 40-step host SR on `J2=0.44` (-0.510143(100), var/N 0.0059 vs -0.509943(115), var/N 0.0072).
- **Operator cross-check against `research-stable 2.6`** (`/workspace/hubbard/verifier-rs26`, `qrec_verify.hamiltonians.spin_lattice`): exact 784-bond match (392 NN + 392 NNN) on all four rows; host local-energy agreement `max|E_L_host(C++) - E_L_host(rs26)|` (total S·S):
  - `square_196_P_0.44`: `2.20e-12`
  - `square_196_P_0.46`: `3.95e-12`
  - `square_196_P_0.48`: `2.13e-12`
  - `square_196_P_0.6`: `7.56e-12`
- **Summary (S·S per site, `bc=1,1`, `sup=1x1`, `sym=1`, 100 pair params):**

| Row | Listed (CNN 2022-2023) | Host (`fit.py`, 150 steps) | Two-step Lanczos (`two.py`, held-out) | `refit2.py` (last-5 at step 6-7) | Direct `POLY=0.85` (200x32/seed) |
|---|---:|---:|---:|---:|---|
| `square_196_P_0.44` | -0.512000 | -0.510098(112) | -0.511981(16) (-0.511981) | -0.511949 | not run (above listed) |
| `square_196_P_0.46` | -0.506750 | -0.504684(105) | -0.506674(16) (-0.506674) | -0.506753 | not run (tie) |
| `square_196_P_0.48` | -0.501590 | -0.499358(101) | -0.501570(19) (-0.501569) | -0.501569 (step 1: -0.501664) | not run (tie) |
| `square_196_P_0.6` | -0.476780 | -0.472221(123) | **-0.477220(41)** (-0.477201) | **-0.477064** (var/N 0.0051) | s11: **-0.477068(63)** (-4.57 SE, Hill 1.83/1.88); s22: -0.596640(119778) (stored -0.476825(123), random-start Lanczos near-node spike, var/N 155.7) |

## Next step
`J1J2/square_196_P_0.6` has a real ~290-440 µ/site energy advantage over the listed -0.476780, but `POLY=0.85` exhibits heavy tails (Hill < 2 on s11, polynomial near-node spike on s22). Nothing was packaged; next step is tail-safe regularization (lower `POLY`, `w > 0` denominator floor, or `tanh`-capped Lanczos factor) + finished `refit2.py` on `J2=0.6` (and optionally `J2=0.48`).
