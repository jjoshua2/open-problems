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

## Follow-up: tail-safe variants of J1J2/square_196_P_0.6 (X-j1j2-sq196-06-tailsafe)

Started from `runs/two_0.6_bc11.npz` and `runs/refit_0.6_bc11.npz`. Local library `code/libpair_tail.so` (from `pair_tail.cpp`) adds an optional `TANHCAP`: the polynomial branch `poly` is replaced by `cap * tanh(poly / cap)`. The existing floor `c = tw[6]` samples and measures `sqrt(F^2 + c^2)`. `measure_tail.py` keeps `tw[6]` when a floor is passed, and reports stored/random Hill indices and spike counts. With `TANHCAP` unset and floor 0, the new library matches `libpair.so` to 2.9e-9.

Screening used 32 chains, half stored and half random starts, 60 or 80 samples per chain. Energies are S.S per site, own sampling. Listed value -0.476780.

Seed 22 has one random-start chain (chain 26) frozen for the whole run: acceptance 0, one configuration, host log|det f| = -231.7 versus about -172 on thermalized configurations. It is a near-node of the host that a random start can land on and never leave, and it is not entered from thermalized walkers. Numbers below drop that frozen chain when it is present, and say so.

| Variant | Seed | E/N | vs listed | Hill sqrt-n / 1% | var/N | Note |
|---|---:|---:|---:|---:|---:|---|
| floor c=0.05, POLY 0.85, two | 11 | -0.471275(1250) | above | 1.01 / 2.70 | 0.176 | high-energy outliers, F large |
| floor c=0.05, POLY 0.85, two | 22 | -0.472376 | above | 1.39 / 1.93 | 0.121 | frozen chain dropped |
| floor c=0.10 to 0.40 | 11/22 | about -0.471 to -0.473 | above | < 2 | 0.10-0.18 | same failure |
| POLY 0.70, two | 11 | -0.476896(105) | -116 u (-1.11 SE) | 2.95 / 2.97 | 0.0028 | clean |
| POLY 0.70, two | 22 | -0.476853(105) | -73 u (-0.70 SE) | 2.56 / 2.69 | 0.0029 | frozen chain dropped |
| POLY 0.70, two | 33 | -0.476856(109) | -76 u (-0.70 SE) | 1.80 / 1.79 | 0.0046 | Hill < 2 |
| POLY 0.70, two | 44 | -0.476779(109) | +1 u | 1.94 / 2.19 | 0.0037 | Hill < 2 |
| POLY 0.70 pooled, 4 seeds | | -0.476846(53) | -66 u (-1.24 SE) | 2.23 / 2.20 | 0.0036 | not > 3 SE |
| POLY 0.60, two | 11 | -0.476813(116) | -33 u | 2.62 / 2.37 | 0.0045 | |
| POLY 0.60, two | 22 | -0.476462(162) | above | 2.74 / 2.70 | 0.0042 | frozen dropped |
| POLY 0.50, two | 11 | -0.476261(113) | above | 2.43 / 2.82 | 0.0050 | |
| POLY 0.75, two | 11 | -0.476792(94) | tie | 1.97 / 2.23 | 0.0041 | |
| POLY 0.75, two | 33 | -0.477001(85) | -221 u | 2.45 / 2.35 | 0.0036 | one seed only |
| POLY 0.80, two | 11 | -0.477049(87) | -269 u | 2.42 / 1.94 | 0.0034 | 1% Hill < 2 |
| tanh cap 0.3-1.0 | 11 | -0.4738 to -0.4753 | above | mixed | 0.010-0.017 | loses headroom |
| tanh cap 0.90, POLY 0.85 | 22 | -0.474879(132) | above | 2.02 / 2.46 | 0.0079 | frozen chain dropped; raw mean dominated by it |
| refit, POLY 0.70 | 11 | -0.477043(97) | -263 u | 1.98 / 1.91 | 0.0033 | Hill < 2 |
| refit, POLY 0.70 | 22 | -0.476411(256) | above | 1.35 / 1.67 | 0.0083 | |

No variant kept most of the 290-440 µ/site headroom and had Hill >= 2 on both seeds. The floor sqrt(F^2+c^2) removes the sign of F (about 2% of samples have F < 0) and raises the energy by several m/site. Tanh caps below 1 keep the polynomial positive but also cut the bulk correction, leaving the energy above the listed value. POLY 0.70 is the cleanest tail, but the remaining gain is about 66 µ/site, 1.24 SE pooled, and two of four seeds have Hill < 2. No upstream rehearsal was run, and nothing was packaged or submitted.
