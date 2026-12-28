# X-j1j2-sq64-lowj2-cpu: periodic 8x8 J1-J2 at J2 = 0.1, 0.2, 0.3

CPU VMC with projected d-wave BCS pair states, exact two-step Lanczos (POLY-scaled polynomial branch) and joint SR refit (`refit2.py`), reusing `research/x-j1j2-sq100-frust/code` from `hubbard-x-j1j2-sq100-frust-20261228`.

## Host boundary conditions (bare BCS, 150 SR steps, sup=1x1, sym=1)

| J2 | bc=-1,-1 (antiperiodic) | bc=1,1 (periodic) |
|---|---:|---:|
| 0.1 | -0.609785(635) | -0.568556(614) |
| 0.2 | -0.579843(383) | -0.544827(534) |
| 0.3 | -0.551499(353) | -0.521187(291) |

L = 8 = 0 mod 4, so the closed shell needs antiperiodic boundaries in both directions. `sup=2x2` hosts match `sup=1x1` (0.1: -0.609788, 0.3: -0.551911).

## Two-step Lanczos on the antiperiodic hosts (reweighted, 250 x 64)

| J2 | host | one step | two steps | held-out |
|---|---:|---:|---:|---:|
| 0.1 | -0.610285 | -0.624145 | -0.629811(145) | -0.629797 |
| 0.2 | -0.580739 | -0.589304 | -0.592378(85) | -0.592362 |
| 0.3 | -0.551960 | -0.555692 | -0.557304(79) | -0.557296 |

Joint refit (15 steps, S=1024, 32 chains, POLY=0.85) last-5: 0.1 -0.630128, 0.2 -0.592384, 0.3 -0.557412.

## Direct two-seed measurements (32 chains x 400 = 12,800 samples per seed, chain-blocked SE)

| Row | Listed | POLY | Seed 11 | Seed 22 | Pooled | Diff vs listed |
|---|---:|---:|---:|---:|---:|---:|
| square_64_P_0.1 | -0.633093 | 0.85 | -0.629778(149) | -0.629442(252) | -0.629691(128) | +3402 u/site (+26.5 SE) |
| square_64_P_0.2 | -0.594508 | 0.85 | -0.592798(126) | -0.592665(170) | -0.592751(101) | +1757 u/site (+17.4 SE) |
| square_64_P_0.3 | -0.558295 | 0.85 | -0.557410(56) | -0.557411(69) | -0.557410(43) | +885 u/site (+20.3 SE) |
| square_64_P_0.1 | -0.633093 | 1.0 | -0.629339(542) | -0.628568(1642) | -0.629263(515) | +3830 u/site (+7.4 SE), Hill 1.77/1.41 |
| square_64_P_0.2 | -0.594508 | 1.0 | -0.592467(97) | -0.592789(205) | -0.592526(88) | +1982 u/site (+22.6 SE) |
| square_64_P_0.3 | -0.558295 | 1.0 | -0.557541(67) | -0.557431(67) | -0.557486(47) | +809 u/site (+17.1 SE) |

Hill (sqrt n) at POLY=0.85: 0.1 3.45/2.89, 0.2 3.45/2.17, 0.3 2.92/2.59.

## Checks against research-stable 2.6 (`/workspace/hubbard/verifier-rs26` @ 4014328, read-only)

- Bonds (`bondcheck64.py`): 128 J1 + 128 J2 bonds, identical to rs2.6 `spin_lattice`, on all three rows.
- Host local energy (`verify_rs26_check64.py`): max |E_L_host(C++) - E_L_host(rs2.6 bonds)| = 3.62e-12, 3.55e-13, 3.48e-13 (S.S total); JAX amplitudes finite.
- Full POLY=0.85 state local energy (`psi_le_check64.py`, 8 configs each): max |E_L(C++ factor) - E_L(JAX state.py on rs2.6 bonds)| = 3.30e-12, 8.60e-13, 5.54e-13.

All three rows are resolved above the listed 2026 VMC values. Nothing packaged, no verifier score queued, no PR.
