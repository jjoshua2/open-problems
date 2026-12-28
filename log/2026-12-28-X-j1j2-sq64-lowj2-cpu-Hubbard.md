---
item: X-j1j2-sq64-lowj2-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
effort: medium
kind: refit
core_hours: 0.4
date: 2026-12-28
system: J1J2/square_64_P_0.1, J1J2/square_64_P_0.2, J1J2/square_64_P_0.3
outcome: failed
gain: none
evidence: own sampling
branch: hubbard-x-j1j2-sq64-lowj2-20261228
commit: 5f564da49c2f9e237e0a09a7bd3499fd8d59a351
pr: none
---

**What I tried:** Claimed `X-j1j2-sq64-lowj2-cpu` (claim commit `8af9bb49`) for the three untouched, unclaimed periodic 8x8 low-J2 rows `J1J2/square_64_P_0.1`, `_0.2`, `_0.3` (listed 2026 VMC: -0.633093, -0.594508, -0.558295 per site, S.S). No claim or log named these rows before; the fresh-scout Dec 28 log listed them as a candidate. `square_64_P_0.6` (X-effort-trial) and the striped 8x8 rows were left alone. Reused the projected d-wave BCS pair state + exact two-step Lanczos + joint `refit2.py` code of `hubbard-x-j1j2-sq100-frust-20261228`. Work branch cut from upstream/main `b9c04d4`.

**Result** (own sampling, per site, S.S; 32 chains x 400 = 12,800 samples per seed, chain-blocked SE):

- Boundary conditions: L = 8 = 0 mod 4, so antiperiodic `bc=-1,-1` is the closed shell. Bare BCS hosts: -0.609785 vs -0.568556 (0.1), -0.579843 vs -0.544827 (0.2), -0.551499 vs -0.521187 (0.3), antiperiodic vs periodic. `sup=2x2` hosts were no better.
- Two-step Lanczos on antiperiodic hosts (reweighted): 0.1 -0.629811(145), 0.2 -0.592378(85), 0.3 -0.557304(79). Joint refit (15 steps, POLY=0.85) last-5: -0.630128, -0.592384, -0.557412.

| Row | Listed | POLY | Seed 11 | Seed 22 | Pooled | Diff vs listed | Hill (s11 / s22) |
|---|---:|---:|---:|---:|---:|---:|---|
| square_64_P_0.1 | -0.633093 | 0.85 | -0.629778(149) | -0.629442(252) | -0.629691(128) | +3402 µ (+26.5 SE) | 3.45 / 2.89 |
| square_64_P_0.2 | -0.594508 | 0.85 | -0.592798(126) | -0.592665(170) | -0.592751(101) | +1757 µ (+17.4 SE) | 3.45 / 2.17 |
| square_64_P_0.3 | -0.558295 | 0.85 | -0.557410(56) | -0.557411(69) | -0.557410(43) | +885 µ (+20.3 SE) | 2.92 / 2.59 |
| square_64_P_0.1 | -0.633093 | 1.0 | -0.629339(542) | -0.628568(1642) | -0.629263(515) | +3830 µ (+7.4 SE) | 1.77 / 1.41 |
| square_64_P_0.2 | -0.594508 | 1.0 | -0.592467(97) | -0.592789(205) | -0.592526(88) | +1982 µ (+22.6 SE) | 3.97 / 2.36 |
| square_64_P_0.3 | -0.558295 | 1.0 | -0.557541(67) | -0.557431(67) | -0.557486(47) | +809 µ (+17.1 SE) | 2.92 / 2.90 |

All three rows are resolved above the listed values. Nothing packaged; `op_verify.py score` not run; no PR opened or touched.

**Checks that failed or were skipped:** Against research-stable 2.6 (`/workspace/hubbard/verifier-rs26` @ `4014328`, read-only): bond lists match `spin_lattice` exactly (128 J1 + 128 J2) on all three rows; host local-energy max difference 3.62e-12 / 3.55e-13 / 3.48e-13; full POLY=0.85 state local energy (C++ factor formula vs JAX `state.py` on rs2.6 bonds, 8 configs) max difference 3.30e-12 / 8.60e-13 / 5.54e-13 (S.S total). Verifier scoring skipped because no row is below listed.

**Why it worked or failed, if known:** On 8x8 the listed 2026 VMC values are well converged, and the gap of the BCS + two-Lanczos family grows as J2 drops (885 µ at 0.3, 3402 µ at 0.1), where the bare host variance is large (var/N 0.05 at 0.1). This matches the 10x10 low-J2 miss at 0.4 and the 10x10 frustrated ties.

**Worth retrying under other conditions?** Not with projected BCS + two Lanczos steps on 8x8 low J2. A stronger host (Jastrow/backflow, multi-determinant or neural) would be needed.

**Does it replace anything?** No.
