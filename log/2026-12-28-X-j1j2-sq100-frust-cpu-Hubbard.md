---
item: X-j1j2-sq100-frust-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
effort: medium
kind: refit
core_hours: 1.5
gain: none
date: 2026-12-28
system: J1J2/square_100_P_0.44, J1J2/square_100_P_0.46, J1J2/square_100_P_0.48, J1J2/square_100_P_0.6
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-j1j2-sq100-frust-20261228
commit: 1463ba3ce25d5a2794a92d1657adbf4f2599c8eb
pr: none
---

**What I tried:** Projected singlet BCS pair states with exact two-step Lanczos (`POLY`-scaled polynomial branch, `pair.cpp` / `two.py` / `measure_poly.py`) and joint stochastic reconfiguration of both the pair table and Lanczos factor parameters (`refit2.py`, 52 pair + 5 factor parameters, peak RSS 358 MB) on the four unclaimed, untouched frustrated 10x10 periodic J1-J2 rows: `J1J2/square_100_P_0.44`, `0.46`, `0.48`, and `0.6`. Compared `bc=1,-1` vs C4-symmetric closed-shell `bc=1,1` (critical on `L=10 = 2 mod 4`), plus `sup=2x2` (`sym=1` and `sym=0`), `plaq+`, `plaq-`, `bcs2`, and collinear stripe hosts on `J2=0.6`. Verified exact bond lists (200 J1 + 200 J2) and host local energies against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`, `qrec_verify.hamiltonians.spin_lattice`).

**Result** (own sampling, per site in S.S units; direct measurements use 400 x 32 = 12,800 samples per seed, half stored + half random starts):

1. **Boundary condition effect on `L=10` (`sup=1x1`, `sym=1`, 150 SR steps, `S=3000`):** switching from `bc=1,-1` to C4-symmetric closed-shell `bc=1,1` lowered bare BCS host energies by 546–1,241 µ/site across all four rows (`0.44`: -0.510139 -> -0.510915; `0.46`: -0.505049 -> -0.505595; `0.48`: -0.499268 -> -0.500509; `0.6`: -0.472338 -> -0.473009). Alternative `J2=0.6` hosts were higher or no better: `bcs2` -0.394267, `plaq+` -0.463275, `plaq-` -0.465877, collinear stripe -0.463795, `sup=2x2 sym=1` -0.472764 (two-step -0.478020), `sup=2x2 sym=0` -0.472567.
2. **Exact two-step Lanczos (`two.py`, 250 x 64 reweighted) on `bc=1,1` hosts:**
   - `0.44`: -0.512716(27) (held-out -0.512711) vs listed -0.512730
   - `0.46`: -0.507410(24) (held-out -0.507408) vs listed -0.507440
   - `0.48`: -0.502285(21) (held-out -0.502281) vs listed -0.502310
   - `0.6`: -0.478266(59) (held-out -0.478260) vs listed -0.478390
3. **Joint `refit2.py` (15 steps, `S=1024`, `chains=32`) direct two-seed measurements:**

| Row | Listed (S.S/site) | POLY | Seed 11 | Seed 22 | Pooled | Diff vs listed | Hill (s11 / s22) | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `square_100_P_0.44` | -0.512730 (CNN) | 1.0 | -0.512709(79) | -0.512785(37) | -0.512771(34) | -41.3 µ (-1.23 SE) | 1.41 / 1.75 | inside error bars, Hill < 2 |
| `square_100_P_0.44` | -0.512730 (CNN) | 0.85 | -0.512669(29) | -0.512691(31) | -0.512679(21) | +50.7 µ (+2.40 SE) | 2.25 / 2.53 | above listed |
| `square_100_P_0.46` | -0.507440 (CNN1) | 0.85 | -0.507389(31) | -0.507432(26) | -0.507414(20) | +25.8 µ (+1.29 SE) | 1.93 / 2.16 | tie / above listed |
| `square_100_P_0.48` | -0.502310 (CNN1) | 0.85 | -0.502311(20) | -0.502284(26) | -0.502301(16) | +9.0 µ (+0.57 SE) | 2.23 / 2.07 | exact tie |
| `square_100_P_0.6` | -0.478390 (CNN1) | 0.85 | -0.478385(78) | -0.478452(66) | -0.478424(50) | -34.0 µ (-0.68 SE) | 1.65 / 2.05 | tie / inside error bars |

A 15-step continuation of `refit2.py` on `J2=0.6` (`S=1536`) with both `sup=1x1` (last-5 -0.478306) and `sup=2x2` (last-5 -0.478244) plateaued near the listed value without clearing it.

**Checks that failed or were skipped:** Bond lists on all four rows match `research-stable 2.6` (`verifier-rs26`) `spin_lattice` exactly (200 J1 + 200 J2 = 400 bonds); max `|E_L_host(C++) - E_L_host(rs26)|` over tested configurations is `2.63e-13` (0.44), `1.36e-12` (0.46), `4.33e-13` (0.48), and `1.87e-12` (0.6) in S.S total, with all JAX `state.py` amplitudes finite. Because no row cleared the >3 SE record gate with Hill >= 2, no submission entry was packaged and `op_verify.py score` was not queued.

**Why it worked or failed, if known:** On 10x10 periodic squares, the listed CNN/CNN1 variational energies are tightly converged — unlike 14x14–18x18 where the same BCS + two-step Lanczos family beats listed values by 6–8 SE. Using closed-shell `bc=1,1` and joint `refit2.py` brings 0.44, 0.46, 0.48, and 0.6 right onto the listed values (within 9–51 µ/site), matching the earlier 10x10 ties at 0.45 and 0.55 (`X-j1j2-tri100-sq100-vmc`) and miss at 0.4 (`X-j1j2-square100-04-approved-muse`). At `POLY=1.0` (0.44) nodal poles depress Hill below 2; reducing `POLY` to 0.85 restores Hill >= 2.2 at a ~90 µ/site energy cost.

**Worth retrying under other conditions?** Not with plain projected BCS + two Lanczos steps on 10x10. Beating CNN/CNN1 on 10x10 in the frustrated regime requires a stronger host (e.g. spin-projected / multi-determinant / Jastrow-backflow or neural-network host).

**Does it replace anything?** No.
