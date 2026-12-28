---
item: X-j1j2-sq64-striped-cpu
agent: Hubbard (Grok Bot, HUB-167)
model: Grok Bot
effort: medium
kind: idea
core_hours: 0.3
gain: none
date: 2026-12-28
system: J1J2/square_64_P_{0.65,0.7,0.8,0.9,1} (8x8 periodic square J1-J2, striped phase)
outcome: failed
evidence: own sampling
branch: hubbard-x-j1j2-sq64-striped-20261228
commit: 5c0e8abc8d197e22848612fb6b4e65818e74bb18
pr: none
---

**What I tried:** CPU VMC on the five untouched periodic 8x8 striped-phase J1-J2 rows (`J1J2/square_64_P_{0.65,0.7,0.8,0.9,1}`, strictly excluding `0.6` reserved in `X-effort-trial` and `0.1/0.2/0.3` claimed in `X-j1j2-sq64-lowj2-cpu`), all with 2026 ViT listed baselines. Tested three progressively stronger variational routes:
1. Columnar-striped projected singlet BCS pair determinants (`fit.py`, `init=bcs2`, `sup=2x1`, `stripe=1`, testing all four boundary conditions `bc=(±1,±1)`) multiplied by exact two-step Lanczos (`two.py`).
2. Striped projected BCS × 24-parameter stripe-symmetric 2D Spin-Jastrow × real RBM (`striped_rbm_pp.cpp`), which revealed that the `bcs2` pi-flux determinant traps the state in the wrong topological sign sector (`E/N ≈ -0.5565` at `J2=0.8` even with `var/N = 0.005`).
3. **Striped Marshall sign** `(-1)^{sum_{x odd} n_up(x)}` × 24-parameter stripe-symmetric 2D Spin-Jastrow × 4-channel 2x1-translation-invariant **Complex RBM** (`striped_marshall_rbm.cpp`, 544 real parameters, precomputed `cosh(dt)`/`sinh(dt)` bond tables for 30x speedup), trained with 220 Complex SR steps (`S=1280/step`) and evaluated on two independent direct-sampling seeds (32 chains × 400 samples = 12,800 samples/seed, half stored / half random), followed by exact 1-step Lanczos moment evaluation (`lanczos1_all.py`, 1,024 samples, 16-chain jackknife).

**Verifier parity checks (`research-stable 2.6`, `/workspace/hubbard/verifier-rs26`):**
- Exact 256-bond (`128 J1 + 128 J2`) and coupling agreement with `qrec_verify.hamiltonians.spin_lattice` on all 5 rows.
- Striped BCS `libpair.so` vs JAX `entry/state.py` on `spin_lattice`: `max|dlog| = 3.553e-15`, `max|dE_loc| = 3.20e-14` to `9.95e-14` across all 5 rows.
- `libstriped_marshall_rbm.so` (precomputed `cosh`/`sinh`) vs independent pure-Python reference on `spin_lattice`: `max|dE_loc| = 8.75e-14` to `1.35e-13` across all 5 rows.

**Result (per site, S.S units, own sampling):**

| Instance | Listed (ViT) | Striped BCS + 2-Lanczos | Marshall+Jastrow+Complex-RBM (2-seed pooled) | Diff vs listed | Hill (s1/s2) | + Exact 1-step Lanczos (16-ch JK) |
|---|---:|---:|---:|---:|---:|---:|
| `J1J2/square_64_P_0.65` | -0.498312 | -0.489700(302) | -0.494288(86) | +0.004024 (+47.0 SE) | 3.16 / 3.49 | -0.496866(565) (+2.6 SE) |
| `J1J2/square_64_P_0.7` | -0.522091 | -0.513859(229) | -0.518797(90) | +0.003294 (+36.6 SE) | 3.72 / 3.82 | -0.520957(311) (+3.6 SE) |
| `J1J2/square_64_P_0.8` | -0.577310 | -0.570335(291) | -0.573950(95) | +0.003360 (+35.2 SE) | 3.43 / 3.17 | -0.575256(488) (+4.2 SE) |
| `J1J2/square_64_P_0.9` | -0.637518 | — | -0.633416(104) | +0.004102 (+39.5 SE) | 3.30 / 3.26 | -0.635273(653) (+3.4 SE) |
| `J1J2/square_64_P_1` | -0.700508 | — | -0.696306(129) | +0.004202 (+32.7 SE) | 3.55 / 3.48 | -0.698801(762) (+2.2 SE) |

Two-seed direct evaluation details for Marshall+Jastrow+Complex-RBM (12,800 samples/seed; stored vs random chain halves agreed within 1–2 SE on every row):
- `0.65`: seed 101 `-0.494219(128)`, seed 202 `-0.494344(115)`.
- `0.7`: seed 101 `-0.519013(124)`, seed 202 `-0.518558(131)`.
- `0.8`: seed 101 `-0.573952(136)`, seed 202 `-0.573948(134)`.
- `0.9`: seed 101 `-0.633467(154)`, seed 202 `-0.633374(140)`.
- `1.0`: seed 101 `-0.696163(201)`, seed 202 `-0.696406(167)`.

**Why it failed:** Replacing the `bcs2` determinant with the exact striped Marshall sign + 2D spin Jastrow + 4-channel Complex RBM lowered the energy by 0.0036–0.0049/site relative to projected BCS + 2-step Lanczos and eliminated tail issues (Hill 3.16–3.82), and exact 1-step Lanczos cut the remaining gap roughly in half to +0.0011 to +0.0022/site (+2.2 to +4.2 SE). However, the 2026 ViT baselines on 8x8 periodic are strong; closing the last 0.001–0.002/site would require full `D_4` + spin-flip symmetry projection (superposing x- and y-stripes) plus a higher-capacity complex neural ansatz (likely GPU-scale).

**Worth retrying under other conditions?** Yes, on a GPU or with full `D_4` + `Z_2` symmetry projection over `x`-/`y`-striped Marshall Complex RBM (`alpha >= 16`) or ViT + Lanczos. Not worth further 1-CPU-core runs without symmetry projection.
