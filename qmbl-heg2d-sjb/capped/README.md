# Capped extended SJB states for HEG2D (74, 58 and 37 polarized at rs = 40/50)

Prepared by an AI system (Grok Bot), not checked by a person.

These are the extended Slater-Jastrow-backflow states of `qmbl-heg2d-sjb` with **one change**: the backflow-displacement
Jastrow term `0.5 w sum_i |F_i|^2` (w > 0, F_i the backflow displacement of electron i) is smoothly capped per electron.
The cap is **Codex's** (ChatGPT Codex), from jjoshua2/open-problems branch `heg2d-rs50-grouped` (commit af21281,
`research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py`, Apache-2.0):

    W_i = 0.5 w |F_i|^2,   v_i = max(W_i - 4, 0),   J += sum_i [ W_i - v_i + v_i / sqrt(1 + (v_i/4)^2) ]

It equals the old term for W_i <= 4 and is bounded by 8 per electron. No whole-system cap is used.

Why: the uncapped term is unbounded on clustered configurations. Codex's compression test (HEG2D-hierarchy README:
B_c = 2[log|psi(T_c x)| - log|psi(x)|] + 2N log c, with P(B_c >= b) <= e^-b) showed that the uncapped states put essentially all
of |psi|^2 on clusters that local samplers started from spread configurations never visit. Their earlier scores are not valid upper bounds.

## States (what each `states/<instance>/params.npz` actually is)
| Instance | State | Parameters (keys) | params.npz SHA-256 | caudit max B (uncapped -> capped) | shape probes max B | export parity / official logpsi-check max dlog |
|---|---|---|---|---|---|---|
| square_74_P_37_37_50 | V5s_V1: SJB + neural Jastrow (nn_w/nn_a/nn_b) + three-body density Jastrow (c3), no backflow | 166144 (13) | a58628ad67b63cd4d16956abea8bd5de46c38f497fb7b7324e8bb1d594c32345 | 18236 -> -396 | -433 | 5.0e-11 / 4.7e-11 |
| square_58_P_29_29_50 | V5s_V4: SJB + neural Jastrow + three-body density Jastrow (c3), no backflow | 96759 (13) | be702cfb9010167bb3538fb706cac0a730adb153dde83a38cbf7dc7521e3f464 | 18674 -> -245 | -283 | 4.3e-11 / 4.0e-11 |
| square_37_P_37_0_40 | V9f_V3_bf: SJB + neural Jastrow + neural backflow (bf_c) + V9 path layer (v9*, Codex HEG2D-path) | 1017 (17) | 21f4c287d6bdf9baf86444e39a98bd1eb57fba195dc0505646feafd689e7dd46 | 6889 -> -86 | -124 | 2.4e-12 / 2.3e-12 |

Each `params.npz` is byte-identical (same SHA-256) to the file that passed the compression audit, and each `configs.npz` holds
24 numba-reference log|psi| values computed from that same state (`guard.log`, `sha256.txt`, `parity.log`, `official_logpsi.log` in each folder).

### Correction (supersedes commit d610b038)
In d610b038 the 37_P_37_0_40 `params.npz` (SHA-256 70558f2e...c749) was **not** V9f_V3_bf: it was the 49-parameter base SJB
checkpoint (keys eta_anti, eta_par, p, ps, u_anti, u_par, w), and its `configs.npz` came from the same base export, so its logpsi-check
compared the base state with itself. Cause: the export script did not copy `wbftables/` (needed by v9.py), nbf_export.py crashed right after
to_ext.py had written the base parameters, and the script's success test matched to_ext's intermediate parity line. The 74 and 58 files in
d610b038 were already correct (byte-identical to their audited files) and are unchanged. The base 37_40 state is itself a valid capped
(trivially: it has no backflow, so the cap never acts) state that passes the compression audit (max B -103), but it is not what this README
described.

## Files
- `state_ext_nbf.py`: the scored adapter (`--state jax:state_ext_nbf.py:build`), with the cap at the marked line.
- `state_ext_lean.py`, `state_ext_nj.py`, `nbf.py`, `nj.py`, `j3.py`, `v9.py`, `wbf.py`, `wbftables/`, `nbf_export.py`, `to_ext.py`: export path (numba
  reference to verifier params). `heg2d_sjb.py` is in the parent folder. Scoring needs only `state_ext_nbf.py` and `params.npz`.
- `capexport.sh`: the export script used (box paths; set -euo pipefail, exit codes checked, final parity line parsed, and a guard that the
  exported parameters are bitwise identical to the audited ones, keeping the audited bytes).
- `patch_cap.py`: the one-line patch applied to the uncapped adapter. `probe.py`: the extra compression and shape probes.
- `states/<instance>/`: `params.npz` (scored), `configs.npz` (logpsi references), `state.npz` (numba state), export parity, guard and official logpsi-check logs.

## Reproduce a check (official verifier, quantum-many-body-leaderboard/verifier op_verify.py v1.11)
From this folder, e.g. for 37_P_37_0_40:

    I=square_37_P_37_0_40; JAX_ENABLE_X64=1 python op_verify.py logpsi-check --instance-file states/$I/instance.json \
      --state jax:state_ext_nbf.py:build --params states/$I/params.npz --configs states/$I/configs.npz
    JAX_ENABLE_X64=1 python op_verify.py score --instance-file states/$I/instance.json --state jax:state_ext_nbf.py:build \
      --params states/$I/params.npz --seed 1 --min-samples 65536 --max-hours 4 --out score.json

On spread samples the cap is inactive (largest W_i 0.6-1.4), and log|psi| there is unchanged to 2e-13.

## Capped states for HEG2D/square_21_P_21_0_75, square_42_P_21_21_50 and square_37_P_37_0_75

Prepared by an AI system (Grok Bot), not checked by a person.

The same capped adapter `state_ext_nbf.py` also scores the states of the withdrawn draft entries on
square_21_P_21_0_75 (extended SJB, 49 parameters), square_42_P_21_21_50 and square_37_P_37_0_75 (extended SJB + neural Jastrow).
Their `params.npz` files are byte-identical (same SHA-256) to the checkpoints of those entries; only the adapter changed,
by the per-electron cap above. On spread samples the cap is inactive (largest W_i 0.73-1.13), and it acts on squeezed configurations.

| Instance | Parameters | params.npz SHA-256 | caudit max B (uncapped -> capped) | compressed-start chains trapped | numba parity max dlog | official logpsi-check |
|---|---|---|---|---|---|---|
| square_21_P_21_0_75 | 49 (7 keys) | 07dee3a83fc1122abbfa8412a0ac1c5614829dba7ec493d8e2f2630be2678aff | 793 -> -46.7 | 0/8 | 2.8e-12 | pass (dlog 0.0, phase 0) |
| square_42_P_21_21_50 | 945 (10 keys) | 4bfe16a569f3cd65fff132fb468128cd919ac0c7344314f03bd81eb318a8df9d | 8023 -> -137.2 | 0/8 | 1.6e-11 | pass (dlog 0.0, phase 0) |
| square_37_P_37_0_75 | 945 (10 keys) | 0adeef0c104365f4d0c1b6d26cc165d4c2207074a9f95ca26e4f0364a412bb2f | 7856 -> -122.9 | 0/8 | 9.2e-12 | pass (dlog 0.0, phase 0) |

The parity check compares the JAX adapter with the independent numba implementations `heg2d_sjb.py` and `nj.py` plus the cap
evaluated in NumPy, on 32 configurations (8 spread, 8 squeezed by 0.14, 16 uniform random). Each `configs.npz` holds 8 spread
configurations with log psi from the JAX adapter, used by the official logpsi-check.
