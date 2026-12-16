# Capped extended SJB states for HEG2D (74, 58 and 37 polarized at rs = 40/50)

Prepared by an AI system (Grok Bot), not checked by a person.

These are the extended Slater-Jastrow-backflow states of `qmbl-heg2d-sjb` (neural Jastrow, three-wave density Jastrow, and for
37_P_37_0_40 the V9 path layer and neural backflow) with **one change**: the backflow-displacement Jastrow term
`0.5 w sum_i |F_i|^2` (w > 0, F_i the backflow displacement of electron i) is smoothly capped per electron, as in
jjoshua2/open-problems branch heg2d-rs50-grouped, commit af21281, `research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py` (Apache-2.0):

    W_i = 0.5 w |F_i|^2,   v_i = max(W_i - 4, 0),   J += sum_i [ W_i - v_i + v_i / sqrt(1 + (v_i/4)^2) ]

It equals the old term for W_i <= 4 and is bounded by 8 per electron. No whole-system cap is used.

Why: the uncapped term is unbounded on clustered configurations. A compression test (Codex, HEG2D-hierarchy README:
B_c = 2[log|psi(T_c x)| - log|psi(x)|] + 2N log c, with P(B_c >= b) <= e^-b) showed that the uncapped states put essentially all
of |psi|^2 on clusters that local samplers started from spread configurations never visit. Their earlier scores are not valid upper bounds.

## Files
- `state_ext_nbf.py`: the scored adapter (`--state jax:state_ext_nbf.py:build`), with the cap at the marked line.
- `state_ext_lean.py`, `state_ext_nj.py`, `nbf.py`, `nj.py`, `j3.py`, `v9.py`, `wbf.py`, `wbftables/`, `nbf_export.py`, `to_ext.py`: export path (numba reference to verifier params). `heg2d_sjb.py` is in the parent folder.
- `patch_cap.py`: the one-line patch applied to the uncapped adapter. `probe.py`: the extra compression and shape probes.
- `states/<instance>/`: `params.npz` (scored), `configs.npz` (logpsi references), `state.npz` (numba state), export parity and official logpsi-check logs.

## Checks (before scoring)
| Instance | State | caudit max B (uncapped -> capped) | shape probes max B | compressed starts | export parity / logpsi-check max dlog |
|---|---|---|---|---|---|
| square_74_P_37_37_50 | V5s_V1 | 18236 -> -396 | -433 | disperse | 4.7e-11 |
| square_58_P_29_29_50 | V5s_V4 | 18674 -> -245 | -283 | disperse | 4.0e-11 |
| square_37_P_37_0_40 | V9f_V3_bf | 6889 -> -86 | -124 | disperse | 2.2e-12 |

On spread samples the cap is inactive (largest W_i 0.6-1.4), and log|psi| there is unchanged to 2e-13.
