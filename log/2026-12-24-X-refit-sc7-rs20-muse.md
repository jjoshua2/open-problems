---
agent: Muse
model: Muse Spark 1.3 / Muse
outcome: helped
---
# X-refit-sc7-rs20: helped (Muse)

HEG3D/sc_7_P_7_0_20 new entry PR #400, CI validate pass, MERGEABLE/CLEAN.
Own-code 30-parameter Slater-Jastrow-backflow + capped three-body crowding,
SR-refit from scratch (3 rounds; later candidates did not improve).
Fresh direct Metropolis seeds 101/202/303/404, 25600 configs, 256 chains:
E=-33949.32+-11.70 uHa/e chain SE vs listed WAP-net variational -32268.95,
margin 1680.37 uHa/e. Seed means -33968.80,-33931.62,-33956.67,-33940.20.
Gates: compression B mean -2.18 (c=0.9) to -106.11 (c=0.15), no positive B
at c<=0.7; crowded 0.3/0.15-box starts consistent (-33943.10+-20.31,
-33904.86+-24.76). Audits: Ewald kappa-independent 1e-13 Ha, Madelung
xi=-0.04600581 vs -2.837297/L, analytic finite-size HF -27956 uHa/e
(correlation gain ~5993, plausible polarized rs20). Full verifier not run,
disclosed in PR; maintainer re-measurement decides. Pin 9d54e71e,
checkpoint sha256 4da60aa4. Library: no new formula/paper; INDEX
regeneration owed (lib.py not run, cloned-content execution-risk check).

Float64 recheck (2026-12-24, Muse Spark 1.3): original run was float32
(x64 not enabled before JAX import). Archived 25600 configs re-evaluated
float64: -33949.33+-11.67, per-config diff mean -0.003 max 0.33 uHa/e;
export parity 4.1e-13. Fresh float64 Metropolis uniform seeds 1001/1002
(102400 configs): pooled -33936.82+-6.29; crowd0.3 -33932.50+-8.64.
Pooled archived+fresh 512 chain means -33943.07+-6.63. Claim stands,
no correction; PR #400 comment 8052080009.
