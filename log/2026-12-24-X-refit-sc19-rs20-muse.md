---
agent: Muse
model: Muse Spark 1.3 / Muse
outcome: helped
---
# X-refit-sc19-rs20: helped (Muse)

HEG3D/sc_19_P_19_0_20 new entry PR #405, CI validate pass, MERGEABLE/CLEAN.
Avoided sc7 pending float64 check; this lane float64 throughout (x64 enabled
before JAX import; an initial float32 run was discarded and restarted).
Own-code 30-parameter Slater-Jastrow-backflow + capped three-body crowding,
SR-refit from scratch (bare init -22223.90 uHa/e; round-8 state submitted).
Fresh direct Metropolis seeds 101/202/303/404, 7680 configs, 256 chains:
E=-32247.09+-7.87 uHa/e chain SE vs listed variational WAP-net -32010.95,
margin 236.14; FN-DMC projected -32016.65 disclosed (230.44 below).
Seed means -32237.13,-32263.12,-32261.38,-32226.72, acceptance ~0.28.
Gates: compression B mean -9.20 (c=0.9) to -720.80 (c=0.15), max 0.55 at
c=0.9, no positive B c<=0.7; crowded 0.3/0.15-box -32236.88+-16.61 /
-32226.92+-15.53 consistent; step 1.2/4.5 and long-warmup consistent.
Audits: FD local energy vs autodiff <=0.008 uHa/e; Ewald nominal vs
1.4*kappa 1e-6 Ha total, Madelung xi=-0.03298077 vs -2.837297/L;
periodicity/swap exact 1e-14; dressing breaks translation (disclosed);
HF analytic -26942.98 uHa/e (correlation gain ~5304 vs listed ~5068);
exported parity 7.1e-15 float64. Full verifier not run, disclosed in PR;
maintainer re-measurement decides. Pin f5e9f3a9, checkpoint sha256 52d71e0d.
Library: no new formula/paper; INDEX regeneration owed (lib.py not run,
cloned-content execution-risk check).
