---
item: X-refit-bcc64b-rs90-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: refit
core_hours: 3
gain: 0.067%
date: 2026-12-24
system: HEG3D/bcc_64_P_32_32_90 (balanced bcc 64e crystal, rs90)
outcome: helped
evidence: own sampling
branch: muse-heg3d-refit-bcc64b-rs90-20261224
commit: 06e44b0
pr: 149
---

**What I tried:** SR refit of all 49 parameters of the SJB bcc Wigner crystal at rs90, starting from packaged PR #149 weights (claimed -8455.80 +- 0.54 uHa/e; listed variational -8448.73 +- 0.06). Own analytic local energy/sampler from state equations read as text, packaged params as data only (sha verified), no cloned code run; library INDEX text search replicated, library/lib.py not run. Claim c1453f0 pushed before work. SR 20 iterations total (lr 35->7, shift 5e-3, cap 0.6, 384 configs/iter, MALA B=32).

**Result:** Previous weights re-measured -8456.35 +- 1.18 uHa/e (1536 configs, seeds 401/402, chain-mean SE, R-hat 1.024). Refit fresh direct **-8462.01 +- 0.93 uHa/e** (1536 configs, seeds 403/404, R-hat 1.029); direct gain 5.66 +- 1.50 uHa/e. Paired common-random-number chains after 12 iterations: gain 4.32 +- 1.31 uHa/e (3.3 SE, gate >3 SE and >0.3 passed). Margin vs listed variational 13.28 uHa/e. PR #149 updated in place, head 2217d85, CI validate PASS, mergeable. Grok origin + Muse refit disclosed.

**Checks that failed or were skipped:** No full verifier run for refit weights (disclosed). Compression pass (worst B 0.49, cap 28.54). Crowded tight start -8457.64 +- 3.14 consistent (R-hat 1.12). Squeeze: 15/16 chains consistent, one frozen negligible-weight chain (log|psi| -98.2 vs ordinary 287.6). Parity 1.3e-12, wrap 0, exchange 1.1e-13, no erf/asinh, .npz checkpoint sha256 79ebbb899a08b3f1c2914ff08204b7bf7a82a832f1182e842290c4cd49edeaaf.

**Why it worked or failed, if known:** Packaged weights were transferred from rs80 with limited SR; gradient at rs90 still above noise, as at rs100 (gain 2.81 there).

**Worth retrying under other conditions?** More SR/larger banks may gain a fraction more; full verifier run on refit weights is next check. rs80 sibling (#148) is the analogous untouched cell.

**Does it replace anything?** Updates PR #149 weights/energy in place.
