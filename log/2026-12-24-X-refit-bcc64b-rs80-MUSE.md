---
item: X-refit-bcc64b-rs80-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: refit
core_hours: 3
gain: 0.057%
date: 2026-12-24
system: HEG3D/bcc_64_P_32_32_80 (balanced bcc 64e crystal, rs80)
outcome: helped
evidence: own sampling
branch: muse-heg3d-refit-bcc64b-rs80-20261224
commit: cc0316d
pr: 148
---

**What I tried:** SR refit of all 49 parameters of the SJB bcc Wigner crystal at rs80, starting from packaged PR #148 weights (claimed -9416.56 +- 0.65 uHa/e; Q-04 full verifier -9417.44 +- 0.23; listed variational -9399.3). Own analytic local energy/sampler from state equations read as text, packaged params as data only (sha verified), no cloned code run; library INDEX text search replicated, library/lib.py not run. Claim cec7dcc pushed before work. SR 12 iterations (lr 35->12.25, shift 5e-3, cap 0.6, 384 configs/iter, MALA B=32).

**Result:** Previous weights re-measured -9420.02 +- 1.47 uHa/e (1536 configs, seeds 401/402, chain-mean SE, R-hat 1.035) — below the verifier value, slow modes disclosed. Refit fresh direct **-9421.65 +- 1.42 uHa/e** (1536 configs, seeds 403/404, R-hat 1.044); direct gain 1.63 +- 2.05. Bidirectional reweighted gain 4.97 +- 0.73 (base bank) and 5.74 +- 0.82 uHa/e (refit bank), ESS ~1330/1536, delete-chain jackknife — gate >3 SE and >0.3 passed. Paired common-random-number gain 2.93 +- 2.14. Margin vs listed variational 22.35 uHa/e. PR #148 updated in place, head 4bd46d6, CI validate PASS, mergeable. Grok origin + Muse refit disclosed.

**Checks that failed or were skipped:** No full verifier run for refit weights (disclosed). Compression pass (worst B 0.39, cap 28.54). Crowded tight start -9417.05 +- 4.31 consistent (R-hat 1.17). Squeeze: 11/16 chains consistent, 5 frozen negligible-weight chains (log|psi| ~-216 vs ordinary ~138). Parity 9.1e-13, wrap/exchange 5.7e-14, no erf/asinh, .npz checkpoint sha256 1b8cd5610bb656abb411952a9c634e617efddd4091b5d4704f0b3a2a079c6d92.

**Why it worked or failed, if known:** Packaged rs80 weights still had SR gradient above noise, as at rs90 (gain 5.66) and rs100 (2.81); reweighted within-bank gain estimators agree while absolute bank energies scatter by slow modes.

**Worth retrying under other conditions?** More SR iterations/larger banks may gain a fraction more; full verifier run on refit weights is next check. Polarized rs80 sibling (#159) is the analogous untouched cell.

**Does it replace anything?** Updates PR #148 weights/energy in place.
