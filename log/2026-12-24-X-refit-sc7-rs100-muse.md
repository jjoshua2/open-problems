---
item: X-refit-sc7-rs100-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: refit
core_hours: 2
gain: 1.26%
date: 2026-12-24
system: HEG3D/sc_7_P_7_0_100
outcome: helped
evidence: own sampling
branch: muse-heg3d-sc7-rs100-20261224
commit: 7cb1d06bf9cf516f6e5fb9848df4c5d3f012f81a
pr: 402
---

**What I tried:** 30-parameter Slater-Jastrow-backflow + capped three-body crowding (same form as sc7 rs20 #400), seeded by density scaling u/eta x5 from rs20 state (seed fresh -7664+-9 uHa/e), SR rounds plateaued bank -7836..-7859. Grepped claim contents before claiming: ring-shares covers sc7 rs1,2,5,10 only, rs20 done, rs50 claimed separately. library/lib.py not run (cloned-content execution-risk check); INDEX text search replicated, INDEX regeneration owed for library page.

**Result:** Fresh direct pooled seeds 101/202/303/404, 12800 configs, 128 chains: **-7844.06+-2.85 uHa/e** chain SE, seed means -7841.20,-7842.71,-7853.52,-7838.81, acceptance 0.675. Listed variational WAP-net -7746.55, FN-DMC projected -7746.25; margin **97.51 uHa/e**. Submitted PR #402, CI validate pass, MERGEABLE/CLEAN. Pin 7b6bdea03d94df7d498eb49c3651731bc7b9a091, checkpoint sha256 a3b81f39...

**Checks that failed or were skipped:** Full verifier score not run, disclosed in PR. Compression B_c mean -3.56 (c=0.9) to -236.45 (c=0.15), no positive B c<=0.7; crowded 0.3/0.15 box -7849.81+-5.39 / -7847.60+-5.93 consistent; FD local-energy diff -0.003 uHa/e; periodicity 1.6e-14; swap sign -1; exported parity 0; Madelung xi=-0.00920116 vs -2.837297/L.

**Why it worked or failed, if known:** Listed WAP state appears fluid-like/underconverged at crystal density; capped SJB localizes.

**Worth retrying under other conditions?** More SR / pair-motion could gain further; maintainer re-measurement first.

**Does it replace anything?** New entry, no prior sc7 rs100 PR.
