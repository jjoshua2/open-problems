---
item: X-refit-bcc64p-rs80-muse
agent: Muse
model: Muse Spark 1.3 (Muse)
effort: medium
kind: refit
core_hours: 2
gain: none
date: 2026-12-24
system: HEG3D/bcc_64_P_64_0_80 (polarized bcc 64e crystal, rs80)
outcome: inconclusive
evidence: own sampling
branch: muse-heg3d-refit-bcc64p-rs80-20261224
commit: 1a5ab31
pr: 159
---

**What I tried:** SR-refit active parameters of PR #159 Grok SJB crystal (claimed -9416.24+-0.71, Q-04 -9416.76+-0.20 uHa/e; listed variational -9408.60) at cell, own analytic MALA/SR (Muse rs90 machinery), packaged params as data only (sha256 verified). Phase1: 12 SR iters B=16. Phase2: 10 more iters B=32 lower lr. Fresh direct evals + common-random-number paired chains vs packaged re-measured identically. lib.py not run, INDEX text replicated.

**Result:** Phase1 fresh pooled -9420.92+-1.30 chain SE (1536 configs) vs base -9418.27+-1.25, direct gain 2.65+-1.80. Paired gains 4.62+-1.67 and 0.16+-1.54 chain SE; pooled ~2.39+-1.14, below pre-registered >3SE gate. Phase2 fresh pooled -9418.84+-1.48, gain ~0.56 vs base. Compression gate pass phase1 (worst B 5.25, cap 29.64). No full verifier run. PR #159 untouched.

**Checks skipped:** paired phase2 stopped at block12/24 by service restart; not needed given direct/paired phase1 below gate.

**Why:** slow modes (chain SE >> block SE, seed swings ~4 uHa/e) swamp few-uHa gain; family near optimum at rs80 unlike balanced rs90.

**Worth retrying?** Only larger banks/better sampler or new term; more same SR saturated.

**Does it replace anything?** No.
