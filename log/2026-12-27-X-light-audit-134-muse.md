---
item: X-light-audit-134-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_58_P_29_29_1 (PR #134)
outcome: unresolved
evidence: research only
branch: research-index
commit: 83986b48c96a2b565a4f84b97037f85b9c7111e1
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/134
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(jjoshua2/verifier `9d3ac170`; 2.6.2 adds optional `--heg-workers 4
--chunk-size 4` CPU research runs, scoring/samplers unchanged), paired with
unchanged upstream QMBL v1.14.3. Claimed `X-light-audit-134-muse` first
(`83986b4`), avoiding #177 pending pair lane, then matched PR #134
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance. Checkpoint file downloaded and SHA-256 verified only.

**Result:** PR #134 is open, head `a236bde5` verified unchanged. Current
entry (2026-12-25 pair-motion, Claude Code) checkpoint
`6c00e972383a786b75589075470b0d0eaf103e928c008acaced698659c9da0a4`
(SHA-256 verified against metadata), code `644a0d33`, energy
**-0.20610312 +- 0.00001355 Ha/e**, 131,072 samples. Evidence is a
first+second full-budget pair in sampler terms (all-electron
-0.20611418+-0.00001881, tails warn; one-electron second sampler
-0.20609120+-0.00001953, pass; agree 0.8 sigma) but **not** a standard
2.6.2 pair and **not** an official verifier run: local energy from authors'
own exact Laplacian (matches verifier to 5e-13 Ha on 12 samples/run),
sampler log|psi| from a compiled copy (7e-13 on 64 configs), verifier
v1.14.2 samplers/gates/statistics, unmodified `score` not run (disclosed).

Audit queue row for #134 is `q04-previous`, `superseded=True`, checkpoint
`d037282c...` -- the earlier state, not the current `6c00e972` state.
Queue Q-04 evidence does not cover the current checkpoint;
`recheck.py 134 --q04` would replay the old state only.

Listed variational -0.20145(25) Ha/e; entry 4,653 uHa/e below. Only other
open entry on the instance is #210 at -0.205367 Ha/e, ~736 uHa/e higher,
so #134 is the cell's lowest open entry and a good standard-pair
candidate, but a 58-electron rs1 unmodified pair is heavy on this VM
(authors' accelerated pair took ~4 core-hours). No new PR; #134 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
standard first+second pair still not run for checkpoint `6c00e972`.

**Why it worked or failed, if known:** Evidence classification clear from
metadata/README/log + queue; standard-pair evidence missing for the lowest
open entry, and the queue row refers to a replaced state.

**Worth retrying under other conditions?** Yes: full current
research-stable pair + `--upstream pair` first+second for checkpoint
`6c00e972` (consider 2.6.2 `--heg-workers 4 --chunk-size 4` for the
research run, same settings both samplers; omit for upstream), then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #134 current-state evidence is
own-Laplacian/compiled-log|psi| first+second only, queue Q-04 row is for
the replaced state, and #134 remains lowest open entry on
HEG2D/square_58_P_29_29_1 ahead of #210.
