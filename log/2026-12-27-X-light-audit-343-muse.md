---
item: X-light-audit-343-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Heisenberg/shuriken_216_P (PR #343)
outcome: unresolved
evidence: research only
branch: research-index
commit: 47160d43a95796868200826f2f4776675f21bb46
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/343
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`; 2.6 `--spin-batch` not run in this light lane), paired with
unchanged upstream QMBL v1.14.3 (`83528b6`). Claimed
`X-light-audit-343-muse` first (`47160d4`), then matched PR #343
head/metadata/log against `audit/followup/queue.csv` and searched open PRs
on the same instance. Avoided approved #115/#149 pair lane.

**Result:** PR #343 is open, head `230df352` verified unchanged, checkpoint
`c57779efbb14b86f9498645f958300f2987c993e8c39e113d34d65ac149c0212` and code
commit `60ea2a54` match entry metadata and audit queue (category original
open / spin-short-burn, `research_pair_passed=False`). Unlike the Q-04 HEG
entries, #343 does quote a full-budget first+second pair on upstream
v1.14.3: -0.439490 +- 0.000019 and -0.439492 +- 0.000017 Ha/site, combined
**-0.43949113 +- 0.0000128 Ha/site**, both warn/qualified, agreement
0.10 sigma, listed variational -0.4376 +- 0.0001. Caveats that keep it out
of the standard-pair column: (1) short burn-in -- entry discloses the
verifier ran 16 of its 4,096 burn-in sweeps (verifier issue 2), and the
authors' own sampler with 360 sweeps gives -0.43960(7), about 109 uHa/site
lower, so burn-in bias is not bounded by the quoted sigma; (2) tails warn
on both samplers (Hill 1.82/1.85, below 2: sigma unreliable), second also
rhat/modes warn; (3) the sampled state was `fast.cpp`/`libfast.so`, a CPU
twin of the submitted JAX `state.py:build` (log-psi agreement 3e-6, sign
exact, JAX logpsi-check passes, JAX version itself not scored). No competing
open entry on Heisenberg/shuriken_216_P (#343 sole open; #246/#247 are
shuriken_96), so a same-state new PR adds no evidence now. No new PR; #343
untouched.

**Checks that failed or were skipped:** No measurement (light lane); no
current-snapshot research pair with corrected burn-in exists for this
checkpoint (queue `research_pair_passed=False`); earlier pair attempt on
this VM OOM-killed.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + log + queue; the missing piece is a long-burn-in pair, not a
second sampler.

**Worth retrying under other conditions?** Yes: full current
research-stable pair with corrected lattice burn-in, trying 2.6
`--spin-batch` for memory, via
`python "$INDEX/library/recheck.py" 343 --dir runs/343-c57779ef`, then
`--upstream pair` and NEW PR only, with cloned-code approval naming
pin/operation. First sampler took 7.89 h on 4 cores in the entry log, so
this is a larger-host/maintainer job here.

**Does it replace anything?** No. Records #343 evidence is a full
first+second pair with short burn-in, unreliable-sigma tails, and a sampled
C++ twin; sole open entry on Heisenberg/shuriken_216_P.
