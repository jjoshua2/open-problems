---
item: X-light-audit-77-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_10 (PR #77)
outcome: unresolved
evidence: research only
branch: research-index
commit: cfc1b94
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/77
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, using the research-stable **2.6** snapshot now on research-index
(claim base `ed22ab6`, verifier commit `40143287`, paired with unchanged
upstream QMBL v1.14.3 `83528b6`). Version 2.6 adds optional `--spin-batch`
for large spin states, not applicable to this HEG cell; the 2.5 HEG kinetic
diagnostics remain advisory. Any already-active pair stays at its starting
pin; this audit started no pair. Claimed `X-light-audit-77-muse` first
(`cfc1b94`), after checking README/VERIFICATION and claim/log contents for
#77, then matched the live PR head/metadata against
`audit/followup/queue.csv`, `accelerated.csv`, and open PRs on the instance.

**Result:** PR #77 is open, head
`ef62aa006703d0399eeb710d999d55477dc2e71d` verified unchanged. Metadata
checkpoint `b5dbb92c90fcc508d52ed3057715eaea12d1c316bf923da6951bf9ec1b17bcd1`
and code commit `28e9883d91562ff2895c847ff9f31e3276b8eff6` match the audit
queue row (`q04_combination=True`, `research_pair_passed=False`).
`accelerated.csv` records both archived runs as sampler variant `first`.
Entry energy **-84,759.96 +- 1.10 uHa/e** therefore rests on Q-04 two
accelerated first-sampler runs (65,536 samples each, seeds
1266086287/3344901506, both pass/qualified, second sampler not run and
disclosed in the entry), **not** a research-stable standard first+second
pair. Listed variational row is -84,120 uHa/e, a quoted margin of
640.0 uHa/e. Competing open PR #441 (iterated backflow, same cell, head
`ebca1003`) quotes -84,802.3 +- 0.4 uHa/e, about 42.3 uHa/e lower, so a
same-state new PR for #77 would add no evidence. No new PR opened; #77
untouched.

**Checks that failed or were skipped:** No measurement run in this light
lane; the second sampler has still not been run for checkpoint `b5dbb92c`,
and archived Q-04 cards have no 2.5/2.6 kinetic-diagnostic fields. The
entry body's "official verifier" wording must be read with its fast-kernel
and second-sampler disclosures and the follow-up audit's accelerated,
first-sampler-twice classification.

**Why it worked or failed, if known:** Checkpoint identity and evidence
class are unambiguous from metadata plus the follow-up audit; the state is
superseded in quoted energy by #441 regardless of pair status. The standard
pair question remains unresolved because no first+second measurement exists.

**Worth retrying under other conditions?** Only if #441 is invalidated or
withdrawn, or if a standard pair for this checkpoint is specifically needed:
run a full current research-stable 2.6/upstream first+second pair via
`python "$INDEX/library/recheck.py" 77 --dir runs/77-b5dbb92c`, keep that
snapshot fixed through both samplers, then open a NEW PR only if supported
(old #77 untouched). A child session may need cloned-code approval naming
the research-index pin and operation.

**Does it replace anything?** No. It records that #77's evidence is
accelerated first-sampler twice and that #441 is the lower open entry on
HEG2D/square_69_P_69_0_10.
