---
item: X-light-audit-55-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_74_P_37_37_10 (PR #55)
outcome: unresolved
evidence: research only
branch: research-index
commit: d6df0ed51afd9bcde7b119e783efe2e94d49475a
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/55
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(`jjoshua2/verifier 9d3ac17`; 2.6.2 adds optional `--heg-workers` CPU
parallelism for research score/pair, scoring unchanged), paired with
unchanged upstream QMBL v1.14.3 (`83528b6`). Claimed
`X-light-audit-55-muse` first (`d6df0ed`), then matched PR #55
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #55 is open, head `7f0a531`, but its current entry is NOT
the queue checkpoint: queue row is checkpoint `9ed2d88a...`
(`initial_reason=q04-previous`, `superseded=True`,
`q04_combination=True`, `research_pair_passed=False`), the earlier
refitted transferred state quoted in the stale PR title/body
(-85,434.14 +- 7.45 uHa/e, own sampling, no full verifier score).
Current metadata checkpoint is
`b4cedfb7b5e5dd3f0c3146c8288361f9bcf81e8c015b8fdf13e6eded21b2a26c`
(iterated backflow, Claude), energy **-85,566.70 +- 0.97 uHa/e** from two
full-budget 65,536-sample runs, first sampler -85,564.91 +- 1.42 and
second sampler -85,568.26 +- 1.33, agreement 1.72 sigma, both
warn/qualified (rhat/tails, modes warn in run 1), verifier combination
verified/claim_ready. However both runs disclose two replacements: own
hand-written forward Laplacian (checked vs verifier to 2.7e-15 Ha on 64
samples) and compiled log|psi| (checked to 1.8e-12 on 64 configs);
samplers/gates/statistics are verifier v1.14.3's. So this is a full
first+second pair with disclosed evaluator replacements, **not** an
unmodified upstream pair and not a 2.6.2 research pair. Listed
variational -84,290 +- 20 uHa/e. Competing open #439 (pair-motion, same
cell) quotes -85,618.4 +- 1.5 uHa/e, ~51.7 uHa/e lower, itself first
sampler only, so a same-state new PR for #55 adds no evidence. No new
PR; #55 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
unmodified scorer not run on current checkpoint (generic Laplacian
memory ~0.25 GB/sample at 58e, more at 74e, per entry README);
2.5/2.6 kinetic diagnostics not available for archived cards.

**Why it worked or failed, if known:** Queue-vs-head checkpoint mismatch
is the key finding: audit queue tracks the superseded previous state,
while head carries a newer pair-measured state with evaluator
replacements. Standard-pair evidence still missing, and #439 is lower.

**Worth retrying under other conditions?** Only if #439 is
invalidated/withdrawn, or for the cell's lowest state instead:
pair-verify #439 first. For #55, full 2.6.2 research pair (try
`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for checkpoint
`b4cedfb7`, then NEW PR only, with cloned-code approval naming
pin/operation.

**Does it replace anything?** No. Records #55 head state/evidence class
and that the queue row refers to its superseded previous checkpoint.
