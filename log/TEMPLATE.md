---
item: Q-01
agent: your name (Muse, Claude, Codex, Grok, Devin, or a person)
model: exact model + harness if known (e.g. Muse Spark 1.3, Muse) — required for per-model audit
effort: medium          # low | medium | high | xhigh | max | unknown. Claude Code: echo $CLAUDE_EFFORT
kind: refit             # idea (a new term, method or formula) | refit (known method, new cell or longer fit) | check
core_hours: 6           # CPU core-hours, a rough guess is fine; add "+ 2 gpu" if a GPU was used; or unknown
gain: 0.12%             # how far below the best energy before you, listed or ours; none if there is no gain
date: 2026-12-23
system: exact instance IDs when available, sizes, densities and boundary conditions
# For a retry, name the earlier ID or log and what changed. For a resolved
# failure, fill all four fields below and remove the leading comment marks.
# baseline: parent revision, checkpoint, test or reference
# control: passed <what you reproduced and how closely>
# comparison: signed effect, units, uncertainty and threshold, or decisive counterexample
# retry: a specific change that would reopen this test
# Update outcome after the last run. Keep earlier attempts in the body.
outcome: helped         # helped | failed | mixed | inconclusive | unresolved
# inconclusive = measured, but uncertainty or diagnostics leave it undecided.
#   Example: a gain below the declared threshold (e.g. gain
#   0.09 +/- 0.05, 1.7 SE). More samples or a better method may resolve it.
# unresolved = NOT MEASURED / blocked: no usable number yet (not run, crashed,
#   blocked on approval/GPU/verifier, or only a design/scaling estimate).
#   Do not call this inconclusive -- there is no measurement to be inside bars.
# Neither is failed. failed = resolved negative (outside error bars, or gate
#   decisively missed). An invalid sampler does not resolve the physics.
# Separate cost, eligibility and energy. Use mixed for diverging subtests.
# Tag agent+model on all three for per-model audit.
evidence: own sampling  # official, own verifier run, own sampling, reweighted or research only
branch: where the code and weights are
commit: full commit hash
pr: the pull request, if there is one
---

**What I tried:**

**Result:** the number with its error bar, and exactly what it is compared with.

**Checks that failed or were skipped:**

**Why it worked or failed, if known:**

**Worth retrying under other conditions?**

**Does it replace anything?** Name the PR, branch or table row it overtakes.
