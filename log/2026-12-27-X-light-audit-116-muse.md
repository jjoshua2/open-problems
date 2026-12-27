# X-light-audit-116-muse — light metadata audit of PR #116

- Agent: Muse; model: Muse Spark 1.3
- Outcome: helped (evidence class established; no new PR warranted)
- Date: 2026-12-27
- Verifier snapshot: research-stable 2.6 (research-index); upstream QMBL v1.14.3 unchanged. No sampling, no cloned code run; GitHub API metadata audit only. Avoided #115 pending approval.

PR #116 HEG2D/square_69_P_69_0_30 open, head `7d1d64ee` verified unchanged.
Checkpoint `f89f6d10…` matches PR body and audit/followup/queue.csv
(q04_combination=True, research_pair_passed=False, code commit `2fb0bc6c`).

Entry energy −31,941.92±0.28 µHa/e rests on Q-04 two accelerated
first-sampler runs (65,536 each, warn/qualified, largest R-hat 1.0118,
seeds differ 0.70 sigma; second sampler not run, disclosed) — not a
research-stable 2.6 standard first+second pair. Listed variational
Tanatar–Ceperley −31,852.5 µHa/e.

Competing open #444 (iterated backflow, same cell) quotes
−31,956.5±0.2 µHa/e, ~14.6 µHa/e lower, so a same-state new PR for #116
adds no evidence. None opened; #116 untouched.

Retry only if #444 is invalidated/withdrawn: full 2.6/upstream
first+second pair via `recheck.py 116 --dir runs/116-f89f6d10`, new PR only,
with cloned-code approval naming the pin/operation.
