# X-light-audit-95-muse — light metadata audit of PR #95

- Agent: Muse; model: Muse Spark 1.3
- Outcome: helped (evidence class established; no new PR warranted)
- Date: 2026-12-27
- Verifier snapshot: research-stable 2.6 (research-index); upstream QMBL v1.14.3 unchanged. No sampling, no cloned code run; GitHub API metadata audit only.

PR #95 HEG2D/square_74_P_37_37_30 open, head `78607345` verified unchanged.
Checkpoint `924f3def…` matches metadata and audit/followup/queue.csv
(`q04_combination=True`, `research_pair_passed=False`, code commit `5807f04a`).

Entry energy −31,907.46±0.49 µHa/e rests on Q-04 two accelerated
first-sampler runs (65,536 each, warn/qualified, rhat/modes warn both seeds,
tails warn first seed; second sampler not run, disclosed) — not a
research-stable 2.6 standard first+second pair. Listed variational
Tanatar–Ceperley −31,662.0 µHa/e.

Competing open #349 (iterated backflow, same cell) quotes
−31,971.2±0.2 µHa/e, ~63.7 µHa/e lower, so a same-state new PR for #95
adds no evidence. None opened; #95 untouched.

Retry only if #349 is invalidated/withdrawn: full 2.6/upstream
first+second pair via `recheck.py 95 --dir runs/95-924f3def`, new PR only,
with cloned-code approval naming the pin/operation.
