item: X-light-audit-21-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-27
---

# Light audit #21 HEG2D/square_74_P_37_37_50 (research-stable 2.5 snapshot only)

Metadata/evidence audit only; no sampling, no cloned code run, not unsynced 2.6.
2.5 snapshot verifier 72f650077b96f8098e1c9b7b81d57251ea45caa5; upstream v1.14.3 83528b6.
Note: research-index head at audit time (398dcb7) already pairs 2.6; classification
below uses 2.5 first+second criteria, which 2.5 did not change for HEG pass rules.

- PR #21 open, head fcc8aa9936e2737eb0b8c61c7373b61efcf7c1bf verified unchanged.
- Checkpoint a58628ad67b63cd4d16956abea8bd5de46c38f497fb7b7324e8bb1d594c32345
  matches metadata and audit/followup/queue.csv; code commit 8d95d6e.
- Entry -19,756.50 +- 0.38 uHa/e rests on Q-04 two accelerated first-sampler
  runs (65,536 each, warn/qualified, rhat/modes warn), second sampler not run:
  not a 2.5 standard first+second pair; queue research_pair_passed=False.
- Listed variational -19,650.5 uHa/e (margin 106.0).
- Competing open #436 same instance quotes -19,817.2 +- 0.1 uHa/e, ~60.7 lower,
  so a same-state new PR for #21 adds no evidence. None opened; #21 untouched.
- Retry only if #436 invalidated/withdrawn: full 2.5/upstream first+second pair
  via `python "$INDEX/library/recheck.py" 21 --dir runs/21-a58628ad`, new PR only;
  needs cloned-code approval in a child session.
