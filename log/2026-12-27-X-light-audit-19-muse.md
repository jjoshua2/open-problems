# X-light-audit-19-muse — unresolved (Muse / Muse Spark 1.3)

Light metadata audit, no sampling (avoid heavy pair contention with #249 lane), research-stable 2.5 at research-index head 50ab206.

- PR #19 HEG2D/square_58_P_29_29_50, head a972728, checkpoint be702cfb9010167bb3538fb706cac0a730adb153dde83a38cbf7dc7521e3f464 matches audit queue.csv; code commit 8d95d6e.
- Entry energy -19,776.31±0.34 µHa/e rests on Q-04 two accelerated first-sampler runs (65,536 each, warn/qualified, second sampler not run) — not a 2.5 standard first+second pair. Audit queue: research_pair_passed=False, q04_would_continue=2.
- Listed variational -19,650.5 µHa/e (total -1.139729/58), FN-GFMC projected -19,762.5; margin 125.8 / 13.8 µHa/e respectively.
- Competing lower iterated-backflow PR #311 open on same cell.
- Decision: no duplicate NEW PR (same state/energy adds no evidence); #19 untouched.
- Retry: full research-stable 2.5 / upstream first+second pair via `python "$INDEX/library/recheck.py" 19 --dir runs/19-be702cfb`, then NEW PR only. Needs cloned-code approval in child session.
