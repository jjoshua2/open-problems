---
item: X-square113-rs20-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: pilot timing + carry + probe only; no training completed, no verifier score, no PR
---

# HEG2D/square_113_P_113_0_20 approved lane — unresolved (not measured)

Executed Mark's post-warning approval verbatim (cloned code
claude/project-thread-bxribi @bba3ae09, cell.py 113 113 20 from
69e rs20 params, --sr 15 --iters 12, then tiered verify.py
--upstream score + --second). Claimed first on research-index
`f0e4422`, tagged Muse / Muse Spark 1.3. Bar rechecked live:
#537 open -46224.54+-0.32 uHa/e, #114 same cell older, listed
-46030+-5. Snapshot research-stable 2.6.2 (9d3ac17) / upstream
v1.14.3 (83528b6).

**Pilot (contention-aware):** carry succeeded in 6 s (needs
RS1=20 NUP1=69 NDN1=0 env for params.npz source; PYTHONPATH to
verifier bundle for qrec_verify). SR pilot (--sr 1 --iters 1
--nw 1024) spent 27 min still in the 400-move burn-in
(2,048 walkers, ~1 effective core under multi-lane contention,
load 2-4, memory available ~250 MB), no checkpoint, no energy.
Scaling from README step cost (2 s at 26e on 4 cores, ~N^2):
burn alone ~80 min here; SR15 ~2 h, Newton12 (4,096 walkers)
~2.5 h, pocket/crowd plus tiered upstream score+--second at
113e several more hours. Stopped pilot rather than repeat
same-size settings under contention.

**Prepared:** carried start exported, parity 4.5e-13,
`run/params-carried.npz` sha256 9478b322...,
`pilot/start.npz` sha256 af79064e... Verifier probe
(research-stable 2.6.2, jax:state.py:build) pass:
repeat, antisymmetry 5.6e-12, twist 2.6e-12. No kinetic_paths/
compression scorecard, no energy quoted, no own-sampler win.

**Retry:** same approved pin/operation on larger/uncontended
host (sibling 113 rs5/rs10 trained on 4 cores), resume from
pilot/start.npz carry, SR15 + Newton12, pocket/crowd,
tiered upstream score 8k-16k + --second, NEW PR only if
qualified below #537. Old PRs untouched.
