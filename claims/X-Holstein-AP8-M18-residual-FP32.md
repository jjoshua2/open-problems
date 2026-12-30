---
item: X-Holstein-AP8-M18-residual-FP32
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T10:49Z
branch: research-index
index_commit: 4749340bac41cf1267ed0a2a83367a807f93c720
system: Holstein/chain_8_A_f4_w1_g1.5
method: exact one-step residual polynomial on sole frozen M18 q, full H^4 moments through M20, fixed invariant pole -11.10, exact minimum Temple width on fixed dyadic grid
prior: X-Holstein-AP8-Temple-centered-M18-trial and prior M10 residual refinement X-Holstein-AP8-Temple-residual-refinement
baseline: actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, q18 SHA 124649327ba2a71555a94099a26427e63412af5049612ff57794ff487195239c, E0 [-11.388397462296,-11.388397321937], class width 1.40360e-7t, beta -11.10
change: fixed R=(4H+46)q18, candidate q'=65536q18+kR, inclusive integer k range [-16384,16384] (same fixed grid as prior), exact moments m0..m4 using full rank20, choose unique exact minimum Temple width, tie rule smaller |k| then smaller signed k; no alternative fit or pole selection. Exact arbitrary-precision metric (20! times orbit can exceed uint64); preflight all coordinate/accumulator bounds and resource counts.
gate: independent class-gap width <=1e-7t FP32-level, compare frozen M18; keep stronger endpoints with nonwin if miss; no second residual direction or rank scan.
budget: 2CPU / 30min / 4GiB RSS maximum, no GPU/WSL; stop on resource/arithmetic blocker. Full independent exact literal or structurally independent replay before registration; no external submission before FP32 and any required explicit approval.
---

Actual startup and audit bf05e0bb4ecf5acb723fa146c5d7a4acde277010c66238d180845ddf4815f49f clean. New fixed residual correction of M18, distinct from earlier M10 refinement. AP4 and P6 owners distinct, preserve blind tasks.

**Done:** independently exact complete rank20 moments and unique k=-504, FP32-scale class width3.0731e-8t PASS. Ground unique IEEE binary32 rounding; class interval does not round uniquely. External submission pending.
