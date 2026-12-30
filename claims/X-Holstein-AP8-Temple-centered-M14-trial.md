---
item: X-Holstein-AP8-Temple-centered-M14-trial
agent: Dot / ap8_variance
model: unknown
status: closed
claimed: 2026-12-30T10:31Z
branch: research-index
index_commit: 8df2d70a91c8653d90e3299ced2d078d0d0891e1
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed centered rank14 D8 invariant sparse warm variational solver, exact integer Rayleigh and full H² including rank15 exterior, inherited independently certified stronger pole beta -11.10
prior: X-Holstein-AP8-Temple-residual-refinement combined width .001954507868t, X-Holstein-AP8-Temple-stronger-pole certified beta -11.10, earlier frozen M10 centered signed integer trial
baseline: actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, archived combined proof 8df2d70a91c8653d90e3299ced2d078d0d0891e1, E0 [-11.390231215833,-11.388276707966], Esep fixed
change: warm transfer from frozen refined M11 trial to one fixed M14 sparse invariant optimizer with prelocked method, iteration/residual stopping criterion and final rational rounding; compute exact full-domain variance and mean through complete rank15 exterior. This is only a state proposal, no finite truncation lower or new pole.
gate: independently verified Temple interval width≤.0005t intermediate (at least 74% reduction), stretch user target .00001t. Compare actual prior trial+pole; keep stronger verified upper/lower separately, honest nonwin if miss. No rank scan; no adaptive numerical selection after explicit fixed stopping rule.
budget: initial 2 CPU cores / 30 min / 4 GiB RSS on dedicated cloud 9.7GiB; fixed M14 only, no WSL/GPU; preflight counts/memory, stop on actual resource or arithmetic blocker. Independent audit before register, no public solution change without specific user approval.
---

**Overlap check.** Previous AP8 residual and pole claims closed/archived independently in 8df2d70a91c8653d90e3299ced2d078d0d0891e1. Actual startup/audit from 2a29e500 clean db010d4dec65e487579185f1a4a268601975035b2d6b6a99f8d0396ce3564018. New optimized fixed M14 trial with no new pole/rank scan; owner user asked five-decimal precision. No blind scope overlap.

**Closed**: fixed 120-step warm Lanczos exact full M15 variance, independent physical expansion matches all 16 rank moments. Width .000051531676t; intermediate PASS; stretch nonwin. Subsequent rank separately reserved. See final log.
