---
item: X-Holstein-P30-g114891-rank3-Temple
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T22:44Z
branch: research-index
index_commit: d9fa7cc90f21da46877f5a3ddc0a3f2680a05fdf
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: fixed rank3 raw full Krylov Temple quotient on the original gen17 q, nested prior raw rank2 control and complete gen20 residual
prior: log/2026-12-29-X-Holstein-P30-g114891-residual-Temple-Dot.md; prior matched raw vs Jacobi rank2 showed no material preconditioner advantage
baseline: current exact U -3.151792752703, prior raw rank2 U -3.151792750686 L -3.151888988579 variance5.946804089804434154e-6; best strict new L -3.151888604743, old allowance L -3.1518020995; beta -3.09 known k0; original gen17 q and source unchanged
change: single nested rank3 span q,Hq,H²q (orthogonal/scaled equivalents permitted). Form exact G/H/H² from complete original H^0..H^3 actions; propose one fixed 2D coefficient pair maximizing Temple quotient (beta H-H²)/(beta I-H), positive denominator checked; exact rational final Rayleigh/Temple, matched frozen rank2 raw control. No extra rank, iteration, coefficient sweep, refit, or expanded basis optimization.
gate: reproduce prior full raw moment and score exactly; all original gen20 exterior required for H² residual of H²q arm. Seek variance reduction >=50% vs frozen raw rank2, separately upper gain >=0.5 micro-t vs current Jacobi U, strict active L gain >=1 micro-t vs historical allowance, stretch strict interval <=10 micro-t. Report each gate separately. Never infer physical lower from variance alone.
budget: 2 cores/12min/2GiB soft cap; single raw rank3 proposal, no repeated run except actual proof replay by independent reviewer; bound full gen20 memory and total work before any large allocation. If hosted RSS unavailable use conservative cap or streaming, stop honestly if infeasible.
---

**Overlap check.** Actual audit25ec3f4→d9fa7cc one edited claim and log OK, zero issues. Previous fixed matched rank2 closed. New experiment changes rank3 and adds one full H² direction on unmodified old q, no replay of same rank2 optimization, no other active P30 claim. Historical coherent Krylov tests different q and energy objective. No blind/MC or external proposal changes.

**Progress.** Independent full exact PASS. Fixed rank3 U−3.151793737053, prior U gain≥.984349µt (independent exact ≥.984349907); variance reduced64.63725435% vs raw rank2. Own L−3.151827768872 fails active lower and own width34.031819µt fails stretch. Old allowance+new exact U width8.362447µt, not own strict Temple. Register upper only, no additional rank/target. Author276a1177efd50b818ce486203cafc1f3b918e5f9 and peer da635ae6c1c7a559a75b917dc7a7efac0e0047d2.
