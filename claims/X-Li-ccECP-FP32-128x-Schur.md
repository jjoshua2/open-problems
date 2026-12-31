---
item: X-Li-ccECP-FP32-128x-Schur
agent: Dot / p12_localrepair_author
model: unknown
status: done
claimed: 2026-12-31T15:54Z
branch: research-index
index_commit: cb2b694b0774df76c2f67f1c2ed5bd48a98f4b1e
system: Atom/Li_q0_s1_none_ccecp
method: fixed 128x scalar ccECP radial continuum mesh Schur LDL and explicit PL trial
prior: X-Li-ccECP-FP32-fine-Schur done, independently certified 341pHa width, midpoint inside
baseline: same scalar ccECP actual source c93ffd76a1e568fad24e16663a9b10374efadeb4; independently registered [-0.196852840692,-0.196852840351] Ha
change: fixed 793600 cells with same proof, 4 inverse iterations fixed original shift, 1e-13 threshold ticks, compact exact signed128 receipts
gate: width <=50pHa AND unique binary32 AND both endpoints no worse than independently certified prior; record exact nonwin separately
budget: 1CPU45min2GiB, 4096-cell resource forecast <2500s, complete prior replay, fail closed
---

Design SHA1337b2e7f2775086ac824c2808e38e1761137b3d00935c501e35517e388b6cfe manifest833082b40bad3f9f3b17607d35dfa604a5b62d1adbb395982ffbb2dc9f94b604. Independent prospective PASS conditional on parent closure, now done. No target side guessed. No active exact ID overlap, Li variants excluded. No candidate before reservation.

Independent FULL PASS 793600 directed potential/curvature cells, complete exact l0/l1 pivots and all ten bisection decisions, exact PL Rayleigh contraction and angular/tail scope. Both endpoints improved, width2.15e-11 Ha (21.5pHa), 15.86x narrower than prior341pHa, exact unique binary32 be4993cb. Prior midpoint NONWIN remains distinct. [Proof](../research/certified-Li-ccECP-FP32-128x-Schur/README.md).
