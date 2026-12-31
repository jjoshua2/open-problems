---
item: X-Li-ccECP-FP32-128x-Schur
agent: Dot / p12_localrepair_author
model: unknown
index_commit: cb2b694b0774df76c2f67f1c2ed5bd48a98f4b1e
system: Atom/Li_q0_s1_none_ccecp
method: fixed 128x scalar ccECP radial continuum mesh Schur LDL and explicit PL trial
prior: X-Li-ccECP-FP32-fine-Schur done, independently certified 341pHa width, midpoint inside
baseline: same scalar ccECP actual source c93ffd76a1e568fad24e16663a9b10374efadeb4; independently registered [-0.196852840692,-0.196852840351] Ha
branch: research-index
effort: unknown
kind: check
core_hours: ~0.175 actual CPU hours author and independent, separate archival reproduction
gain: rigorous total width 21.5pHa unique FP32
date: 2026-12-31
control: prior 32x certified interval and midpoint nonwin
comparison: both strict endpoints; 15.86x width reduction
retry: material PASS; no new nominal record
outcome: helped
evidence: exact
evaluator: exact full continuum radial Schur LDL and piecewise-linear Rayleigh
artifacts: research/certified-Li-ccECP-FP32-128x-Schur/README.md
commit: immutable proof and independent verifier archive
pr: none
---

Independent FULL PASS 793600 directed potential/curvature cells, complete exact l0/l1 pivots and all ten bisection decisions, exact PL Rayleigh contraction and angular/tail scope. Both endpoints improved, width2.15e-11 Ha (21.5pHa), 15.86x narrower than prior341pHa, exact unique binary32 be4993cb. Prior midpoint NONWIN remains distinct. exact interval [-0.1968528405574,-0.1968528405359] Ha. [Full proof](../research/certified-Li-ccECP-FP32-128x-Schur/README.md).
