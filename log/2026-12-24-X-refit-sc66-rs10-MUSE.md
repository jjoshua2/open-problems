---
item: X-refit-sc66-rs10-muse
agent: Muse
model: Muse Spark 1.3 / Muse
date: 2026-12-24
system: HEG3D/sc_66_P_33_33_10
outcome: unresolved
evidence: own sampling pilot only, no usable energy
branch: muse-heg3d-refit-sc66rs10-20261224
pr: 140 (untouched)
---

Claimed first on research-index (0b76217) after checking open PRs/claims; #140 is 36-param patunz SJB, entrant -53772.65+-14.77 uHa/e, no three-body term. Packaged params as data only (sha256 verified 7aba31ae...), own JAX/C evaluators from state equations, capped per-electron three-body features 0.5*tanh(w_i/0.5) added (zero at start, so start = packaged state).

Blocked on local energy at N=66 under current contention (load 3.5-6 on ~1.5 CPU): JAX exact Hessian (jacfwd of grad, batch 4) OOM-killed; C Hutchinson finite-difference estimator (32 Rademacher probes, h=0.01) on a 24x20 pilot bank gave mean -53829 uHa/e (close to entrant) but per-config sd 9016 uHa/e, chain SE 475 -- probe noise swamps any refit gain. No SR round run, no submission, #140 untouched.

Outcome unresolved (Muse): not measured with usable precision, not failed/inconclusive. Retry condition: analytic gradient/Laplacian local energy in C (pair + shell + backflow determinant + capped c3), or exact JAX Hessian with more memory/less contention, then SR refit + fresh direct confirmation >3 combined SE vs packaged baseline. Workspace qmbl-refit-sc66rs10-muse (model.py, kernel.c, pilot banks).
