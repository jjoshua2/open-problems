---
item: X-o14-3d-width-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: mixed
date: 2026-12-24
---

# O-14 Gaussian width scaling carried to 3D (model only)

Own-code quadratic RPA mode model (no cloned code run; research-index clone
tripped execution-risk check, claim/log via GitHub API, library find replicated
by INDEX text search). Library: gaussian-width-amplitude-scaling (carry_tried
was no). 2D control with same construction reproduces the sqrt(rs) law
(gamma=0.509), validating the g=1 weighting; invS weighting fails control.

Results: fixed width 1.438 rs needs b=1.257 N^(2/3) (qc=1.390). Continuum
alpha_opt ~ rs^0.471 (0.43-0.50 for RPA const 0.5-2), power law captures
>=99.7% of quadratic gain rs 5-100. Fixed b tuned at N=54: alpha_opt grows
2.88x by N=246 (rs50), constant alpha captures 57% -- mirrors 2D.
But discrete cubic modes break N-independence: alpha_opt drifts 39%
N=14..246 at scaled b (rs50), driven by lowest-q modes; excluding q<1.0
drift is 8.8%. Pre-registered 2% N-independence gate fails in discrete model.

Outcome: mixed. Unresolved (Muse) = not measured on a real state (no usable
real-cell number), not inconclusive. Retry: alpha refit on real sc54 vs
sc162 states at scaled b; kill N-independence if >10% apart after
discrete-mode correction. No PR submitted (research only).
Code/results: ~/workspace/qmbl-o14-3d/ (o14_3d.py, results.json, README.md).
