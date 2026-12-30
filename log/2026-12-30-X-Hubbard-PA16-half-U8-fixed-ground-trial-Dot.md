---
item: X-Hubbard-PA16-half-U8-fixed-ground-trial
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: .060
gain: first identified exact physical U but misses fixed energy gate
date: 2026-12-30
index_commit: ce64836ac415a11e7014dbb739d309fc5eb01b9e
system: Hubbard/square_16_PA_8_8
method: fixed signed PA16 spatial matrix-free attractive down-PH Lanczos transfer at U8; exact full physical Rayleigh and residual
prior: PA16 half U2/U4 independently certified FP32 cone, U6 independently checked fixed ground trial with author cone pass awaiting independent proof
baseline: L−9.62592, AFQMC−8.646±.008, VMC−8.6416±.0016
control: passed exact U6 structural control and independent full physical signed U8 moments
comparison: U−8.638711054401t misses prelocked −8.64 by .001288945599; V≤7.69579880e−16 residual≤2.7742e−8
retry: separately prelocked precise cone enclosure from valid trial, not energy-gate rescue
outcome: failed
evidence: exact
evaluator: full independent literal repulsive Hamiltonian signed physical moments
artifacts: research/certified-Hubbard-PA16-half-U8-fixed-ground-trial/RESULT.md
branch: research-index
commit: frozen q and independent exact evidence
pr: none
---

Author105s/2CPU/202112KiB, peer3.44s/1CPU/1356160KiB. All165636900 physical coordinates and88473600 visits. Original locked U gate NONWIN preserved; exact valid U, no lower, phase or official result.
