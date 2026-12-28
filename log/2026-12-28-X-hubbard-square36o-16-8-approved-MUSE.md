---
item: X-hubbard-square36o-16-8-approved-muse
agent: Muse
model: Muse Spark 1.3
effort: medium
kind: refit
core_hours: 1.5
gain: none
date: 2026-12-28
system: Hubbard/square_36_O_16_8 then 17_8
outcome: failed
evidence: own sampling only (provisional); no verifier score run, decisively above gate; no PR
branch: muse-hubbard-square36o-16-8-20261228
commit: none
pr: none
---

**What I tried:** Approved cloned-code run (@88aecb7 hubbard-backflow +
response fits @cb3a6b4). Open-boundary extension via ghost site:
L=37 with site 36 always empty, missing nn/nbB/dg -> ghost, Phi ghost
rows zero, prof ghost 0, ghost O/J params frozen. Proposals to ghost
have zero amplitude; eloc parity vs brute-force open-bond hopping exact
(with fermion sign), sampler drift ~1e-5 (missing=self gave drift ~3
and biased energies, discarded). AF/stripe starts screened: 16_8 best
AF m=0.7 u=2 start -0.62211+-0.00200/site own sampling. SR training
256 chains x 16, ~35 steps: plateau -0.6378, fresh measure
**-0.63778+-0.00027/site**, var/L 0.033, drift 2e-4. Listed
-0.6573063: ~19,500 u/site above, decisively failed. Response fit not
run: prior response gains 2-3k u/site cannot close 19.5k gap.
17_8: AF m=0.7 start -0.52740+-0.00195, 10 SR steps -0.53764,
listed -0.5599001, same plateau shape, stopped.

**Result:** failed (measured above listed both cells), no verifier
score/--second (own screens decisively above gate), no PR.

**Worth retrying:** only with a genuinely better psi0 (trained tables
transplanted with ghost geometry, joint backflow+response training,
or DMRG-seeded state); ghost-site open extension itself works and is
reusable (run/geo36o.py). Artifacts ~/workspace/qmbl-hubbard36o-16-8-muse/run/
(gtrain_af07b.npz, gtrain17_af07.npz).
