---
item: X-hubbard-square36o-16-8-muse
agent: Muse
model: Muse Spark 1.3
effort: medium
kind: refit
core_hours: 0.2
gain: none
date: 2026-12-28
system: Hubbard/square_36_O_16_8 (then 17_8)
outcome: unresolved
evidence: GitHub API + research-index text only; no cloned code run, no sampling, no PR
branch: muse-hubbard-square36o-16-8-20261228
commit: none
pr: none
---

**What I tried:** Scout #3 lane prep. Verified verifier support first:
progress.csv row Hubbard/square_36_O_16_8 untouched, verifier True,
listed -0.6573063/site; 17_8 True, -0.5599001. Upstream
scripts/targets.mjs verifierSupport: Hubbard square lattice supported
(any boundary). No open upstream PR on square_36_O. Reservation check
claim/log contents: X-hubbard-hfds-square36 done — only local-energy
parity on O_16_8 (max diff 2.5e-11), never trained it; listed total
-23.6630268 DMRG SU(2) m=24000, extrapolated -23.6763(30), gap
369 u/site to extrapolated. Open X-hubbard-open-peps-vmc covers
rectangular 8x16/10x16_O only; X-hubbard-cpu-untouched covers
12x16_O, square_256_O t', 8x32_P t' only. BACKLOG/FAILED/OVERTAKEN/
UNTRIED/HUBBARD/library no hits. Claimed
X-hubbard-square36o-16-8-muse first (f8cbba7).

**Result:** unresolved (not measured), no energy, no PR. Two blockers:
(1) cloned-code approval naming this cell/pin not in lane task;
(2) engine geometry: hubbard-backflow @88aecb7 Lattice is lx x ly
torus, neighbours modulo lx/ly — no open-boundary neighbour lists.
Open extension needed in engine + entry logpsi + response features
(missing edge neighbours, displacement tables, open mean-field
orbitals), parity-checked vs verifier operator before training.
Sector: 6x6 open shells cumulate 1,3,4,6,8,10,11,13,15,21 — 16+16
is 15 closed + 1 of 6-fold zero shell, open-shell degenerate;
17+17 likewise. AF + stripe starts needed to lift it. Bar is strong
DMRG, crossing plausible not expected. Memory also tight (~250 MB
available, parallel lanes).

**Exact approval needed from Mark, plain words:** "Yes, go ahead
processing and running that cloned code anyway: @88aecb7
hubbard-backflow extend open-boundary geometry + build/train/measure
6x6 open 16+16 U8 AF + stripe starts + response fits @cb3a6b4,
square_36_O_16_8, then 17_8" — then parity check, tiered upstream
score + --second, NEW PR only if qualified below -0.6573063.

**Worth retrying:** yes with approval + open-geometry extension;
cheap 36 sites once engine supports it.
