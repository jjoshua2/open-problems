---
item: X-j1j2-square100-lowj2-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
system: J1J2/square_100_P_0.1/0.2/0.3
outcome: failed
evidence: own sampling (provisional) decisive above listed at J2=0.1; stop rule, no verifier, no PR
---

# J1J2/square_100_P low J2 — failed at 0.1, stopped

Executed Mark approval verbatim naming claude/project-thread-io6cpw
@eb08d504 research/square-j1j2 fit.py train 10x10 J2=0.1 then
0.2/0.3 if not >3sigma above + two.py/measure2.py +
entry/make_entry.py, then verify.py --upstream score + --second.
Claimed X-j1j2-square100-lowj2-approved-muse first on research-index
(23519f1), tagged Muse / Muse Spark 1.3.

J2=0.1, listed -0.631365/site:
- fit.py init=bcs sym=1 steps=150 S=4000 chains=32 seed=20261228:
  plateau E/N ~-0.6083..-0.6085, measured -0.610106(575).
- two.py 200/chain x64: host -0.609450(325), one step -0.620768,
  two steps -0.626411(158), held-out -0.626407, t=0.4777 s=0.0431.
  That is 4,954 u/site above listed, ~31 sigma.

Stop rule triggered (>3sigma above): J2=0.2/0.3 not run, no entry
packaged, no verifier score/--second, no PR, upstream untouched.
Low-J2 listed values are strong (DMRG-grade); pair+Lanczos host
variance too large here. Retry needs stronger host
(Jastrow/backflow/multi-det/neural/DMRG), not more pair training.
Artifacts: run/host01.npz, run/state01.npz, fit01.log, two01.log.
