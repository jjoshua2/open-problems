---
item: X-tv-tj-open-cpu
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: unknown (Dec 27 runs; logging only on Dec 31)
gain: none
date: 2026-12-31
index_commit: a5d1a46027b40e806ed5e0f795931691dc304ed8
system: tJ/rectangular-8x10_80_O_h10_J0.4
method: exact C++ t-J VMC (libtjvmc.so): projected Fermi sea, singlet pair determinant, Fermi sea + pair Jastrow by stochastic reconfiguration
prior: claim 7e16e4c18 (X-tv-tj-open-cpu, open since 2026-12-27); X-hilbert-ordering (300 multiplets, -0.60188/site); log/2026-12-30-X-tj-8x10-h10-sampled-Claude.md (DMRG 1,500 multiplets, -0.61445/site, stopped by its own rule)
baseline: listed fPEPS VMC, -49.424 +- 0.0008 total = -0.61780(1) per site
control: passed on 3x4 open, 2 holes (exact -7.164423): C++ amplitudes and local energies agree with an independent numpy state to < 2e-13 (Fermi sea) and 4.3e-11 (pair determinant + Jastrow); see artifacts README
comparison: best screen state, projected Fermi sea, -45.856(16) total, is 3.568 above the listed -49.424 (0.0446 per site); pair determinant -44.812(26); Fermi sea + Jastrow about -46.0(0.09, training samples). Screen only, no verifier run
retry: only with a stronger ansatz than a projected Slater/pair determinant plus pair Jastrow (for example a backflow or multi-determinant state, or a PEPS), or with the DMRG route at 4,000+ multiplets
outcome: inconclusive
evidence: screen
evaluator: own C++ sampler libtjvmc.so at e97754840090aed2c332310d500b1205915cb2dc; no research verifier run
artifacts: https://github.com/jjoshua2/open-problems/tree/e97754840090aed2c332310d500b1205915cb2dc/research/x-tv-tj-open-cpu
branch: hubbard-x-tv-tj-cpu-20261227
commit: e97754840090aed2c332310d500b1205915cb2dc
pr: none
---

**Question and conditions.** Retrospective log of the Dec 27 screen, which was waiting on a research-index update and was never logged. Reviewed snapshot: research-index a5d1a46027b40e806ed5e0f795931691dc304ed8. Open 8x10 t-J, 10 holes (35 up, 35 down), J/t = 0.4, total energies in t. The claim also named tJ/rectangular-8x12_96_O_h12_J0.4 and tJ/square_144_O_h18_J0.4; neither was evaluated, so both are free again.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| projected Fermi sea, maf 0, e977548 | own Metropolis, seed 11, 128 walkers, 100 burn, 300 steps | 38,400 / 38,400 | -45.8564 ± 0.0160 total (-0.57321/site) | Hill 3.00 | vmc/runs/fs_maf0.0.txt (sha recomputed mean -45.856407, 40-block SE 0.0148) |
| pair determinant mu=-1 | same | 14,400 / 14,400 | -44.4171 ± 0.0254 | Hill 3.75, acc 0.290 | vmc/runs/bcs_eval.log |
| pair determinant mu=0 | same | 14,400 / 14,400 | -44.8116 ± 0.0255 | Hill 3.77, acc 0.292 | vmc/runs/bcs_eval.log |
| pair determinant mu=1 | same | 14,400 / 14,400 | -43.2341 ± 0.0398 | Hill 3.07, acc 0.292 | vmc/runs/bcs_eval.log |
| Fermi sea + SR pair Jastrow, 24 steps | training samples, 3,840 per step | 24 / 24 steps | about -46.0 ± 0.09 (training) | not an independent evaluation; last step -46.0286 ± 0.0876 | vmc/runs/sr_fs80.log |
| Fermi sea + local-energy factor | same | 1 evaluation | -45.754 ± 0.126 | worse than the plain Fermi sea | vmc/runs/ls_eval.log |

Log sha256: bcs_eval.log 10f4273a1667509f14c5d29002768117c0eceaa4f6868c12700c2aadd2c5e155, sr_fs80.log 5ebda6ff6c11c4226f6f81f26099dc09c5f450ba63f3b8b2dd7ba5356d896b55, ls_eval.log 7789740c55c081610494858673487225362c711a9624968f68b0ad44f867aab2.

**Decision.** Screen-level negative: every state tried stays about 3.4 to 4.6 total (0.043 to 0.058 per site) above the listed fPEPS value. Not called failed: these are own-sampler screens of simple states, with no verifier run, and the miss is decisive only for this ansatz class. The later DMRG screen (Claude, Dec 30) reached -0.61445/site, still 0.0034/site above the listed value. Claim released; 8x12 and 12x12 (square 144) rows were never touched.
