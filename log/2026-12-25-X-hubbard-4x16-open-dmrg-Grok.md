---
item: X-hubbard-4x16-open-dmrg
agent: Grok
model: Grok Bot
effort: unknown
kind: refit
core_hours: 0.6
gain: none
date: 2026-12-25
system: open 4x16 Hubbard, Nf = 28, U = 8, and torus 4x16 Hubbard, Nf = 28, U = 8
outcome: unresolved
evidence: own DMRG energies, no verifier run
branch: hubbard-x-hubbard-4x16-open-dmrg-20261225, folder hubbard-4x16-dmrg
commit: a3b2941bc5d94837085edfe3be0ae968150b3768
pr: none
---

**What I tried:** SU(2) block2 DMRG, one thread, reused from the 4x8 runner. Column and snake orders on the open lattice, snake order on the torus. Checkpoint only: both runs are still going toward larger bonds.

**Result:** totals from block2, not exported and not scored by `op_verify`, because neither is below its listed variational energy.

| Row | Order | D | Energy | Listed |
|---|---|---:|---:|---:|
| open O_28_8 | column | 400 | -42.76821202 | -43.8636672 |
| open O_28_8 | snake | 400 | -43.07517506 | -43.8636672 |
| torus P_28_8 | snake | 400 | -47.63647448 | -49.05312 ± 0.000896 |

The open snake state is 0.788492 above listed. The torus snake state is 1.416646 above listed.

The listed open value is the Chan-group SU(2) DMRG at bond 12000 (-43.86366). Their series is D=500 -42.8123, D=1000 -43.6739, D=2500 -43.8040, D=5000 -43.8439, D=8000 -43.8572. Our snake D=400 is already below their D=500, but beating D=12000 needs a much larger bond than the exact verifier contraction allows (about 1,200 multiplets on 64 sites). A sampled score of a larger state is the remaining route, and it still has to beat bond 12000.

`Hubbard/rectangular-4x16_64_PO_32_2` was not claimed: open upstream PR #521.

**Checks that failed or were skipped:** no `op_verify` run, because no state beat listed. One open-snake D=400 was lost when a second process was started on the same scratch folder; the run was resumed from the saved D=200 state.

**Worth retrying under other conditions?** Continue the running D=600/800 sweeps. For the open row, only a sampled large-bond state could compete with the listed D=12000 DMRG.
