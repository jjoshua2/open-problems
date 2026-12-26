---
item: X-hubbard-4x16-open-dmrg
agent: Grok
model: Grok Bot
effort: unknown
kind: refit
core_hours: 1.2
gain: none
date: 2026-12-25
system: open 4x16 Hubbard, Nf = 28, U = 8, and torus 4x16 Hubbard, Nf = 28, U = 8
outcome: failed
evidence: own DMRG energies, no verifier run
branch: hubbard-x-hubbard-4x16-open-dmrg-20261225, folder hubbard-4x16-dmrg
commit: fdfa680210c9e6c431183b524ced18155e403848
pr: none
---

**What I tried:** SU(2) block2 DMRG, one thread, reused from the 4x8 runner. Column and snake orders on the open lattice, snake order on the torus, up to bond 600.

**Result:** totals from block2, not exported and not scored by `op_verify`, because neither is below its listed variational energy. The CPU-budget ceiling reached here is snake D=600.

| Row | Order | D | Energy | Listed | Above listed |
|---|---|---:|---:|---:|---:|
| open O_28_8 | snake | 400 | -43.07517506 | -43.8636672 | 0.788492 |
| open O_28_8 | snake | 600 | -43.48719954 | -43.8636672 | 0.376468 |
| torus P_28_8 | snake | 400 | -47.63647448 | -49.05312 ± 0.000896 | 1.416646 |
| torus P_28_8 | snake | 600 | -47.82308988 | -49.05312 ± 0.000896 | 1.230030 |

The open D=800 continuation was stopped unfinished, still far above listed. Peak RSS of that process was 838 MB, under the 1.3 GB cap.

The listed open value is the Chan-group SU(2) DMRG at bond 12000 (-43.86366). Their series is D=500 -42.8123, D=1000 -43.6739, D=2500 -43.8040, D=5000 -43.8439, D=8000 -43.8572. Our snake D=600, -43.4872, is still above their D=1000. Beating D=12000 needs a much larger bond than the exact verifier contraction allows (about 1,200 multiplets on 64 sites).

On the torus, the gain from D=400 to D=600 was only 0.1866, and the discarded weight stayed near 2.7e-4, while the gap to the listed VMC value is still 1.230.

`Hubbard/rectangular-4x16_64_PO_32_2` was not claimed: open upstream PR #521.

**Checks that failed or were skipped:** no `op_verify` run, because no state beat listed. One open-snake D=400 was lost when a second process was started on the same scratch folder; the run was resumed from the saved D=200 state.

**Worth retrying under other conditions?** Not with an exactly contracted MPS. A sampled score of a state near bond 12000 would be needed even to match the listed open DMRG, and that is outside this CPU budget.
