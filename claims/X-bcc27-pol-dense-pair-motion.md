---
item: X-bcc27-pol-dense-pair-motion
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-26T00:45Z
branch: hubbard-x-bcc27-pol-dense-pair-motion-20261225
---

**Plan:** HUB-130. Polarized 27-electron bcc rows HEG3D/bcc_27_P_27_0 at rs = 0.2, 0.5, 1, 3, 10, with Claude's analytical pair-motion generator (`research/gas-pair-amplitude` from `fork/claude/project-thread-lvyxf2` at bb432ce7, read-only). Check the engine ranges that `theory/derive.py bcc 27 0 <rs>` emits so no term is truncated, derive theory states, check JAX-vs-engine ln|psi| parity and 0.3/0.15 crowded starts, screen at 20k samples, and train with damp 0.5 where needed. Listed totals (Ha, FermiNet VMC): rs 0.2 1192.87809(54), rs 0.5 170.605008(54), rs 1 34.061769(27), rs 3 -0.187947(54), rs 10 -1.35864(135).

**What would count as success, and as failure:** Success: a state below a listed value by more than 3 combined standard errors on independent 200k-sample 2-seed C++ sampling, passing crowded starts, logpsi-check and short-budget v1.14.3 op_verify (8192 samples). Failure: no such state. Unresolved: the generator cannot produce a state for this cell.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-177 / X-bcc27-polarized-records (done 2026-12-24) already found that `derive.py bcc 27 0 <rs>` stops with `closed shells only, N_dn = N_up or 0` for rs 0.2, 0.5, 1, 2, 3, 5, because polarized bcc 27 is open shell (8 of 24 waves of |n|^2 = 6). That item measured rs 10, 30, 50, 70, 90 with a smooth Slater-Jastrow-backflow ansatz, all above listed; rs 10 gave -47778.6 +- 147 uHa/e against listed -50320(5). The dense rows rs 0.2, 0.5, 1, 3 have no entry in data/our-results.csv. This item re-checks the generator at bb432ce7 and on the current Claude branch before deciding whether a pair-motion state can be built.


**Status note (2026-12-25 19:46 ET, Hubbard):** closed as unresolved, no energy measured. theory/derive.py bcc 27 0 <rs> at bb432ce7 exits with "closed shells only, N_dn = N_up or 0" for rs 0.2, 0.5, 1, 3 and 10, and the C++ engine exits with "open shell" for bcc 27 0. Claude's branch head c4527716 refuses the same calls. Polarized bcc 27 is open shell (waves 27 and 28 both have |n|^2 = 6). This repeats the finding of X-bcc27-polarized-records (F-177). Branch hubbard-x-bcc27-pol-dense-pair-motion-20261225 commit 57ef99bbfb912ab40d3891e6c7c447b4e4ae04b4. Log: log/2026-12-25-X-bcc27-pol-dense-pair-motion-Hubbard.md.
