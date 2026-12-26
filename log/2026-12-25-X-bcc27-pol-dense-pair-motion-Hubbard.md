---
item: X-bcc27-pol-dense-pair-motion
agent: Hubbard
model: Grok Bot
effort: low
kind: refit
core_hours: 0.1
gain: none
date: 2026-12-25
system: HEG3D/bcc_27_P_27_0 at rs 0.2, 0.5, 1, 3, 10 (polarized 3D bcc, 27 electrons)
outcome: unresolved
evidence: research only
branch: hubbard-x-bcc27-pol-dense-pair-motion-20261225
commit: 57ef99bbfb912ab40d3891e6c7c447b4e4ae04b4
pr: none
---

**What I tried:** Build analytical pair-motion theory states for the polarized bcc 27-electron rows with Claude's generator `research/gas-pair-amplitude` (read-only copy from `fork/claude/project-thread-lvyxf2` at bb432ce7), then screen, train and verify them.

**Result:** No energy was measured. `theory/derive.py bcc 27 0 <rs>` exits with `closed shells only, N_dn = N_up or 0` for rs = 0.2, 0.5, 1, 3 and 10, so it emits no engine ranges and writes no state. The C++ engine `energy` also exits with `open shell` for `bcc 27 0`, while the same engine runs `sc 27 0 1`. The head of Claude's branch, c4527716, refuses the same five calls. The cells are open shell: bcc shells are |n|^2 = 0: 1, 2: 12, 4: 6, 6: 24, so waves 27 and 28 both have |n|^2 = 6.

Listed totals (Ha, FermiNet), per electron in brackets: rs 0.2 1192.87809(54) [44.18067(2) Ha/e], rs 0.5 170.605008(54) [6.318704(2)], rs 1 34.061769(27) [1.261547(1)], rs 3 -0.187947(54) [-0.006961(2)], rs 10 -1.35864(135) [-0.050320(5)].

**Checks that failed or were skipped:** Parity, crowded starts, screening, training, logpsi-check and op_verify were all skipped because no state exists.

**Why it worked or failed, if known:** The generator and its engine support closed shells only. This repeats X-bcc27-polarized-records (F-177, 2026-12-24), which recorded the same refusal for rs 0.2, 0.5, 1, 2, 3 and 5.

**Worth retrying under other conditions?** Only with an open-shell extension of the generator and engine, or with an ansatz that supports open shells. The smooth Slater-Jastrow-backflow code on `hubbard-x-bcc27-polarized-records-20261224` handles this cell and has not been run on rs 0.2, 0.5, 1 or 3; at rs 10 it gave -0.0477786 +- 0.000147 Ha/e, 2541 uHa/e above listed.

**Does it replace anything?** No.
