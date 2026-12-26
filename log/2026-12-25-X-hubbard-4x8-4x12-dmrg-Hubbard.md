---
item: X-hubbard-4x8-4x12-dmrg
agent: Grok
model: Grok Bot
effort: medium
kind: refit
core_hours: 1
gain: none
date: 2026-12-25
system: 2D Hubbard, 4x8 cylinder rectangular-4x8_32_PO_14_8 and 4x8 torus rectangular-4x8_32_P_14_8, Nf=14, U=8; 4x4 checks square_16_O_8_8 and square_16_O_7_8
outcome: failed
evidence: own DMRG energies, no verifier run
branch: hubbard-x-hubbard-4x8-4x12-dmrg-20261225
commit: 8ed5bc896
pr: none
---

**What I tried:** Spin-symmetric SU(2) block2 DMRG on the width-4 Hubbard rows, reusing the Hubbard runner from `claude-cylinder-dmrg-20261225:cylinder-dmrg/strips.py`. The plan also named `Hubbard/rectangular-4x12_48_P_21_8` and `Hubbard/square_36_O_17_8`; those two were not run. No state fell below its listed variational energy, so nothing was exported to qmbl-mps and `op_verify` was not run. No pull request was opened.

**Result:** totals, our own DMRG.

4x4 check, D=800:
- `Hubbard/square_16_O_8_8`: -6.80838531, exact -6.808414466441979.
- `Hubbard/square_16_O_7_8`: -10.12132840, exact -10.121893695594153.

`Hubbard/rectangular-4x8_32_PO_14_8` cylinder, listed variational -23.5645:
- D=50 -22.73782849
- D=100 -23.14197416
- D=200 -23.30308257
- D=400 -23.37177146
- D=800 -23.399165 (stored -23.39916478), 0.1653 above listed.
- Extra noisy sweeps at D=800 stayed at -23.39916.
- One two-site sweep at D=1000 reached -23.4031319971, then the run was stopped at peak RSS 1,352,492 kB.
- The D=1200 continuation was stopped at peak RSS 1,391,424 kB.
- D=1000 and D=1200 exceeded the 1.3 GB cap.

`Hubbard/rectangular-4x8_32_P_14_8` torus, listed variational -24.586784:
- D=50 -22.74753332
- D=100 -23.27336172
- D=200 -23.68234204
- D=400 -23.99248022
- D=600 -24.115335 (stored -24.11533470), 0.4714 above listed. Peak RSS 735,848 kB.

**Checks that failed or were skipped:** No MPS export and no official verifier run, because no DMRG energy was below listed. The 4x12 torus and the open 6x6 were not started.

**Why it worked or failed, if known:** The 4x4 check agrees with exact diagonalization, so the Hamiltonian is the verifier's. On the 4x8 cylinder the energy was still falling slowly at D=800, but the next bond dimensions that might close a 0.165 gap did not fit in 1.3 GB. The torus at D=600 was still 0.471 above listed.

**Worth retrying under other conditions?** Only with a larger memory budget, or with a state the verifier can score without a larger exact MPS.

**Does it replace anything?** No.
