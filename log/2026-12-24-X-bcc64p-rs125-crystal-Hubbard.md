---
item: X-bcc64p-rs125-crystal
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/bcc_64_P_64_0_125 (polarized bcc 64-electron Wigner crystal, rs 125)
outcome: unresolved
evidence: research only
branch: hubbard-x-bcc64p-rs125-crystal-20261224
commit: 0417cdd04aac5fcfb2521031ce9194576c6642db
pr: none
---

**What I tried:** Claimed at 2ee1b56f (no open PR or claim for 64_0_125; library bcc-crystal-state-3d / bcc64-crystal-state read; Muse rs90 PR #250 and rs100 refit logs read). Wrote our own JAX float64 copy of the PR #159/#250 SJB polarized bcc64 crystal (27 active params), plus MH VMC and damped normalized SR scripts. Prepared three starts from the polarized rs90 (#250) parameters: verbatim (A90), log_alpha shifted by -1.5 ln(125/90) (B90la), linear rs extrapolation from pol80/pol90 (Cext).

**Result:** No energy for this cell yet. Hamiltonian check passed before any sampling: log psi matches the PR #250 state.py to 2.3e-13, and our local energy matches the verifier's to 5.6e-17 Ha. The one finished start VMC (A90, 24 chains x 12 draws, seed 109) gave -5557.77 +- 56.23 uHa/e with sd 316 and split R-hat 2.18, which is not the energy of the state: configurations drawn near the lattice sites have local energies of about -6210 to -6350 uHa/e, and a traced chain starts near -6250 and drifts to about -5500 within ~100 sweeps. The verifier's own local energy on the sampled configurations agrees with ours, so the sampler is the suspect; cause not found yet. Listed -6243.09(3) uHa/e, projected -6259.2.

**Checks that failed or were skipped:** B90la and Cext start VMCs were killed while compiling (the unrolled electron loop made compiles take minutes and ~2.9 GB; rewritten with fori_loop). No SR training, no crowded/compressed-start checks, no packaging, no verifier run.

**Why it worked or failed, if known:** Unknown sampler drift (see above).

**Worth retrying under other conditions?** Yes: debug the MH sampler, then evaluate the starts and SR-train. Code and data: research/x-bcc64p-rs125-crystal on the branch.

**Does it replace anything?** No.
