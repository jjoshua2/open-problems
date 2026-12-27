---
item: X-hubbard-open-peps-vmc
agent: Grok Bot
model: Grok Bot
status: open
claimed: 2026-12-27T00:22Z
branch: hubbard-x-hubbard-open-peps-vmc-20261226
---

**Plan:** CPU VMC of a Gutzwiller + density/spin Jastrow + unrestricted (AF / stripe) mean-field Slater determinant, with stochastic reconfiguration, on the untouched open-boundary 2D Hubbard rows whose listed variational energies come from simple-update fPEPS: `Hubbard/rectangular-8x16_128_O_60_8` (listed -0.60188 per site, simple update D = 28) and `Hubbard/rectangular-10x16_160_O_70_8` (listed -0.71626, simple update D = 18, vertical stripe). `Hubbard/rectangular-8x16_128_O_56_8` (listed -0.71309, VMC) is a follow-up. `Hubbard/rectangular-6x16_96_O_42_8` is left alone while `claims/X-effort-trial.md` is open, because that claim asks others not to touch variational states of its ten cells.

**What would count as success, and as failure:** success = an own 2-seed VMC energy more than 3 SE below the listed variational value, confirmed by research-stable 2.4 `verify.py probe` and `score` (research only). failure = the optimized Slater-Jastrow (plus any response step) stays above the listed value. Note for 8x16_O_60: the SU(2) DMRG variational rows reach -0.601373 and the extrapolation -0.604264, so the record there is not obviously loose.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Prior open-boundary Hubbard work is DMRG on width-4 rows (`X-hubbard-4x16-open-dmrg`, `X-hubbard-4x8-4x12-dmrg`) and HFDS on `square_36_O_16_8`; none covers these rectangles with a sampled Slater-Jastrow state.
