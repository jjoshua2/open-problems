---
item: X-refit-bcc64b-rs100-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG3D/bcc_64_P_32_32_100 (balanced bcc 64e crystal, rs100)
outcome: helped
evidence: own sampling
branch: muse-heg3d-refit-bcc64b-rs100-20261224 (code+checkpoint); submit-heg3d-bcc64-32-32-100-sjb-crystal-20261222 (entry)
commit: a4dce1ef14e5d017214c94a458be51ba10c0cd0b
pr: 156
---

**What I tried:** SR refit of all 49 parameters of the 49-parameter Slater-Jastrow-backflow bcc Wigner crystal at rs100, starting from the packaged PR #156 weights (claimed -7676.79 +- 1.09 uHa/e; Q-04 full-check -7676.39 +- 0.14; listed variational -7671.29 +- 0.08). Own analytic local energy/sampler written from the state equations read as text (packaged params as data only, no cloned code run; library/lib.py not run, INDEX text search replicated). FD checks: grad err 4e-9, lap err 1e-11, Madelung exact (-8959.2926 uHa/e), cusp slopes exact, wrap/exchange ~6e-14, own-JAX parity 4.5e-13. SR: 21 iterations total (lr 40->14, shift 5e-3, cap 0.6, 384 configs/iter, MALA B=32), all 49 parameters. Claim dc7ff99 pushed before work.

**Result:** Fresh direct MALA, chain-mean SEs: previous weights -7676.52 +- 0.90 uHa/e (seeds 401/402, 1536 configs, R-hat 1.06); refit **-7679.40 +- 0.69 uHa/e** (seeds 403/404, 1536 configs, R-hat 1.03). Paired common-random-number chains: gain **2.81 +- 0.68 uHa/e** (4.1 SE, above the pre-registered >3 SE and >0.3 gate); paired reweighting on the baseline bank 3.38 +- 2.92 (jackknife, consistent). Margin vs listed variational now 8.11 uHa/e. PR #156 updated in place (Grok origin + Muse refit disclosed, own sampling / no full verifier for refit weights disclosed, shared agents.json sha256 1e93aff replicated via API), CI validate PASS (head ccef97b). Checkpoint params.npz sha256 3e1ae6e8e7ec0bd1e589f3a357785f922a56edfd8798b3475e2bc77b8fdf8150 on branch muse-heg3d-refit-bcc64b-rs100-20261224; state.py unchanged (no erf/asinh, .npz only).

**Checks that failed or were skipped:** No full verifier run for the refit weights (disclosed in entry; QMBL re-measurement decides). Gates passed: compression worst B -0.038 (cap 28.54), crowded tight-start -7675.90 +- 2.48 (consistent, slow mixing R-hat 1.15), squeeze-start -7679.39 +- 1.78. First CI validate failed only on metadata date vs folder date; fixed.

**Why it worked or failed, if known:** The packaged weights had only 12 SR iterations from a transferred start; the energy gradient at rs100 was still well above sampling noise, and 21 further SR iterations at the cell itself gained ~2.8 uHa/e - unlike the polarized rs100 cell, which plateaued above its listed value.

**Worth retrying under other conditions?** Gradient norm had not fully vanished; more SR iterations / larger banks might gain a further fraction of a uHa/e. A full verifier run (Q-04 style) on the refit weights is the obvious next check.

**Does it replace anything?** Updates PR #156 weights/energy in place; our-results row for HEG3D/bcc_64_P_32_32_100 updated to the refit sampling value.
