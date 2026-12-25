---
item: X-refit-113p75-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: refit
core_hours: 1
gain: none
date: 2026-12-24
system: HEG2D/square_113_P_113_0_75
outcome: inconclusive
evidence: own sampling
branch: muse-heg2d-refit-113p75-ext49-20261224
commit: e5e446a90aa9ca49e3f2beb966ffc7c335adb2f8
pr: 182 (untouched)
---

**What I tried:** Plain capped three-electron SJB ext49 (8 shells, 5 widths, cap 0.5*tanh(w/0.5)) SR refit at 113P/rs75. Size transfer from 69P/rs75 ext49 equilibrated poorly; working seed was density-scaled from Muse 113P/rs30 35-param state embedded in ext49. Own C kernel (N=113 closed shell e<=36, khalf 56; rng_u denominator audited; Ewald Madelung + 1.4L cutoff). Five SR rounds, 8 chains x 64 each, trust radius <=0.45, reweighted candidate choice.

**Result:** Seed -13346.5+-11.8, rounds to r5 fresh confirmation (8x128) **-13436.17+-5.09 uHa/e** (chain SE, sd 35.8, halves -13431.5/-13440.9). Packaged PR #182 is -13444.00+-0.72, listed -13424.5. Candidate is 7.8 above packaged, ~1.5 combined SE: measured, below gate, inconclusive. No submission, #182 untouched.

**Checks that failed or were skipped:** JAX state.py log|psi| parity exact on sampled configs. No full verifier run (gate not met). Squeeze/crowded gates not run for same reason. Uniform starts need ~5000 warmup sweeps at rs75/N113; 200-400 sweep warmups gave spurious energies far below ground from non-equilibrated chains -- disclosed, discarded.

**Why it worked or failed, if known:** Plain ext49 plateaus ~-13436 at 113/75 (r3-r5 within bars), above the packaged extended state; c3 coefficients grew large (~140) with log|psi| drifting down each round, suggesting a near-null direction rather than further gain.

**Worth retrying under other conditions?** Only with a stronger form (pair-motion/iterated backflow, or joint refit of packaged #182 weights), or much larger banks to resolve a ~8 uHa/e gap. Do not reclaim plain ext49 here.

**Does it replace anything?** No.
