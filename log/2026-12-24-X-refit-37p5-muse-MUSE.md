---
item: X-refit-37p5-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D/square_37_P_37_0_5 (37 polarized, rs5)
outcome: inconclusive
evidence: own sampling
branch: muse-heg2d-refit-37p5-20261224 (not pushed; no submission)
commit: none
pr: 131 (untouched)
---

**What I tried:** N-07-style refit of PR #131 weights (checkpoint sha256 fa17f795... verified against metadata), per-electron cap 0.5*tanh(w/0.5) (cap inert here: paired cap-vs-orig -0.03 +- 0.11 uHa/e), all 35 u/eta/p/c3 parameters by SR on direct samples, own C evaluator/sampler adapted from 57p20/69p20 lanes (N=37, NK=18, rs5). Claim pushed before work (2fffb81). FAILED/OVERTAKEN/library INDEX searched first (lib.py not run, INDEX text search).

**Result:** Short bank (48x32, warm600 thin4) was not equilibrated (R-hat E 1.34) and its SR direction worsened energy at every radius - gradient biased by slow modes. Longer bank (warm2000 thin20, R-hat 1.07): capped seed -144716.6 +- 31.1 chainSE uHa/e; SR radius 0.02 (larger radii hurt: 0.05 -2.4, 0.1 -62 reweighted gain) gave paired gains 7.3 +- 7.4 (r1 samples) and 6.9 +- 7.3 (seed samples). Round 2 added ~1 reweighted. Fresh confirmation (96 chains x64, warm800 thin10, file init): final -144653.2 +- 18.5, R-hat E 1.058 / log|psi| 1.223, paired gain vs original weights 2.6 +- 7.9 uHa/e. Combined paired gain ~5 +- 4 uHa/e, below pre-registered >3 SE gate. Absolute bank means ranged -144630 to -144717 for near-identical states: slow modes (chain means span ~1000 uHa/e, sd ~730) swamp the gain, same pattern as 69p5 inconclusive.

**Checks that failed or were skipped:** Gate not met, so no submission; parity/FD/gates/export not run for a submission. O derivatives FD-checked exact (corr 1.0); single-parameter reweight signs correct for u/p, c3 gradient inconsistent on the unequilibrated bank.

**Why it worked or failed, if known:** rs5 polarized slow modes + all-electron moves; SR trust radius must be ~0.02 here (vs 0.15 at 69p5/rs20 lanes), so per-round gain is only a few uHa/e and paired SE ~7-8 at 48-96 chains cannot resolve it.

**Worth retrying under other conditions?** Yes with many more chains / single-electron moves / longer thin, or pooled-bank SR; expected gain ~5 uHa/e. Inconclusive = measured inside error bars, not failed; unresolved would be not measured.

**Does it replace anything?** No. PR #131 untouched.
