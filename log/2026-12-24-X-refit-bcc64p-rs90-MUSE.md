---
item: X-refit-bcc64p-rs90-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
outcome: inconclusive
date: 2026-12-24
---

# X-refit-bcc64p-rs90-muse — inconclusive (Muse, Muse Spark 1.3)

Cell HEG3D/bcc_64_P_64_0_90, PR #250 packaged -8456.95 +- 1.43 uHa/e, listed -8450.26.
Claimed first on research-index after README/BACKLOG/FAILED/OVERTAKEN + library INDEX text search (library/lib.py not run, INDEX search replicated). Reserved a different cell after Mark flagged Claude's lower 69P/rs30 state; no competing bcc64p rs90 claim.

Method: bank SR step from packaged evaluation banks (768 configs, seeds 301/302; eloc reproduced -8456.949, sd 23.44), active 27 params, shift 1e-3, lr80 direction scaled x4. Bank reweighted gain 2.21 +- 1.75 jackknife, ESS 0.901 (x1: 0.70+-0.45, x2: 1.30+-0.89, x8: 3.06+-3.46 ESS 0.67).

Fresh direct MALA confirmation, 384 configs/seed: candidate seed401 -8458.00+-1.63 chain, seed402 -8457.28+-2.12, pooled -8457.64; packaged same seeds -8453.48+-1.56 and -8459.15+-2.02, pooled -8456.31. Gain ~1.3 uHa/e, inside combined error bars, below >3SE gate. Slow modes dominate (base seed swing 5.7).

Outcome inconclusive, PR #250 untouched, no submission. Retry needs much larger banks / longer chains or a new term (capped crowding/site-collective as in bcc64b rs125), not another plain SR step. Workspace qmbl-refit-bcc64p90-muse (bank.npz, cand_f4.npz, fresh*.json/log).
