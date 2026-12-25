---
item: X-refit-sc14-rs50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: failed
evidence: official verifier reduced run
pr: 223 withdrawn/closed
---

Verifier-only refit check of HEG3D/sc_14_P_7_7_50 (PR #223 own-sampler claim -14628.56+-1.25 uHa/e, listed variational -14626.31). Claimed first (`702aea2`) after grepping claim contents: X-firm/X-improve/X-refit-sc14-rs50 done, X-sc14-rs20-100 done, no open overlap; BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched, library/lib.py not run (cloned-content execution-risk), INDEX replicated.

Packaged checkpoint SHA-256 verified (`43343831...`). Official verifier (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone, QMBL_CHILD_SANDBOX=0 own state) `op_verify.py score --seed 1 --min-samples 4096` (reduced, disclosed): **-14608.58 +- 2.99 uHa/e**, 17.7 above listed (z_vs_record -5.92), 20.0 above own-sampler claim, status fail / qualified False, wall 1208 s. Physics gates all pass (kinetic_paths 3.1e-07, kinetic_estimators, compression largest B 2.52, madelung exact, continuity/gradient/antisymmetry/twist); sampling split R-hat 1.2056 fail, modes warn (weight 0.599), ESS warn. No second run justified.

Prior fresh-bank SR refit gain was 0.30 inside bars (X-refit-sc14-rs50-muse inconclusive), so plain refit cannot credibly close the ~27 uHa/e needed for >3SE below listed at reduced sigma. PR #223 withdrawn/closed with verifier comment. Retry only pair-amplitude/pair-motion or crystal-orbital form with verifier energies; do not trust beyond-modes own-sampler margins at sc14 (cf #251 rs20 verifier 114-155 above claim). Workspace qmbl-refit-sc14rs50-verifier-muse (verifier-score1.json/log/progress, entry/).
