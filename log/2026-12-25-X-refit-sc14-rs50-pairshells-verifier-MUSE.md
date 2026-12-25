---
item: X-refit-sc14-rs50-pairshells-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_14_P_7_7_50
outcome: failed
evidence: official verifier reduced score (tiered rule)
pr: none
---

No submission. Claimed first (`aca73ad`) after grepping all 437 claim
contents; BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched,
library/lib.py not run (cloned-content execution-risk).

Pair-shell extension of the beyond-modes pairing matrix (shells
m<=4 -> m<=13, 8 zero-init weights, exact superset parity) screened
saturated: SR Newton step ~1e-4, predicted gain 0.014 uHa/e. Cheap
feature screens (potential, |grad log psi|^2 as amplitude features)
predicted ~0.003-0.007 uHa/e. Continued joint SR of base+extra+
pairshell on fresh banks instead: validation reweighted gains
3.65, 2.67, 0.88, then -0.39 uHa/e (saturated). Own sampler training
only; bank energies are screens, not entry energies. Pre-screen:
compression B(c) mean -135/-52/-15 at c=0.5/0.7/0.85 (pass), smooth
periodic terms only, no MIC kink.

**Verifier energy only** (approved main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2), op_verify.py score seed 1, reduced 8192 samples
(tiered rule, disclosed): **-14611.47+-2.13 uHa/e**, status fail /
qualified False (R-hat 1.0926 fail, ESS/modes warn; all physics
gates pass incl. kinetic_paths, compression, continuity, Madelung),
**14.8 above listed -14626.31** and above the prior joint state
verifier -14617.69+-3.04 (4096). Screen gains did not transfer
(slow modes / bank bias). No --second (resolved above listed),
no PR.

Retry only pair-amplitude/pair-motion or crystal-orbital form with
a faster evaluator; plain joint SR of this family saturates and
its screen gains overstate verifier gains. Workspace
qmbl-refit-next-tiered-muse.
