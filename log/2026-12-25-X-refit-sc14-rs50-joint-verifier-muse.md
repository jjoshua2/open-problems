---
item: X-refit-sc14-rs50-joint-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_14_P_7_7_50
outcome: failed
evidence: official verifier reduced score
---

No submission. Joint SR refit retry seeded from enhanced state
(extra-only verifier -14614.78+-3.12, 11.5 above listed -14626.31):
base+extra (236 params incl. 20 new smooth scales, zero-init) trained
own sampler only, larger bank (128 chains, 1024 configs), active-subset
SR with column scaling, inert params frozen (rms<0.005; an earlier
unfrozen run exploded theta crowding a=50 to 1.3e7 and slumped --
discarded, trap logged here), per-block delta caps, ESS/dla screens.
Best candidate eps 0.03 eta 0.04, validation reweighted gain 2.71
uHa/e (training screen only, not an entry energy).

**Verifier energy only** (approved main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2), op_verify.py score seed 1, reduced 4096 samples:
**-14617.69+-3.04 uHa/e**, status fail / qualified False
(split R-hat 1.2161 fail, ESS/modes warn; all physics gates pass
incl. kinetic_paths, kinetic_estimators, compression, continuity,
Madelung), **8.6 above listed -14626.31**. Gain vs extra-only state
2.9, consistent with screen; joint refit closes only ~1/4 of gap.
No --second (above listed, no claim), no PR. Tiered verifier rule
(Mark 2026-12-25) logged separately; a submission would have needed
8k-16k qualified disclosed run.

Retry only pair-amplitude/pair-motion or crystal-orbital form;
plain joint SR of this family saturates ~-14618 verifier.
Workspace qmbl-refit-sc14rs50-joint-verifier-muse.
library/lib.py not run (cloned-content execution-risk); INDEX text
search replicated.
