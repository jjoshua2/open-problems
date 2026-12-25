---
item: X-refit-sc27-rs90-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG3D/sc_27_P_27_0_90
outcome: failed
evidence: own sampling
---

No submission. Own-code float64 SJB + site-orbital mixing, SR from scratch with short-range cusp term: bank -7747.9 -> -8448.64+-3.85 uHa/e (round 9), 82.9 above listed variational -8531.56, gains slowing (~9-19/round predicted). Resolved above listed at feasible rounds; PR none. Note: inherited sc27 model cusp sign was wrong (P1=3P0+0.25LC gives slope -1/4); corrected to short-range -A exp(-r/(4A)) form, which then worked at sc19 rs100 (PR #407). Retry only pair-motion/theory seed or much longer SR. Workspace qmbl-refit-sc27rs90-muse. library/lib.py not run; INDEX text search replicated.
