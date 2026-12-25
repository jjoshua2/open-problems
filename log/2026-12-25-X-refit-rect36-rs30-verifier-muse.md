---
item: X-refit-rect36-rs30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: failed
date: 2026-12-25
---

**Cell:** HEG3D/rect-3x3x2_36_P_18_18_30, listed variational total -0.8181196 Ha (-22725.54 uHa/e, MP-NQS).
**Method:** 54-param smooth SJB (spin-resolved exact cusps, bounded backflow/Fourier, capped crowding, smooth-cutoff MIC pair terms, smooth periodic spin-resolved crowding/pair terms), seeded from Muse rect36 rs50 polyak params as data, 12 SR rounds own sampler (training only).
**Official verifier only** (merged checkout ccc7b8b = approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2), score seed1 min-samples 8192:
- final params: -22437.63 +- 8.43 uHa/e, status fail, qualified False, R-hat fail; 287.9 uHa/e above listed.
- polyak params: -22452.87 +- 7.42 uHa/e, status fail, qualified False, R-hat fail; 272.7 uHa/e above listed.
No score --second (resolved far above listed), no PR submitted. Own-sampler bank energies were far lower (slow modes / chain-subset bias found and fixed in candidate selection); not quoted as results.
**Outcome: failed** (resolved above listed by verifier). Workspace ~/workspace/qmbl-refit-rect36rs30-verifier-muse (model.py, train.py, train.log, verifier-*.json/log).
