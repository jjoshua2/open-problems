---
item: X-refit-sc14-rs20-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-25
---

Further SR refit of PR #251 HEG3D/sc_14_P_7_7_20 (196-param beyond-modes,
previous -32490.7+-11.4 uHa/e own sampling, listed -32455.3).

- Round 1: 6 fresh-chain big-bank SR steps, eta=6, shift 0.02, 96 chains,
  3072 configs/step, field constant frozen, seeds 2026122800-05.
  Fresh direct (4 seeds, 16384 configs): -32476.06+-13.91 seed SEM.
  Paired reweighting vs previous checkpoint on same banks (ESS 0.993-0.994):
  gain 4.51+-0.98 uHa/e (per bank 6.22/5.53/4.54/1.75).
  Anchored -32495.24+-11.48; combined -32487.47+-8.86, margin 32.17 below listed.
  Gates pass: compression monotone (13.47@1.0, 0.48@0.6, -172.90@0.15),
  compressed/crowded starts return, symmetry 3.6e-15/1.5e-13,
  kinetic diff 83.1+-126.4, R-hat logpsi ~1.14 (slow mode disclosed).
- Round 2 eta=18 from round-1 candidate: REJECTED/inconclusive.
  Fresh -32478.91 (seed SEM 6.67, block SE 10.34), paired gain vs original
  1.36+-2.67 uHa/e. Larger steps overshoot/accelerate (rms 0.032->0.101,
  E_std jumped to 1016); screen reweighting gains (21.2/4.3 on round-1 banks)
  did not reproduce on its own fresh banks - reweighting screen bias lesson.
- Updated PR #251 in place: checkpoint pin
  6fb1ed2254d17dc263e7431168db5c9e171f7d30, sha256
  e980bc811934404ff6f4cd3324d414f98123e0c5017fe18cdf72b8fcb1ceb7ab,
  head 5057c2757681f6405aaf48082817d69652ad2592, CI validate pass, mergeable.
  Own sampling, no official verifier run, disclosed.
- Note: absolute fresh mean regressed vs previous claim (slow-mode seed luck)
  while paired gain is resolved >4 sigma; combined estimate is the honest quote.
  Success gate as claimed (>3 combined SE absolute) not met; paired-gain gate met.
- library/lib.py not run (cloned-content execution-risk check); INDEX text
  search replicated at claim time. INDEX regeneration still owed.
Workspace: ~/workspace/qmbl-refit-sc14rs20-rounds-muse/
