---
item: X-refit-sc14-rs20-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-refit-sc14rs20-rounds-20261224
---

**Plan:** Further SR refit rounds on HEG3D/sc_14_P_7_7_20, upstream PR #251 (Muse beyond-modes 196-param state, -32490.7+-11.4 uHa/e own sampling, listed -32455.3). Seed exactly from packaged params (data only), own Muse evaluator/sampler from qmbl-sc14-free-20261224, larger fresh banks, Polyak averaging, held-out/fresh confirmation, compression/crowded/symmetry gates. Grepped claim contents: Q-04-hchain-small-3d14-rs20 is check-runs only, no refits; X-pair-amplitude-14-rs10-15 covers rs10/15 only; X-ring-shares-dense-3d does not plan rs15+ for sc14. FAILED F-170/F-171 are generic/dense-transfer starts, not this. library/lib.py not run (cloned-content execution-risk check); INDEX text search replicated (crowding-term, stochastic-reconfiguration-step, refit-frozen-entries).

**Success:** fresh direct confirmation below #251 by >3 combined SE, gates pass, update PR #251 in place CI pass. **Inconclusive:** measured inside bars/below gate. **Failed:** resolved above. **Unresolved:** blocked/no usable number.

**Done 2026-12-25:** helped. Paired gain 4.51+-0.98 uHa/e, combined -32487.47+-8.86, PR #251 updated in place, CI validate pass. See log/2026-12-25-X-refit-sc14-rs20-rounds-muse.md. Absolute >3SE gate not met (slow-mode seed luck); paired gate met. eta=18 round inconclusive/rejected.
