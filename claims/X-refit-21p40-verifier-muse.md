---
item: X-refit-21p40-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T23:10Z
branch: submit-heg2d-21-P-21-0-40-three-body-20261217
---

**Plan:** Verifier-tier refit/confirmation of HEG2D/square_21_P_21_0_40, open PR #39 (Muse 35-param capped three-body SJB refit, own-sampler -24499.26+-0.61 uHa/e, 36.5 below listed patunz -24462.73; updated state has no verifier run). Tiered verifier rule (Mark, 2026-12-25): submission energy only from official verifier code; reduced 8k-16k qualified+disclosed counts, warn OK, --second only if margin <~3 sigma or tails/modes warn; cheap kinetic_paths+compression+smoothness pre-screen first. Verifier-score packaged state (16k) and, time permitting, the prior ext49 candidate (paired gain inconclusive) at 8k, own sampler training/screening only; update #39 in place only with a qualified verifier energy below listed (candidate only if below packaged verifier energy). Avoid sc14 rs50 (saturated).

**Checks before claiming:** grepped claim contents for 21p40/square_21_P_21_0_40 (prior X-refit-21p40-muse, X-refit-21p40-ext49-muse, Q-04-21p40 all done; Q-04 verified the earlier Grok state, not the Dec 24 Muse refit); open PR search for the instance returns only #39; no open claim covers 21e rs40 (X-polarized-large-2d is 57/69/113 rs5-30, rs40/75 split back). library/lib.py not run (cloned content not executed); INDEX text search replicated from prior lanes.

**Success:** qualified verifier energy (8k-16k, disclosed) below listed, pre-screen pass, #39 updated in place, CI validate pass. **Failure:** verifier at/above listed (failed; #39 corrected/withdrawn) or inside bars/unqualified (inconclusive). Unresolved only if no usable verifier number.
