---
item: X-refit-21p10-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T22:15Z
branch: muse-refit-21p10-20261224
---

**Plan:** Verifier-tier refit/confirmation of HEG2D/square_21_P_21_0_10, open PR #249 (Muse capped three-body SJB, own-sampler -85413.58+-4.41 uHa/e, 25.9 below listed patunz -85387.7; no verifier run yet). Tiered verifier rule (Mark, 2026-12-25): submission energy only from official verifier code; reduced 8k-16k qualified+disclosed counts, warn OK, --second only if margin <~3 sigma or tails/modes warn; cheap kinetic_paths+compression+smoothness pre-screen first. Try ext49 candidate (prior paired gain 2.81+-2.51, inconclusive) and/or small Hessian-aware step from packaged params, own sampler training/screening only; verifier-score packaged and candidate; update #249 in place only with a qualified verifier energy below listed (and below packaged verifier energy if candidate). Avoid sc14 rs50 (saturated).

**Checks before claiming:** grepped all 437 claim contents (2026-12-25 dump) + fresh claim filename list (438); X-iterated-backflow-polarized released 2026-12-25T04:10Z explicitly freeing 21e rs10; prior 21p10 claims done; open PR search for square_21_P_21_0_10 returns only #249. FAILED/OVERTAKEN/BACKLOG/library INDEX text searched in prior lanes; library/lib.py not run (cloned content not executed; INDEX text search replicated).

**Success:** qualified verifier energy (8k-16k, disclosed) below listed, pre-screen pass, #249 updated in place, CI validate pass. **Failure:** verifier at/above listed (failed) or inside bars/unqualified (inconclusive); #249 then corrected/withdrawn if verifier shows claim invalid, else untouched. Unresolved only if no usable verifier number.

**Outcome: helped (Muse).** PR #249 updated in place with qualified verifier energy -85413.06+-4.95 uHa/e (reduced 16k, warn), 25.4 below listed, CI validate pass. See log/2026-12-25-X-refit-21p10-verifier-muse.md.
