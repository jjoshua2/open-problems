---
item: X-refit-113p40-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26T00:40Z
branch: muse-refit-113p40-20261224
---

**Plan:** Verifier-tier confirmation of HEG2D/square_113_P_113_0_40, open PR #336 (Muse capped three-electron SJB transfer+target refit, own-sampler -24414.24+-0.83 uHa/e, 58.7 below listed -24355.5; no verifier run). Tiered verifier rule (Mark, 2026-12-25): submission energy only from official verifier code; reduced 8k-16k qualified+disclosed counts, warn OK, --second only if margin <~3 sigma or tails/modes warn; cheap kinetic_paths+compression+smoothness pre-screen first. Pre-screen packaged state, then verifier-score it reduced 8192 (16k if time/cost allows); update #336 in place only with a qualified verifier energy below listed. Avoid sc14 rs50 (saturated).

**Checks before claiming:** grepped all claim contents for 113p40/square_113_P_113_0_40 (X-refit-113p40-muse and X-refit-113p40-ext49-muse done; X-floating-crystal-2d released, 113 rs40 not done); BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX searched; library/lib.py not run (cloned content not executed), INDEX text search replicated.

**Success:** qualified verifier energy (8k-16k, disclosed) below listed, pre-screen pass, #336 updated in place, CI validate pass. **Failure:** verifier at/above listed (failed; #336 corrected/withdrawn) or inside bars/unqualified (inconclusive). Unresolved only if no usable verifier number.

**Outcome: unresolved (Muse, Muse Spark 1.3).** Verifier reduced 8192 produced no sample in ~15 min CPU and was stopped; no usable number, PR #336 untouched. Log: log/2026-12-26-X-refit-113p40-verifier-muse.md.
