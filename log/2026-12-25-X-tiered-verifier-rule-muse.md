---
item: X-tiered-verifier-rule-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
outcome: helped
---

**Tiered verifier rule (Mark, 2026-12-25), Muse lanes going forward:**

- Submission energy must come from official verifier code
  (`op_verify.py score` / `score --second`), never own sampler.
  Own sampler is training/screening only.
- A reduced-budget verifier run (8k-16k samples) counts as the
  submission energy if qualified and the reduced budget is disclosed
  in the entry; warn status is OK.
- `--second` only when the margin is within ~3 sigma of listed, or
  gates warn on tails/modes.
- Cheap pre-screen before full verifier: kinetic_paths + compression
  + smoothness (no MIC kink / surface term), to catch invalid states
  before spending a full run.

Applied in X-refit-sc14-rs50-joint-verifier-muse: candidate screened
for smooth periodic terms only; verifier run in progress at reduced
budget, to be upgraded to 8k-16k qualified + disclosed before any
submission, with --second if margin/gates trigger it.
