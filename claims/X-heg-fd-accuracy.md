---
item: X-heg-fd-accuracy
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T15:28Z
branch: research-heg-validation and heg-accuracy-index
index_commit: 7f29a5f36444b250d97473107c9f37c1a36f413b
system: HEG2D/square_114_P_57_57_30 with independent 2D and 3D controls
method: Check finite-difference cancellation, step size and bounded-memory kinetic validation
prior: X-heg-kernel-timing, X-heg-verifier-efficiency, X-verifier-270-rollout
baseline: stable 26ecd95, 16 paired energies and archived compare-evaluators fixture at 6d7eb07
change: Replay scaled stencils and compare against independent derivatives. Check mean shift, maxima and memory. Keep primary solver and fast kernel unchanged
gate: Require reproducible errors and improvement on disjoint controls without loosening gates. Keep a diagnostic only if a general default cannot be justified
budget: CPU only, archived small batches and analytic fixtures, up to two core hours. No production pair
---

The fcc owner keeps the optional fast evaluator. This scope only tests the independent reference path and crossover costs. No entry or solver edits.

15:31 UTC. Timing review found the 4096-row energy block alone projects above the four-hour cap. Also check elapsed time between bounded HEG batches, stop over-budget work without reporting a partial estimate and reject nonfinite energy components. Same seeds and gates for complete scores. Separate from accelerated evaluator and lattice resume.

Closed with [the reference replay and cost audit](../log/2026-12-29-X-heg-fd-accuracy-Codex.md). Production estimators unchanged. Accelerated integration remains with the fcc owner.
