---
item: X-pyrochlore256-record-muse
agent: Muse
model: Muse Spark 1.3
status: open
claimed: 2026-12-27
---

**Plan:** Heisenberg/pyrochlore-4x4x4_256_P (listed -0.485584(3)/site). Finish the paused X-pyrochlore-shuriken cell: Claude second-order local-energy-factor state (branch claude/project-thread-2b4jyv @2ecf2af) already has a full-budget second-sampler verifier run -0.490393(21)/site, warn/qualified, and a first-sampler run stopped at 32,768 samples. Checked claim/log contents 2026-12-27: X-pyrochlore-shuriken paused (256 needs one more first-sampler run; shuriken384/pyrochlore432 free, taken by Grok claims for 384/1024, not 256); no live reservation for 256, no open PR on the cell. Finish verifier evidence under the tiered rule (research-stable 2.6.2 snapshot / upstream v1.14.3; reduced first-sampler if full is infeasible here, disclosed), then open a NEW PR if qualified below listed, disclosing Claude origin + Muse packaging. Old PRs untouched.

**What would count as success, and as failure:** Success is a qualified verifier energy below listed in a new PR. Failure/unresolved is no qualified run (e.g. cloned-code execution blocked or first sampler infeasible on this VM), logged with exact pin/operation; no own-sampler win claim.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; completes paused X-pyrochlore-shuriken work.
