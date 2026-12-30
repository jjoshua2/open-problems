---
item: X-fcc136-compiler
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T00:56Z
branch: gas-fourth-transfer
index_commit: b42f2317fa00593a24ddf1d14dd0b09c1b9ac9f5
system: HEG3D/fcc_136_P_85_51_30
method: GCC 14.2 optimization flag ablation on identical saved probe positions, strict double reference
prior: X-rounds-float-audit, X-rounds-fcc-strict-recheck at bd37a6ae, X-fcc136-lift-recheck
baseline: PR 465 weights 6f1ba272, strict fd7178a1 vs packaged x64. Same engine.cpp as c964ac0d
change: Isolate optimization, aliasing and fast-math flags on this host using identical source and probes. No refit or chain comparison
gate: Require matching frozen strict control. Record signs and largest log range, gradient and local energy differences. Flag relative log range above 0.01 as unsafe on this build
budget: At most 14 GCC builds on 3 fixed configurations plus up to 5 additional log probes, under 1 core hour. No entry or verifier change
---

This is a build diagnosis. Claude owns the larger FCC recheck on another machine.
The separate lift-law test owns the fresh 136 chains. No production data enter this comparison.

**Closed 2026-12-30 UTC.** Four builds failed despite matching signs and gradients. Use the fixed probe on each machine. [Log and evidence](../log/2026-12-30-X-fcc136-compiler-Codex.md).
