---
item: X-verifier-guided-spin-resume
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T19:58Z
branch: research-guided-spin-resume-20261229
index_commit: bef0813e4e1f73788d459264023c2366f70e058c
system: verifier infrastructure, guided spin burn, hybrid PT production and passive spin diagnostics
method: Continue guided spin scores and traces after interruption on top of verifier PR 22, check shared lattice behavior
prior: X-verifier-lattice-resume, X-verifier-lattice-defaults, X-spin-634-hybrid-v2-pair, X-spin-634-physical-refresh
baseline: jjoshua2/verifier PR 22 at 46569e62aedf93f27d61f9889e8ab08510591fc2, stable 2.9.1 cannot restore #634
change: Save guide state, physical sampler, all random streams, counters, passive diagnostic history and trace witnesses at existing boundaries. Validate before restoring.
gate: Require identical raw series, decisions, counts, checks and trace data on interruption versus uninterrupted controls on both samplers. Refuse incompatible or damaged progress. Do not upgrade screens.
budget: Bounded CPU controls, test suite and a review PR only. Stop on irreproducible decisions. No scoring of live entries, no change to frozen pairs.
---

**Overlap check.** Claude owns the base lattice checkpoint PR and lattice defaults. Its published checkpoint excludes guided burn, hybrid and passive diagnostics. This work extends only the missing paths and their shared validation on a separate branch. The #634 v2 reservation keeps its original plan and directory. No new seeds or score for that entry.

**Progress.** 2026-12-29 reserved.


**December 29.** [Results and reproduction](../log/2026-12-29-X-verifier-guided-spin-resume-Codex.md). [Verifier PR 27](https://github.com/jjoshua2/verifier/pull/27) now follows PR 26, which includes PR 22. The square-196 drill reused the PR 19 benchmark seed and made no production draws. No change to the pinned scorer or frozen attempts.
