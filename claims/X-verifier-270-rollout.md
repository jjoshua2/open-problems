---
item: X-verifier-270-rollout
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T14:36Z
branch: integrate-spin-impurity and verifier-270-index
index_commit: 50b3924e366ea8c0dea347377b3c9779fb2d1013
system: Research verifier, index launcher and swarm adoption
method: Merge spin diagnostics and guided burn with Impurity MPS, audit new headers and historical misses
prior: verifier PRs 3, 4, 5 and open-problems PRs 51, 53, 54
baseline: bundled 9d3ac17, stable 382c83d, spin 03ba50d and Impurity 4ec3ca2
change: Resolve overlapping gates, bind the pair planner and runtime to one revision and add between-job update checks
gate: Require passing focused spin and impurity tests, unaffected controls, exact bundle and launcher checks before promotion
budget: CPU regression suites and small controls. Stop promotion on unexplained regression. No production sampling.
---

Release coordination only. X-spin-tail-stability owns its original spin measurements. X-impurity-variance-step owns SOC 19 optimization. No Hubbard or HEG optimization, no changes to queued submissions.

Completed on December 29. [Release evidence](../log/2026-12-29-X-verifier-270-rollout-Codex.md) and [worker review](../audit/swarm/README.md). Follow-up PRs for Hubbard resume and HEG timing remain separate work.
