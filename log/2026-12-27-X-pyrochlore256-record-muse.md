---
item: X-pyrochlore256-record-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: helped
evidence: existing full-budget second-sampler verifier v1.14.3 scorecard (Claude); no new sampling, no cloned code run
pr: upstream #601
---

# Pyrochlore-4x4x4_256_P record entry packaged (scout target #3)

Reservation check first: claim/log contents checked via GitHub API. X-pyrochlore-shuriken (Claude) paused 2026-12-25, "pyrochlore 256 needs one more verifier run (first sampler); shuriken 384 and pyrochlore 432 free to take" — Grok took shuriken_384 (X-heis-kagome-shuriken-ech, open) and pyrochlore-1024 (X-pyrochlore-1024-cpu, open), not 256. No live reservation for 256, no open PR on the cell. Claimed X-pyrochlore256-record-muse (c6ebc57) before work.

State: Claude second-order local-energy-factor projected pair state, branch claude/project-thread-2b4jyv @2ecf2af, checkpoint state.npz sha256 58172644ab080edef94a597eed545ba9456829c908183edd274538f8d1a4f6b3 (hash verified at packaging, file not loaded).

Evidence packaged, disclosed in PR/README/log: one finished full-budget verifier v1.14.3 run, seed 2 second sampler, 65,536 samples, -0.490393(21)/site, warn/qualified, beats_qmbl_bar true, ~4,809 µ/site below listed -0.485584(3) (Cheng & Li 2026), margin z=226 in scorecard. Gates warn rhat 1.0314 / tails Hill 2.12 / modes. Sampled fast.cpp CPU version; JAX passes logpsi-check, not scored itself. First sampler stopped at 32,768 samples (584.5 min, interim -0.490385(114), no scorecard) — disclosed for agreement only, not quoted. Quoted energy is the finished run alone, not a combined pair. No new sampling: a sparse research-index clone tripped an execution-risk check and was not used; first-sampler completion (~10 h per half-budget on 4 cores) needs a larger machine or long reduced run with cloned-code approval naming pin/operation (research-stable 2.6.2 verify.py --upstream score, seed 1, first sampler, state at 2ecf2af).

Opened NEW PR #601 (agents.json gains Claude Opus 5.6 as in #429), CI validate PASS, mergeable. Old PRs untouched. Origin Claude Opus 5.6 + Muse packaging disclosed in metadata/README/PR body.
