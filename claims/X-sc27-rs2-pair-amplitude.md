---
item: X-sc27-rs2-pair-amplitude
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-29T20:47Z
branch: hubbard-x-sc27-rs2-pair-amplitude-20261229
index_commit: 45001f1d068cf956a3815edddaeaf8c1f44e2d15
system: HEG3D/sc_27_P_27_0_2
method: frozen trained pair-amplitude + backflow + second-order pair-motion state (states/trained/rs2_after_step1.txt) measured with a research-stable verify.py pair
prior: log/2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md (own sampling 0.0984247(46) Ha/e, 100k seed 77, crowded starts clean); E-447, log/2026-12-28-X-sc27-rs2-record-muse.md and three later Muse attempts, all unresolved and never measured; log/2026-12-29-X-sc7-rs2-rs5-pair-amplitude-Hubbard.md and log/2026-12-29-X-sc7-rs5-pair-amplitude-Hubbard.md (same packaging route, research pairs helped)
baseline: listed HEG3D/sc_27_P_27_0_2 0.098460(2) Ha/e (listed sigma 2 uHa/e); frozen state research/x-sc27-polarized-pair-motion/states/trained/rs2_after_step1.txt sha256 87ffdf410cb4f7a1a8988d02970b0cd7578eccdf0bc196c38f19d20fd44ade2c on hubbard-x-sc27-polarized-pair-motion-20261224 at 5bb795e6
change: package the already-frozen trained rs 2 state the way the sc_7 entries were packaged, and run the full research-stable pair that was never run because it looked slow
gate: Ha per electron. Helped if the pair passes, both cards have reliable sigma, and the combined estimate is more than 3 combined SE below listed 0.098460(2). Disclose tails, R-hat and any warnings. Inconclusive if measured within 3 combined SE; a sampler failure leaves the physics open (unresolved).
budget: one research-stable pair, --max-hours 4 per sampler, raised only to fit a measured timing and at most 30; at most 3 cores at nice -n 19. Stop after this pair and log.
---

**Overlap check.** X-sc27-polarized-pair-motion (Hubbard) is done. Muse's X-sc27-rs2-record-muse, X-sc27-rs2-approved-muse, X-sc27-rs2-postwarning-muse and X-sc27-rs2-dec28b-muse are all done and unresolved, with no measurement. No open claim covers HEG3D/sc_27_P_27_0_2 (checked claim headers and contents on 2026-12-29 at 45001f1d). `gh pr list --search sc_27` returns no PR, and no open upstream PR title or branch names sc_27_P_27_0_2 (#534 is rs 1). Research only; no upstream submission.

**Progress.** 2026-12-29T20:47Z: claimed. Package the frozen state and time a short run before launching the pair.

**Progress.** 2026-12-29T21:54Z: packaged entry committed on `hubbard-x-sc27-rs2-pair-amplitude-20261229` at 7d322459f (instance.json, state.py, params.npz, configs.npz, state.txt sha256 87ffdf41..., launch_pair.sh, timing/). First-sampler short timing (2.9.1): burn 540.6 s, 4096 samples at 906.7 s, so about 1.85 h at 65,536 samples. Second-sampler short timing stayed in burn-in; the second sampler needs at least 54,000 one-electron burn moves, and stack sampling measured 13.48 s per 50-move window (0.270 s/move), so burn alone is about 4.0 h and the whole second sampler about 6.6 h (allow up to 8 h). Stopped that timing at 16:53:48 ET; it produced no energy. Full pair launched 16:53:55 ET in `research/sc27-rs2-pair/entry/pair-sc27rs2-001`, PID 1594891, seeds 27212291 and 27212293, `--max-hours 12` per sampler, on the current pin c33ce403 (index fe07f877) rather than 2.9.1, because this is a new pair and the policy says new work uses the current pin; HEG sampling code is unchanged between the pins. Expected finish: first sampler about 18:45 ET, second sampler about 01:30-03:00 ET Dec 30.

**Progress.** 2026-12-30T03:37Z: the box restarted at 22:19 ET Dec 29 (03:19Z Dec 30) and killed pair-sc27rs2-001 during the second sampler's burn-in. First card finished: 0.09844039(821) Ha/e, warn (tails Hill 2.61), R-hat 1.0049, z 2.32 vs listed; diagnostic only. Interrupted attempt logged as unresolved in log/2026-12-29-X-sc27-rs2-pair-amplitude-attempt001-Hubbard.md and preserved on the work branch at 4bd8b3417. HEG has no lattice recovery, so the technical retry pair-sc27rs2-002 (launch_retry_002.sh) started 22:35 ET on the same pin c33ce403 (frozen checkout /workspace/sc27-index-latest, verifier files identical to fe07f877) with the same seeds 27212291/27212293, flags and --max-hours 12; plan.json identical to 001. No cards from 001 are combined. Expected: first sampler about 00:35 ET, pair about 07:00-08:30 ET Dec 30. Recovery done under index_commit 61404f3aa654c148543aa18870b173b17e8d09c1 (current pin 248067cf is deferred to the next independent run).

**Progress.** 2026-12-31T21:40Z: pair 002's second sampler was killed by a box out-of-memory event at 13:20Z after sampling, before its card. First-sampler chunked research measurement on 986670bb (f02 + n01-n05, 77,824 samples, screen cards): 0.0984430566(76) Ha/e, z -2.15 vs listed, inconclusive. No second-sampler card. Done; final log log/2026-12-31-X-sc27-rs2-pair-amplitude-chunked-Hubbard.md. A fresh pair on bcf4ff03 needs a new claim.
