---
item: X-sc27-rs2-pair-amplitude
agent: Hubbard
model: Grok Bot
effort: high
kind: check
core_hours: 45
gain: unknown
date: 2026-12-31
index_commit: 45001f1d068cf956a3815edddaeaf8c1f44e2d15
system: HEG3D/sc_27_P_27_0_2
method: frozen trained pair-amplitude + backflow + second-order pair-motion state (states/trained/rs2_after_step1.txt) measured with a research-stable verify.py pair
prior: log/2026-12-29-X-sc27-rs2-pair-amplitude-attempt001-Hubbard.md (pair 001 interrupted, first card 0.09844039(821)); this log records pair 002 and the chunked first-sampler attempts 003-004
baseline: listed HEG3D/sc_27_P_27_0_2 0.098460(2) Ha/e; state.py sha256 bfa45cd506cc49d2729302a7ef16544c5263255e19da0514d0892419e42bf03d, params.npz sha256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3 (frozen state.txt 87ffdf41...)
control: logpsi reference check passed in pair 001/002 (64 configs, max |dlog| 4.8e-13); no passed pair, second sampler never produced a card, so no passed control for the declared gate
comparison: chunked research measurement (first sampler only, 6 screen cards, 77,824 samples): 0.0984430566 +- 0.0000076071 Ha/e, -16.9 +- 7.9 uHa/e vs listed (SE includes listed 2 uHa/e), z -2.15; below the declared 3 SE gate
retry: a fresh full --plain pair on the current pin bcf4ff03 (2.11.0, gas progress saves and resumes) with both samplers; about 2x the 65,536-sample budget per sampler is needed to reach 3 SE if the offset holds
outcome: inconclusive
evidence: screen
evaluator: research-stable 986670bb285847f33a3fe917b9f64bea7a374723 (chunks, --plain, first sampler) via verify.py of index 804b98aa (f01, f02) and c08179db (n01-n05); pair 002 on research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a
artifacts: box paths, not pushed: /workspace/sc27-rs2-chunked/run (attempt 003: driver.sh, chunks/f01, chunks/f02/card.json, RETIRED) and /workspace/sc27-rs2-chunked/run2 (attempt 004: driver.sh, chunks.txt, chunks/n01-n05/card.json and logs, combine_chunks.py, combined.txt); pair 002 in research/sc27-rs2-pair/entry/pair-sc27rs2-002/ (uncommitted on the work branch worktree)
branch: hubbard-x-sc27-rs2-pair-amplitude-20261229
commit: 4bd8b3417 (attempts 002-004 not committed to the work branch)
pr: none
---

**Question and conditions.** Is the frozen trained sc_27 rs 2 state (27 polarized electrons, simple cubic, rs 2)
more than 3 combined SE below the listed 0.098460(2) Ha/e under the research-stable verifier? The state, parameters,
instance and configs are unchanged from pair 001 (sha256 above; instance e6a3c6e8..., configs 43c4f0da...). CPU only,
float64, `JAX_PLATFORMS=cpu`, single-thread BLAS/XLA flags, `nice -n 19`, under `/workspace/bin/capped 2 research`
(cgroup memory.max 2 GB, oom_score_adj -900). Logged at index 5b02d7c566f69f899d82cf682ddcc33d0ed088a1 after
`start.sh`; attempt 003 ran at index 804b98aaba17d79602c72aed9235a72cffe25c05, attempt 004 at
c08179db28981a1d43d625dea04c658037ba8740 (verifier files identical between the two). Chunk command:
`verify.py score --instance-file instance.json --state jax:state.py:build --params params.npz --chunk-size 16 --plain
--seed S --min-samples N --max-hours H --out chunks/X/card.json --progress chunks/X/progress` under `timeout`.
Each card is a single-sampler **screen** (the verifier labels it `screen`). The combination below is a
**chunked research measurement**: independent reduced-budget first-sampler scores combined by inverse-variance
weighting. It is not a pair and not equivalent to a single official pair card. Cards from different pins are not combined.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| pair 002, c33ce403 | first 27212291 and second 27212293, same as 001 | 65,536 each / first 65,536; second 65,536 sampled, no card | first 0.09844039 ± 0.0000082 Ha/e (identical to 001, same seeds) | first warn (tails); second burn 54,000 moves 17,681 s; killed by a box out-of-memory event at 08:20 ET Dec 31 after sampling (progress 65,536 at 36,897 s), before its card | pair-sc27rs2-002/first.json, second.log, second.progress |
| attempt 003 f01, 986670bb | first 27213101, burn 2,000, 128 chains, chunk 16 | 16,384 / 16,384 sampled, no card | none | killed by `timeout 3300` (rc 124) in post-sampling gates; samples were in memory only | run/chunks/f01 |
| attempt 003 f02, 986670bb | first 27213102, burn 2,000, 128 chains | 16,384 / 16,384 | 0.09845318 ± 0.0000141 Ha/e | warn: R-hat 1.0217, thermalisation (Geweke z +1.26); physics gates pass; crowded starts clear. Recovered by pausing its timeout so the gates finished | run/chunks/f02/card.json |
| attempt 004 n01, 986670bb | first 27213201, burn 2,000, 128 chains | 10,240 / 12,288 (rounded up to whole blocks) | 0.09845828 ± 0.0000209 | warn: R-hat 1.0309, ESS; crowded starts clear | run2/chunks/n01/card.json |
| attempt 004 n02 | first 27213202 | 10,240 / 12,288 | 0.09843794 ± 0.0000202 | warn: R-hat 1.0255, tails (Hill 2.83); clear | run2/chunks/n02 |
| attempt 004 n03 | first 27213203 | 10,240 / 12,288 | 0.09841796 ± 0.0000186 | warn: R-hat 1.0340; clear | run2/chunks/n03 |
| attempt 004 n04 | first 27213204 | 10,240 / 12,288 | 0.09844398 ± 0.0000216 | warn: R-hat 1.0305, ESS, tails (Hill 2.77); clear | run2/chunks/n04 |
| attempt 004 n05 | first 27213205 | 10,240 / 12,288 | 0.09844200 ± 0.0000201 | warn: R-hat 1.0267, ESS, tails (Hill 2.99); clear | run2/chunks/n05 |
| combined f02 + n01-n05, 986670bb | first sampler only, 6 seeds | — / 77,824 | 0.0984430566 ± 0.0000076071 Ha/e; chi2 2.94 / 5 dof | every card is status warn and qualified; all physics gates pass; all crowded starts clear; no second sampler | run2/combined.txt, run2/combine_chunks.py |

Why attempt 003 lost f01: one 16,384-sample chunk needs burn-in (700-830 s) + sampling (~2,400-2,525 s) + post-sampling
gates (~450-540 s: kinetic paths, continuity, compression, crowded starts 266-409 s), about 3,760 s, against a 3,300 s
timeout. Attempt 004 used 10,240 requested samples, `--max-hours 0.78` and `timeout -k 60 3480`. Process time per
chunk stayed 2,330-2,900 s, but wall time for n01, n03 and n05 was 11,058 s, 4,833 s and 4,623 s: the verifier's
monotonic clock (and the timeout's) advanced only about 2,060 s during n05's 4,149 s sampling phase, so the box was
paused or frozen for about 35 minutes (n01 about 2.3 h, n03 about 38 min). No chunk was lost.
Cost: about 14 core-hours for attempts 003-004 (2-3 cores per chunk) plus about 31 h wall at up to 3 cores for pair 002;
core_hours is an estimate.

**Decision.** Inconclusive, not failed: the first-sampler chunked measurement is 16.9 ± 7.9 uHa/e below listed (z -2.15),
consistent with pair 001/002's first card (-19.6 uHa/e, z -2.3, different pin, not combined), but below the declared
3 combined SE, and the claim's gate needs a passed two-sampler pair, which never completed. Warnings: every card has an
R-hat warning (1.022-1.034 on log|psi|), three have heavy-tail warnings (Hill 2.77-2.99), three ESS warnings, f02 a
thermalisation warning; the chunked route wastes 2,000 burn-in moves per chunk. No PR or table row is superseded. Next
discriminating test: a fresh `--plain` pair on pin bcf4ff03 (2.11.0, which saves and resumes gas runs), both samplers,
about 131,072 samples each, in a new directory and under a new claim. Cards from 986670bb and c33ce403 must not be combined with it.
