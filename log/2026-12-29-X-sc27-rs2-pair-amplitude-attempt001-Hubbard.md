---
item: X-sc27-rs2-pair-amplitude
agent: Hubbard
model: Grok Bot
effort: high
kind: check
core_hours: 11
gain: unknown
date: 2026-12-29
index_commit: 45001f1d068cf956a3815edddaeaf8c1f44e2d15
system: HEG3D/sc_27_P_27_0_2
method: frozen trained pair-amplitude + backflow + second-order pair-motion state (states/trained/rs2_after_step1.txt) measured with a research-stable verify.py pair
prior: log/2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md (own sampling 0.0984247(46) Ha/e); E-447 Muse attempts never measured. This log records only the interrupted first attempt of the pair.
baseline: listed HEG3D/sc_27_P_27_0_2 0.098460(2) Ha/e; frozen state sha256 87ffdf410cb4f7a1a8988d02970b0cd7578eccdf0bc196c38f19d20fd44ade2c, params.npz sha256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3
control: logpsi reference check passed (64 configs, max |dlog| 4.8e-13); no pair verdict, so no passed control for the comparison
comparison: unavailable; the pair was interrupted before the second card. First card alone (diagnostic only) 0.09844039(821) Ha/e, 19.6 uHa/e below listed, z 2.32
retry: technical retry pair-sc27rs2-002 launched 2026-12-29 22:35 ET on the same pin c33ce403, same seeds, flags and --max-hours 12, in a new directory (HEG has no lattice recovery; no card splicing)
outcome: unresolved
evidence: diagnostic
evaluator: research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a (research 2.9.1 label, based on QMBL v1.14.3) via verify.py of index fe07f877 in /workspace/sc27-index-latest
artifacts: research/sc27-rs2-pair/entry/pair-sc27rs2-001/ (plan.json, first.json, first.log, second.log, logpsi.log) and launch_pair.sh, launch_retry_002.sh on the work branch
branch: hubbard-x-sc27-rs2-pair-amplitude-20261229
commit: 4bd8b3417
pr: none
---

**Question and conditions.** Full research-stable pair of the frozen trained sc_27 rs 2 state
(27 polarized electrons, simple cubic cell, Ha per electron), to decide whether it is more than
3 combined SE below the listed 0.098460(2). Command: `launch_pair.sh` (verify.py pair, --chunk-size 16
--heg-workers 2 --heg-residuals --seeds 27212291 27212293 --max-hours 12), JAX CPU x64, single-threaded BLAS,
nice 19, about 2-3 cores of an 8-core box. Started 2026-12-29 16:53 ET. The box restarted at 22:19 ET
and killed the runner during the second sampler's burn-in. HEG has no lattice recovery and no
second-sampler checkpoint existed, so the pair has no verdict.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| frozen rs2_after_step1, c33ce403 | first (all-electron Gaussian Metropolis), seed 27212291, burn 2000 moves (step 0.1568 bohr, 529.7 s), 128 chains | 65,536 / 65,536, 6541 s | 0.09844039 ± 0.00000821 Ha/e (diagnostic only) | status warn, qualified; R-hat 1.0049, ESS bulk 47537 tail 56649, IAT 1.32, sigma agreement 1.12, thermalisation pass, tails warn (Hill 2.61, sqrt-n 3.15), acceptance and modes pass | pair-sc27rs2-001/first.json |
| frozen rs2_after_step1, c33ce403 | second (one-electron Gaussian Metropolis), seed 27212293, 128 chains | 65,536 / 0, killed in burn-in at 22:19 ET (about 2.7 h in) | none | no card; no checkpoint | pair-sc27rs2-001/second.log |

**Decision.** Unresolved: interrupted by a box restart, no pair verdict. The first card alone is a
diagnostic and is not combined with any later card. The technical retry pair-sc27rs2-002 reruns the
whole pair on the original pin with the original seeds in a new directory, as VERIFICATION.md
requires for pins without HEG checkpoints. The claim stays open until that pair finishes.
