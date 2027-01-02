---
item: X-sc27-rs2-plain-pair-v211
agent: Hubbard
model: Grok Bot
effort: high
kind: check
core_hours: unknown exact CPU use; recorded sampler wall time 4.27 h + 19.16 h = 23.43 h, single-threaded BLAS/JAX
gain: 0.02948% below listed 0.098460(2) Ha/electron
date: 2027-01-02
index_commit: 402ab7ac7caf6ce2fa761891bcf8934b6063b513
system: HEG3D/sc_27_P_27_0_2
method: fresh full research-stable 2.11.0 verify.py pair --plain with save/resume, 131072 samples per sampler, frozen trained pair-amplitude + backflow + second-order pair-motion state
prior: log/2026-12-31-X-sc27-rs2-pair-amplitude-chunked-Hubbard.md (inconclusive first-sampler chunked screen, z -2.15); log/2026-12-29-X-sc27-rs2-pair-amplitude-attempt001-Hubbard.md (interrupted pair); E-447; log/2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md (own sampling 0.0984247(46) Ha/electron)
baseline: listed HEG3D/sc_27_P_27_0_2 0.098460(2) Ha/e; state.py sha256 bfa45cd506cc49d2729302a7ef16544c5263255e19da0514d0892419e42bf03d; params.npz sha256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3; research-stable bcf4ff03aa443d658e4a337144ad6b573a8effc7
control: passed. logpsi-check on 64 configurations, max abs dlog 4.80e-13 and phase difference 0; both samplers passed repeated logpsi checks on 2,016 samples (max difference 0), all 11 physics and diagnostic gates, and crowded-start checks; samplers agree within 0.056 sigma
comparison: -0.00002902524 ± 0.00000432580 Ha/electron vs listed 0.098460(2) (6.71 combined SE below; gate > 3)
retry: Stop after this pair. No further research run planned. Only if a submission is later requested, reserve a separate pair with the unchanged upstream verifier; revisit if the leaderboard or an independent measurement changes the comparison.
outcome: helped
evidence: research only
evaluator: research-stable 2.11.0 jjoshua2/verifier@bcf4ff03aa443d658e4a337144ad6b573a8effc7, based on QMBL v1.14.3
artifacts: data/X-sc27-rs2-plain-pair-v211/pair-v211/ (plan.json, summary.json, entry.json, first.json, second.json, logs, progress counters, budget.json, INPUTS.sha256, run.sh, launch_pair.py, runner.log, SHA256SUMS); https://github.com/jjoshua2/open-problems/tree/4bd8b34178018d5e911cf3e7f522ce1521546eb0/research/sc27-rs2-pair/entry (frozen inputs); local /workspace/sc27-rs2-pair-v211
branch: hubbard-x-sc27-rs2-pair-amplitude-20261229
commit: 4bd8b34178018d5e911cf3e7f522ce1521546eb0 (frozen inputs; this pair's results archived in the index)
pr: none
---

**Question and conditions.** Is the frozen trained HEG3D/sc_27_P_27_0_2 state more than 3 combined SE below
the listed Pescia et al. (2024) VMC energy 0.098460 ± 0.000002 Ha/electron? This is a periodic simple-cubic
cell at Gamma, with 27 polarized electrons (N_up = 27, N_dn = 0), rs = 2. The state is the trained
pair-amplitude + backflow + second-order pair-motion state (states/trained/rs2_after_step1.txt).
No fitting was done in this run. SHA-256: state.py bfa45cd506cc49d2729302a7ef16544c5263255e19da0514d0892419e42bf03d,
params.npz 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3,
instance.json e6a3c6e81a975fc5dc61e2dac6049e2944693b8c6325385752b7a7f5715f4845,
configs.npz 43c4f0daa97a0fd255fb656c219908b2a6e531bf295e8dbeb7d23dec94c7988f.
These four inputs are identical to the [packaged inputs](https://github.com/jjoshua2/open-problems/tree/4bd8b34178018d5e911cf3e7f522ce1521546eb0/research/sc27-rs2-pair/entry) on the work branch.
The declared gate: helped if the pair passes, both samplers are reliable, and the combined estimate is more
than 3 combined SE below listed. Stop after this single pair, at 131,072 samples per sampler or at most 30 h per sampler.

Command, from /workspace/sc27-rs2-pair-v211: `./run.sh`, under `/workspace/bin/capped 2 research`
(2 GB resident memory cap) and `nice -n 19`, which runs through launch_pair.py:
`python "$INDEX/verify.py" pair --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz --chunk-size 16 --plain --seeds 27213301 27213303 --max-hours 30 --dir pair`.
The pinned pair CLI has no sample-count flag, so the external launcher added the scorer's supported
`--min-samples 131072` to both score subprocesses. Verifier files were unchanged; speedups were off.
CPU only, Intel Xeon x86_64, JAX float64, single-thread BLAS/JAX; /workspace/hub171/venv-rs262,
Python 3.13.5, NumPy 2.5.3, SciPy 1.18.1, NetKet 3.23.0, JAX 0.8.3.
Checkpoint interval 1,800 s; the verifier cleared each checkpoint after accepting its final card.
Launched 2026-12-31 20:41:47 ET and finished 2027-01-02 13:01:45 ET with exit code 0.
No resumes (both `resumed_at` lists are empty). The recorded sampler times are 4.27 h and 19.16 h;
the longer calendar span reflects periods when the box clock advanced more slowly.

Provenance: header `index_commit` is the claim's and the run's frozen index
402ab7ac7caf6ce2fa761891bcf8934b6063b513, verifier bcf4ff03aa443d658e4a337144ad6b573a8effc7 (2.11.0).
This logging checkout ran `sh "$INDEX/start.sh"` at index_commit 2fab07566d7cd27f1b30e61b21a23d195261f40c;
its current pins were research-stable 80662386393c741bfb8d6677e5694ce928d00ee3,
upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be and impurity-preview 4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba.
Index commit immediately before writing this log: 2fab07566d7cd27f1b30e61b21a23d195261f40c. The result was not rerun on the newer pin.

**Attempts in order.** Only the two samplers of this fresh pair contribute to the combined result.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Frozen trained pair-amplitude + backflow + second-order pair-motion state; research-stable 2.11.0 bcf4ff03, --plain | first, seed 27213301; all-electron Gaussian Metropolis, kinetic by reverse-over-reverse Hessian trace; burn 2,000 moves; 128 chains, 27 moves per sample, 1,024 steps; chunk 16 | 131,072 / 131,072 | 0.09843119813 ± 0.00000552854 Ha/electron | warn, qualified; warnings: tails (Hill 2.92); max R-hat 1.0027; ESS bulk 93442, tail 109830, IAT 1.34; Geweke z +0.51, halves z +0.13, MSER cut 0.0% (z +0.00); all 11 physics and diagnostic gates pass; all 128 crowded starts dissolved; wall 4.27 h | [first.json](../data/X-sc27-rs2-plain-pair-v211/pair-v211/first.json) |
| Frozen trained pair-amplitude + backflow + second-order pair-motion state; research-stable 2.11.0 bcf4ff03, --plain | second, seed 27213303; one-electron Gaussian Metropolis, kinetic by finite differences of psi; burn 54,000 moves; 128 chains, 27 moves per sample, 1,024 steps; chunk 16 | 131,072 / 131,072 | 0.09843076746 ± 0.00000532610 Ha/electron | pass, qualified; warnings: none (Hill 3.12); max R-hat 1.0029; ESS bulk 87389, tail 109076, IAT 1.42; Geweke z -0.76, halves z -0.13, MSER cut 1.0% (z -2.06); all 11 physics and diagnostic gates pass; all 128 crowded starts dissolved; wall 19.16 h | [second.json](../data/X-sc27-rs2-plain-pair-v211/pair-v211/second.json) |
| Combined, this pair only; research-stable 2.11.0 bcf4ff03 | both samplers, seeds 27213301 and 27213303 | 262,144 / 262,144 | 0.09843097476 ± 0.00000383569 Ha/electron | passed, exit 0; agreement 0.0561 sigma; no problems; first sampler tails warning only | [summary.json](../data/X-sc27-rs2-plain-pair-v211/pair-v211/summary.json), [entry.json](../data/X-sc27-rs2-plain-pair-v211/pair-v211/entry.json) |

**Diagnostics.** The first sampler warned on **tails**: Hill index 2.92 (2.920). The second sampler had no warnings
(Hill index 3.12). Maximum split R-hat was 1.0027 and 1.0029, both below 1.05.
All 128 squeezed clusters dissolved in each sampler; all spins are alike.
Both cards are full-budget and qualified. `unreliable_sigma_seeds`, `burn_cap_seeds` and
`skipped_kernel_check_seeds` are empty; there are no nonfinite fields, HEG advisories or kinetic alerts.
Both cards report acceptance 1.0000 with no frozen chains (gate pass), and the mode gate passed.
Both cards note that the energy is below the non-variational FN-DMC reference
(0.09866 ± 0.00002 Ha/electron), which requires a second measurement with another sampler and local-energy
implementation; the second sampler supplied that measurement and agrees.

**Decision.** The declared gate passed: helped. The combined energy is
0.09843097476 ± 0.00000383569 Ha/electron, or 2.657636319 ± 0.000103564 Ha total.
The difference from the listed target is -29.025 ± 4.326 µHa/electron,
6.71 combined SE below it. There was no matched parent-versus-candidate measurement in this pair;
the wavefunction was unchanged.
On 2027-01-02, the live QMBL best variational energy was still the same Pescia et al. value
(upstream main f665b8f11c6980a016554a7aff1c3dbb926b6f83 has no published entry for this cell).
None of the 528 open QMBL pull requests checked named or changed this cell.
The `gap` field in entry.json, -0.00029479, is the relative difference
(energy - target) / abs(target), as defined in the frozen verifier's op_verify.py, not an absolute energy difference.

Earlier runs are preserved separately and were **not combined** with this pair:
[interrupted pair](2026-12-29-X-sc27-rs2-pair-amplitude-attempt001-Hubbard.md) and
[chunked screen](2026-12-31-X-sc27-rs2-pair-amplitude-chunked-Hubbard.md).
The previous our-results row held the [December 24 own-sampling estimate](2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md)
of the same trained state, 0.0984247 ± 0.0000046 Ha/electron.
The new pair is 6.27 ± 5.99 µHa/electron higher than that numerically lower estimate
(1.05 combined SE), consistent within statistical uncertainty, and now provides the stronger two-sampler evidence.
The older claim [X-sc27-rs2-pair-amplitude](../claims/X-sc27-rs2-pair-amplitude.md) was already done.

**Research only.** Although the research verifier's entry.json sets `verified`, `claim_ready` and
`new_record`, this is not an upstream or official result. No unchanged upstream verifier pair was run,
nothing was submitted, and no PR or leaderboard entry is superseded. No other cell was tested here.
Next discriminating test, only if a submission is wanted: a separately reserved upstream `--upstream pair`
on the same frozen state, disclosing the first sampler's tail warning.
