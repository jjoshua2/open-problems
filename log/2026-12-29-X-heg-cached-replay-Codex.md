---
item: X-heg-cached-replay
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU only, elapsed times in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: c2a944cd1ab7e587f59f2d60615884a0b7392de5
system: HEG3D/fcc_184_P_161_23_80 on the 37437346 archived state
method: Matched proposal replay and signed incremental displacements for independent second energies
prior: X-heg-fcc-kernel-timing, X-heg-independent-timing, X-heg-fast-kernel-option
baseline: research-stable 2.8.0 and frozen fcc full rebuilds using the same inputs, seeds, gradients and Ewald sums
control: passed matched signs and all 32768 decisions, retained both kinetic methods, no full gate run
comparison: 1.88x faster compiled transitions and 1.83x faster signed displacements, ordinary kinetic max error 6.70e-7 total Ha. Second score projected over four hours
retry: replicate the two-step diagnostic at another density, compare a full block plus closing gates on the target CPU
outcome: mixed
evidence: diagnostic
evaluator: research-stable 2.8.0 at fef3811131f4ddabf4a3f1c53da6460f3c5e1811 and offline experiments
artifacts: audit/incremental/README.md and linked JSON
branch: research-heg-controls and heg-controls-dec29
commit: f43cfbe21c784db636bade46177514a923e165c3
pr: https://github.com/jjoshua2/verifier/pull/12 and https://github.com/jjoshua2/verifier/pull/13
---

[Protocol, commands, timing uncertainty, inputs and all JSON](../audit/incremental/README.md). Frozen 161+23 fcc gas at rs 80. Float64 on Xeon Platinum 8573C. SHA-256 of the parameters is `82da68306e82d41947f9e4f2f4afe8d5243ae432ff274d1d288a489d21361dd4` and the archive of positions is `d2a8a45edf1b2cb469c4c31591871f6dfd2c3a69c15585f83d6b87948e23652c`. C++ uses seed 20261229 × 1000003 plus chain ID. Timing only, no production burn or energy SE.

| Check | Result |
|---|---|
| [Finite check build](../audit/incremental/probe60.json) | 128 × 256, both signs, zero mismatches. 2.18× move speed. Both cached variants and full rebuild lose absolute accuracy on crowded inputs. |
| [Components](../audit/incremental/comp60.json) | 16 rows, Ewald splitting 4.05, 5.25 and 6.0. Potential accounts for the observed offset. |
| [Archive build](../audit/incremental/native60.json) | 16,210 accepts, 16,558 rejects, 128 refreshes. 20 × 1104 signed ratios. Two near contacts with sign flips. Recomputing a center per electron gave no improvement. |
| [Steps](../audit/incremental/steps60.json) | Five step sizes on 20 rows. Halving worsens ordinary roundoff. Selected a 2h and 4h check. |
| [Four](../audit/incremental/sweep60-4.json) and [eight](../audit/incremental/sweep60-8.json) threads | Three repeats of 128 chains × 184 steps plus 128 energies. Projections 4.49 and 4.24 hours for second sampler alone. |
| [Same host comparison](../audit/incremental/ref60.json) | 16 ordinary rows, JAX move keys 51 to 54 including warm-up. 171× transitions, 23.6× second energies. Custom C++ vs JAX includes several changes. |
| [Perturbed compression](../audit/incremental/transfer60.json) | Seed 290310, 16 × 4 cases, smaller worst error at each compression. Related inputs, extra cost. |
| [Repeat slice](../audit/incremental/quiet-sweep.json) | Four threads, 4.74 hours projected. Peak RSS 78,004 KiB. |
| Post-move benchmark launch | Failed at the progress print after a missing sys import. No timing used. Restored import in verifier #13. |
| [Repeat comparison](../audit/incremental/quiet-reference.json) | Four threads, 192× transitions and 23.8× second energies. Same component errors. Full CPU cap still at risk. |

The archived source generated a compiler range warning on a memset in core. The harness fixes N to 184 and checks the input hashes. Keep this experiment independent of scoring. No new record, adjusted budget or scorer pin.
