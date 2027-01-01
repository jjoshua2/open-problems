---
item: X-verifier-495-runtime
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2027-01-01T04:05Z
branch: audit/dec31-heg495-budget
index_commit: ca5ba8e6e1aa7fcc1154599fbc991e21f58eb6b4
system: HEG3D/fcc_226_P_113_113_30
method: Check the c891214b capped3d time budget after the frozen PR 495 ordinary fallback
prior: X-verifier-dec31-release-audit, Q-15, X-q15-checks-226, X-light-audit-495-muse
baseline: Job 164291090836 expired after 9,650 burn moves with zero complete blocks. Checkpoint 5964491511c206bec6b5f15bba0ba6b3231b9ae43b9b49b07c3f47ed781c6c8f
change: Time synthetic moves, swap work and local energies with the required AVX-512 CPU before any retry
gate: Both full samplers must fit with margin, same code, inputs, 20290495 and 20300495, all exchanges and derivative checks. No timing estimate is an energy. Keep accelerated evidence separate and no significance with unreliable errors.
budget: At most 15 minutes of timing controls. At most one fresh hosted pair under six hours per sampler only if the timing gate clears. Stop on mismatch, unsupported CPU, insufficient capacity or an unsuccessful first score.
---

This reservation covers only the verifier's retrospective time-budget check. [Q-15](Q-15.md) owns the solver work and lists #495 complete. No changes to its work, labels, official rows, solver or active runs. Preserve [the original time failure](../audit/verifier-dec31-release/jobs/53056540980/164291090836/495/summary.json).

**December 31, 11:10 p.m. Eastern.** [Timing and controls](../log/2026-12-31-X-verifier-495-runtime-Codex.md) support one AVX-512 attempt. [Run 53086560365](https://github.com/jjoshua2/verifier/actions/runs/53086560365) is the only authorized replacement under this budget. No compatible host means no sampling. Leave this reservation open until the outcome is archived.

**January 1, 12:49 a.m. Eastern.** Closed unresolved. All four runners lacked avx512f. [The final job](https://github.com/jjoshua2/verifier/actions/runs/53086560365/job/164393952416) confirmed that neither sampler started. No recovery score or second attempt. See [host evidence](../log/2026-12-31-X-verifier-495-runtime-Codex.md#host-outcome).
