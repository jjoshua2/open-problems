---
item: X-retained-direction-large
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: 0.055744%
date: 2026-12-29
index_commit: c20cfb40b939d4a4eda4b345a19736387514cb50
system: Heisenberg/pyrochlore-2x2x4_64_P and Heisenberg/shuriken_96_P, Hubbard/square_64_P_28_8 and Hubbard/square_64_P_28_4
method: Projected residual optimization with a retained direction on queued checkpoint families
prior: X-impurity-variance-step, X-spin-burn-verified, X-hubbard-8x8-response
baseline: Signed quadratic spin #632 and #633 and periodic 28+28 Hubbard #419 and #420. Test changes relative to the current parent.
control: passed parent fixture and Hamiltonian checks, first-step equality, frozen C vs JAX checks after shuriken recovery, Hubbard hop replay
comparison: Pyrochlore 64 minus #632 is -0.00027752/site, nominal combined SE 0.00003071 with first-sampler sigma unreliable. Independent paired screen -0.00027672 ± 0.00000883/site
retry: Refit the global quadratic first, compare a half step against a reset with identical data. For Hubbard test the isolated empty-site term on new U=8 cells before refitting all channels
outcome: mixed
evidence: research only
evaluator: jjoshua2/verifier at 26ecd95d430f5f2b24f21cb1c4c84410a74cd510 and separate shuriken time-budget recovery at 0cc96966e85493fce7f28d19c43e365bd15eec0d
artifacts: research/retained-direction-large/README.md, screen.json, influence.json, pyro64, shuri96, hybrid96 and solver branch
branch: research/retained-direction-large
commit: 645d369c94a317e85774b6e973e240697d4b416e
pr: none
---

[Claim](../claims/X-retained-direction-large.md) · [Results, controls, timing and warnings](../research/retained-direction-large/README.md) · [Checkpoints and commands](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large)

Each change in the table compares to the existing state of the same system. Lower is better. The gain field is the percentage difference of the pyrochlore pair mean from the queued #632 mean. Its first score has unreliable sigma. The other entries do not contribute to that field. No competition submission was changed.

| System | Attempt and units | Outcome |
|---|---|---|
| Heisenberg/pyrochlore-2x2x4_64_P | [Frozen pair](../research/retained-direction-large/pyro64/summary.json) against #632 | Internal best −0.49812351/site, nominal SE 0.00002264. Both full samplers lower, with mixing and tail warnings. The separate paired screen also improved in 63/64 chains. |
| Heisenberg/shuriken_96_P | [Half step](../research/retained-direction-large/screen.json) against #633 | Paired screen −27.6 ± 2.5 millionths/site. [Ordinary PT timed out](../research/retained-direction-large/shuri96/summary.json) after 36,864 draws. [Hybrid PT](../research/retained-direction-large/hybrid96/summary.json) timed out at the same count. No qualified pair. |
| Hubbard/square_64_P_28_8 | 13 existing channels, then 10 new diagonal channels and one isolated charge control vs #419 | Retuning was inconclusive. The local empty-site half step gave −3.64 ± 0.93 millionths/site in paired sampling. Too small to call a record. |
| Hubbard/square_64_P_28_4 | Same tests vs #420 | Ten-channel half step −3.87 ± 1.25 millionths/site in paired sampling. The reset did almost as well. Isolated charge term +0.63 ± 0.33. Screen only. |

A global quadratic refit alone recovered most of both spin gains. Retention mainly helped the first two steps. The accepted pyrochlore half step had **higher** estimated total energy variance than the old state. A variance-only objective would have discarded it. Use variance to flag a risky step and compare the resulting energies on separate draws. The report includes all seed sets, the full-step reversal, unsupported error bars, and the failed original shuriken extreme-row check.

The verification cards record 5843.7 and 1666.8 wall seconds for pyrochlore and 15,202.5 and 14,477.1 for the two incomplete shuriken attempts. The 10.33 summed scorer hours overlap in wall time. Each C adapter used nine OpenMP threads with passive waiting on a shared machine. Actual scorer CPU consumption is unknown. Custom sampling cost about 1.63 CPU core-hours. The shuriken change followed the [conditional protocol](https://github.com/jjoshua2/open-problems/commit/66e5b8f960c95546418a023d5cf66ce97edc2e50). Seed 181215304 was planned and never launched. Both attempts have terminal verdicts. The index advanced to checkpoint-capable c33ce403 during the second attempt. There was no resume or pin change within a pair.
