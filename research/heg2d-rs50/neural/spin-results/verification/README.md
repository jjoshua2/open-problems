# Entrant-side QMBL verification of the two-shell state

This directory refers to [the two-shell adapter](../state.py) with [low_spin_685120.npz](../../mode-results/low_spin_685120.npz). The joint eight-shell follow-up is a different model. The [queued submission](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) is also a different model.

The [initial timed run](https://github.com/jjoshua2/open-problems/actions/runs/49565121718) used the unmodified [verifier v1.12](https://github.com/quantum-many-body-leaderboard/verifier/tree/922cbd9e751712b2247d7328967ea5c1f32ec582) on GitHub-hosted CPU runners. Both logpsi checks passed on identical [reference configurations](configs-975421.npz). The largest discrepancy was 2.36e−12 in log absolute amplitude. Both sets of physics gates passed.

| Seed | Sampler | Observations | E/electron in Ha | SEM | Outcome |
|---|---|---:|---:|---:|---|
| 975421 | All electrons | 65,536 | −0.01980648914 | 6.98e−7 | Qualified, R-hat warning |
| 975422 | One electron | 49,152 | −0.01980751197 | 8.93e−7 | Time limit, R-hat and modes warnings |

The second job completed only 12 of 16 required blocks. The [partial combination](partial-combined.json) came from the verifier's printed output. Its verified, claim_ready and new_record fields are all false. The two central estimates differed by 0.90 combined standard errors. Agreement cannot substitute for the missing samples. The [second-sampler retry](../../../../../.github/workflows/heg2d-spin-second.yml) retains the original qualified first score and reruns the second seed from scratch with the same adapter, parameters, verifier revision and 65,536-observation target. Its time budget increases from 0.8 to 2 hours. No partial samples are pooled with the retry.
