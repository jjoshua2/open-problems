# Entrant-side QMBL verification of the two-shell state

This directory refers to [the two-shell adapter](../state.py) with [low_spin_685120.npz](../../mode-results/low_spin_685120.npz). The joint eight-shell follow-up is a different model. The [queued submission](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) is also a different model.

## Completed two-sampler measurement

[The extended run](https://github.com/jjoshua2/open-problems/actions/runs/49576560719) completed the second measurement using the same seed. The [official combine output](full/combined.json) gives **−0.019807006160588326 ± 0.000000463528209 Ha per electron**. Both 65,536-sample measurements qualified. The verifier reports verified, claim_ready and new_record against its −0.019659(4) reference. These are entrant-side software results. QMBL maintainers have not scored this state.

| Full scorecard | Method | E/electron in Ha | SEM | Warnings |
|---|---|---:|---:|---|
| [975421](full/score-975421.json) | All-electron moves, reverse-mode Hessian | −0.01980648914 | 6.98e−7 | R-hat 1.0231 |
| [975422](full/score-975422.json) | One-electron moves, finite differences of gradient | −0.01980741497 | 6.20e−7 | R-hat 1.0250 and high-amplitude modes |

The scores differ by 0.992 combined SEM. Both passed all physics gates. Both [first](check-975421.json) and [second](full/check-975422.json) reference checks passed. Positions were identical across runners and reference log amplitudes differed by at most 5.69e−14. The accepted first scorecard is byte-identical to the first measurement below. Only the completed second score enters the final combination.

Compared with the [earlier submitted checkpoint's entrant-side combination](https://github.com/jjoshua2/open-problems/blob/da0c14ee1cb55946666937513e3d69732324c5b7/submissions/HEG2D/square_26_P_13_13_50/2026-12-14_jjoshua2_neural-backflow/combined-official.json), the new central estimate is lower by 4.683 ± 0.664 µHa/e using independent statistical errors. This comparison spans verifier versions 1.11 and 1.12 and different samplers. The statistical errors do not include bias from slow mixing. Neither the submitted branch nor the queued checkpoint was changed.

## Initial timed measurement

The [initial timed run](https://github.com/jjoshua2/open-problems/actions/runs/49565121718) used the unmodified [verifier v1.12](https://github.com/quantum-many-body-leaderboard/verifier/tree/922cbd9e751712b2247d7328967ea5c1f32ec582) on GitHub-hosted CPU runners. Both logpsi checks passed on identical [reference configurations](configs-975421.npz). The largest discrepancy was 2.36e−12 in log absolute amplitude. Both sets of physics gates passed.

| Seed | Sampler | Observations | E/electron in Ha | SEM | Outcome |
|---|---|---:|---:|---:|---|
| 975421 | All electrons | 65,536 | −0.01980648914 | 6.98e−7 | Qualified, R-hat warning |
| 975422 | One electron | 49,152 | −0.01980751197 | 8.93e−7 | Time limit, R-hat and modes warnings |

The second job completed only 12 of 16 required blocks. The [partial combination](partial-combined.json) came from the verifier's printed output. Its verified, claim_ready and new_record fields are all false. The two central estimates differed by 0.90 combined standard errors. Agreement cannot substitute for the missing samples. The [second-sampler retry](../../../../../.github/workflows/heg2d-spin-second.yml) retains the original qualified first score and reruns the second seed from scratch with the same adapter, parameters, verifier revision and 65,536-observation target. Its time budget increases from 0.8 to 2 hours. No partial samples are pooled with the retry.
