---
item: X-triples-residual
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
branch: research/triples-residual
system: HEG2D/square_18_P_9_9_1, HEG2D/square_18_P_9_9_2, HEG3D/sc_14_P_7_7_1, Hubbard/square_64_P_25_8, HEG3D/sc_14_P_7_7_2
method: Projected energy residual fit in three-particle channels orthogonal to pair density channels on frozen trained parents
prior: X-trained-hole-triples, X-heg-residual-pair, X-retained-direction-large, X-hubbard-8x8-response
baseline: Unchanged entries #298, #299, #340, #421, #602. Trained parents and archived development samples from X-trained-hole-triples.
status: done
claimed: 2026-12-30T02:49Z
change: Use the signed local energy gradient. Remove constant and pair components before fitting triples with kinetic or hopping curvature.
gate: Parent within 4 combined SE, positive gain over 1e-7 per electron or site and over three paired chain errors on fresh chains. Check tails and norms. Require corroboration and an independent qualified verifier pair before submission.
budget: Five development archives and up to 24576 fresh draws per cell. CPU only. Extra confirmation and full pairs for credible improvements. Stop on checkpoint, derivative, hopping, nonfinite or parent failures.
---

**Overlap.** Prior fixed low-shell corrections lost. X-retained-direction-large used other Hubbard fillings. X-heg-residual-pair, X-effort-trial, X-heg3d-small-dense-sweep and X-hubbard-cpu-untouched have distinct targets. Trained triples and 8x8 response claims closed. All PRs remain open at [recorded heads](../research/trained-hole-triples/parents.json). GitHub-only refresh. The local executor failed to start. Use Actions in the fork.

- #298 HEG2D/square_18_P_9_9_1 source `4180da403e38d32a2d2a9c30649a10b5dccf0e4c` SHA-256 `d4f4b6b98299c708789a7859408c9545859deba6959a9dd9d5b4880337cb50b6`
- #299 HEG2D/square_18_P_9_9_2 source `70882605b72a728f454cab336043b096f0e08290` SHA-256 `12e55490af91b037a661db3f01f5a2a16faac102f305da1b7ad45669dbe6914b`
- #340 HEG3D/sc_14_P_7_7_1 source `d9927d9dc12ebdfcc9641e33451fd595c547218d` SHA-256 `844701b8c3ccd702466de89074d8806ec8f1547340da26bb4a3103f7cbfabe61`
- #421 Hubbard/square_64_P_25_8 source `8b17511536f6d3f80138b5914a6e3f09a008c558` SHA-256 `8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e`
- #602 HEG3D/sc_14_P_7_7_2 source `86f37b39b871f983e31b547822f3f9068e1af0db` SHA-256 `b005222ff10dfb33fd5c28cef7d9dbc9be863af1072bf58e10371eef85f015ba`

**Plan.** Use run 52658880514 only for development. Freeze coefficients before scoring with fresh chains at seed 590000 plus PR. Fresh sampling can run in parallel with fitting. Compare with the unchanged parent, pair-only, projected triples, both, reverse triples and rescaling the earlier formula. Attribute gains to triples only on an incremental comparison with pairs. Preserve all outcomes, including zero updates.

**2026-12-30T03:04Z update.** [Frozen coefficients](https://github.com/jjoshua2/open-problems/tree/91aaa338fac100143f477a1b143f344312fb10af/research/triples-residual/data), [first panel](https://github.com/jjoshua2/open-problems/actions/runs/52666886964) and [confirmation](https://github.com/jjoshua2/open-problems/actions/runs/52667035957). Only 3D #340 and #602 met both screening thresholds twice. Gains at 1 and 2 were +0.522 ± 0.113 and +1.493 ± 0.180 µHa/e, repeated at +0.660 ± 0.158 and +1.731 ± 0.191. These are matched screens. Both 2D cells stopped below the threshold. #421 differed between panels, so it has [one longer warm-up](https://github.com/jjoshua2/open-problems/actions/runs/52667499204) at unchanged coefficients within the original budget.

[Plain research pairs](https://github.com/jjoshua2/open-problems/actions/runs/52667412146) at 4382c43698c49cc8484127123e9275d269088c23 with 248067cfa4da20afa2d92c50c1670c1254aa2b9b. #340 uses 791340 and 892340. #602 uses 791602 and 892602. Require two qualified independent cards, consistency and a defensible margin over the live target. Keep the incremental comparison with our own pending parents separate. Stop on gate failure, unreliable statistics or wall cap and retain evidence. Do not reroll. No changes to open entries.

**2026-12-30T03:15Z.** The [matched results](../log/2026-12-30-X-triples-residual-Codex.md) and portable checkpoints are archived. #421 gained 8.110 ± 1.854 millionths of t per site after 192 warm-up blocks. Two independent positive replications warrant an exploratory [research pair](https://github.com/jjoshua2/open-problems/actions/runs/52668801050) despite a weak first panel. Joint did not reliably beat the pair-only refit. The 3D release stores all new coefficients in the checkpoint. Both [upstream pairs](https://github.com/jjoshua2/open-problems/actions/runs/52668668183) passed release equivalence checks and started with distinct seeds. The initial version-display error stopped both setup jobs before scoring. Keep the original research pairs as separate checks. Do not combine with upstream or pick the more favorable score.

**2026-12-30T03:56Z.** Both 3D gas releases passed our upstream pairs and the prior research pairs. The official target margins from the upstream checks were 9.78 and 13.20 combined SE, with tail warnings. Both entry branches passed 25 format tests. The integration received HTTP 403 opening each upstream PR. [Submission links and raw evidence](../research/triples-residual/README.md#submission-status). No official result or new PR. Gas and 2D scope released. The 8×8 Hubbard pair is the only remaining measurement.

**2026-12-30T05:55Z closure.** All five paired runs finished. Both local upstream gas pairs and the research Hubbard pair qualified with tail warnings. #421 used the research warm-up fix. Three separate release branches passed format and live-target checks. GitHub denied all three upstream PR creation calls with HTTP 403. No official results or submissions claimed. [Final log](../log/2026-12-30-X-triples-residual-Codex.md) and [submission links](../research/triples-residual/README.md#submission-status). All scope released.
