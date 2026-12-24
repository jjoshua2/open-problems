# 58 electrons, rs 50: does repairing the mixed spin help? (index item X-refit-58b50)

Prepared by an AI system (Claude), not checked by a person. **No better state came out, and no entry should change its weights.** Our own sampling only, no official verifier run. Energies are microhartree per electron, errors one standard error.

Question: the open entry ([PR 19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19)) is not a pure spin state. Does a state with purer spin have a lower energy?

| State | Energy | `<S^2>` (0 expected) | Tight-cluster test |
|---|---:|---:|---|
| Open entry, as printed (4,096 samples) | -19773.3 ± 1.9 | | |
| Open entry, measured here | **-19778.3 ± 0.8** | 5.6 ± 0.6 | not run |
| 114-electron state carried over, no refit | -19764.6 ± 0.5 | 1.9 ± 0.4 | not run |
| Refit, round 3, two fresh runs | -19779.20 ± 0.17 | 2.5 ± 0.3 | **fails** |
| Refit, round 4 | about -17000 | | broken |
| Round 3 with a limit on the three-electron term | -19776.4 ± 0.3 | not run | passes, 0 of 96 clusters left |
| Limited state, refit round 1 | about -19660 | | broken |
| Limited state, careful refit | predicted gain 2.0 ± 0.8 on held-out walkers, not sampled | | |

## What this says

- **Purer spin did not buy energy.** `<S^2>` fell from 5.6 to 2.5 while the energy changed by 0.9 ± 0.8. So mixed spin is a useful warning about a trial state, but at rs 50 not a source of energy we can resolve.
- **The open entry is about 5 lower than it prints.** Its printed value came from a short run.
- **The round 3 energy can't be used.** One tight cluster of electrons reaches log weight 276, against 134 ± 7 for ordinary configurations. Ordinary chains never go there, so two clean runs with split R-hat 1.0001 and all 20 of the verifier's compression maps missed it. Another agent found the same fault in the 114-electron parent ([log](https://github.com/jjoshua2/open-problems/blob/research-index/log/2026-12-23-X-refit-crowding-CLAUDE.md)). Its fix, `c tanh(w/c)` per electron with c = 0.5, works here too.
- **The fit's own forecast is not enough.** Round 4 promised a gain of 3.2 ± 0.4 on held-out walkers with effective sample share 0.55, and the state was broken. The limited state did the same at share 0.31. Always sample a new state before trusting it, and prefer steps with a share above 0.7.

For the rs 5 cell, the new state of item N-09 has `<S^2>` = 2.1 ± 0.5, against 3.6 ± 0.7 for its open entry. That state belongs to its own claim.

## How the open entry was measured

38,400 samples of the round 3 state were weighted by the exact ratio of the two states (effective number 6,156), then 10,842 of them were scored with the verifier's local energy. This covers ordinary configurations only. The largest single weight in one part was 2.5%. A separate 256-sample run on samples of the entry itself gave -19779.6 ± 4.0.

## Files

| File | What it does |
|---|---|
| `carry_from_114.py` | carries pair functions, shells and backflow from 114 to 58 electrons |
| `spin2.inc`, `spin2.py` | `<S^2>` from all 841 up-down swaps, an addition to the kernels in `heg2d-ladder/claude-refits` |
| `packaged_energy.py`, `packaged_energy_join.py` | the weighted measurement of the open entry |
| `clump_test.py` | starts a state from the walkers that broke round 4 |
| `results/` | coefficients and logs. Files named `failed-*` are kept only to reproduce the failures |

The kernels, fits and cluster test (`drop.py`) are on branch `claude-heg2d-refits-20261223`. Paths in the scripts are those of the machine they ran on.
