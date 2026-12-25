# What the pair terms are worth in the dense 2D gas (rs 1)

Made by an AI system (Claude), not checked by a person. Energies in hartree per electron.

**Question.** The second-generation states have three rounds of iterated backflow and two sums over opposite-spin pairs (joint motion, lifts). Which part gives the gain?

**Method.** `ablate.sh` takes the trained state of a cell, removes the lifts (`motion`), both sums (`none`) or nothing (`full`, a control), trains 300 more steps with the same settings and does the same two full verifier-protocol runs.

## Forecast, written on 2026-12-24 at 22:38 UTC, before the runs at 26 and 42 electrons

Ring theory for the finite cell (`research/gas-pair-amplitude/theory/ring.py` of thread "Discover formulas across all records") says what share of the correlation energy a state with backflow alone leaves, and what the joint pair motion (`JBTS`) brings back.

| Electrons | Left after backflow | Joint motion brings back |
|---|---|---|
| 18 | 0.945% | 0.731 mHa |
| 26 | 1.750% | 1.268 mHa |
| 42 | 1.107% | 0.862 mHa |

At 18 electrons removing both sums cost 0.452 ± 0.049 mHa (known when this was written), 0.62 of the theory's number. Iterated backflow with three-electron features may already hold a part. With the same factor the forecast is a loss of **0.78 mHa at 26 electrons and 0.53 mHa at 42**. The order 26 > 42 > 18 does not depend on the factor.

## Second forecast for 42 electrons, written on 2026-12-25 at 00:48 UTC

Written while the state without pair terms was training at 42 electrons. One training step had been seen (-0.2313 ± 0.0001), no full run. The forecast above missed at 26 electrons (loss 1.26 ± 0.05 mHa). Splitting the loss explains why: joint motion gave 0.42 and 0.38 of the theory's `JBTS` number at 18 and 26 electrons, and the lifts gave 0.7 and 1.1 of what the theory leaves after `JBTS` (0.178 and 0.693 mHa). At 42 electrons the theory has 0.862 and 0.278 mHa. So we expect 0.34 mHa from joint motion and about 0.25 mHa from the lifts, **0.6 mHa in all**.
