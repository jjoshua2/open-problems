# Independent starFine verification

**December 31 update.** The [subsequent plain pair on 986670bb](memory.md) also passed at **−32062.730 ± .094 µHa/e**. Both crowding checks cleared. The second sampler had R-hat and tail warnings. Keep it separate from the two December 30 measurements below.

## First two verifier runs on December 30

Both full pairs passed. These are fresh evaluations of **one fixed wavefunction** on HEG2D/square_21_P_21_0_30. Units are µHa per electron. The PR #657 comparator uses the earlier four-shell checkpoint and the same unmodified upstream version as the new upstream test. None of these measurements is an organizer result.

| Trial and scorer | Energy ± SE | Sampler separation in SE | Interpretation |
|---|---:|---:|---|
| [#657 star, upstream 1.14.3](../window21/data/upstreamstar/summary.json) | −32062.691 ± .140 | 1.36 | Frozen comparator |
| [starFine, earlier research c33ce403](../window21/data/pairstarFine/summary.json) | −32063.105 ± .105 | .67 | Prior estimate |
| [starFine, plain research 2.10.0](plain.md) | −32062.811 ± .099 | .71 | Speedups off, both crowding checks clear |
| [starFine, upstream 1.14.3](data/upstream/summary.json) | −32062.989 ± .097 | .07 | Fresh same-version comparison |

The local upstream saving against #657 is **+.298 ± .170**, 1.75 SE. The new plain and upstream energies differ by .179 ± .139. Each is within three combined errors of the other and of the previous research measurement. Use the [new four-card arithmetic](data/compare.json) without pooling protocols. The per-electron variance decreased from 1413 and 1436 for #657 to 648 and 642 in the new upstream runs. This is a substantial sampling advantage. The absolute difference is still unresolved at three SE.

The earlier [native comparison](../window21/curvature.md) found +.128 ± .107 on separate samples, +.250 ± .047 on a two-sided bridge and +.287 ± .007 after the signed null control. Those last errors describe within-bank differences. They cannot replace the uncertainties of these absolute pairs. The old influential observation, synthetic stress discrepancy and failed original-range control remain open. No change to [#657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657), whose head 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7 was still queued at the 2026-12-30 09:34 UTC check. No new entry based solely on a 1.75 SE absolute saving.

## Unmodified upstream rehearsal

[Research-index export](https://github.com/jjoshua2/open-problems/tree/314b52df79081e05fd084b3fb722020c040cc526), [upstream 83528b6f](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be), [inputs](data/upstream/input.sha256), [plan](data/upstream/plan.json), [entry](data/upstream/entry.json) and [audit](data/upstream/audit.json). CPU JAX x64, NetKet 3.22.4, 128 chains × 512 draws after burn, 21 moves per draw, chunk 2. Nine physics gates per sampler. This older protocol has no in-pair crowding test. No advertised acceleration, kernel substitution, reported fallback, truncation, nonfinite fields or unreliable-sigma tags. Both samplers gave tail warnings and the second an R-hat warning.

| Card | Seed | Burn moves | Energy ± SE | Variance | ESS bulk / tail | IAT | Halves z | Kinetic z | Hill | Max R-hat | Wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [All-electron, reverse Hessian](data/upstream/first.json) | 9122963 | 2000 | −32062.996 ± .131 | 647.8 | 37636 / 42074 | 1.66 | −.35 | .13 | 2.80 | 1.0090 | 8268 |
| [One-electron, finite differences of ψ](data/upstream/second.json) | 9122964 | 42000 | −32062.982 ± .144 | 642.1 | 30268 / 38673 | 2.02 | −1.12 | .93 | 2.97 | 1.0104 | 3591 |

Bulk ESS/s was 4.55 and 8.43. The run including closing checks took 12110.3 s wall and 6.08 CPU core hours at 1.99 GB peak process-tree RSS. See [plain.md](plain.md) for the two independently checked kinetic paths and held-out charge and triplet responses. Both new pairs cost 6 h 42 min wall together. A good next test is an independent two-sided guided replay of starFine versus star, with explicit inspection of the largest signed gain influence points on both states using packaged x64. Report all rows, both start classes and all chain deletions. A new submission would require its own branch and PR.

## Replay

From research/heg-periodic-fields run `python3 -B finepairs/compare.py` for both pairs without resampling. The script checks card hashes, state and checkpoint, pair qualifications, modes, inverse-variance combinations, independent errors and separation. Plain used the research export at a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c and NetKet 3.23.0. Both environments used Python 3.13.15 and JAX 0.8.3. The pinned launcher at f0dfded8f896d8fa94e5c36960350bfde5380446 and both environment setups are documented in [the replay guide](../window21/replay.md). For an exact historical replay set INDEX to the corresponding frozen export and VPY to its CPU Python. Run from separate fresh disposable research exports, with the frozen rounds source SHA-256 8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c and checkpoint SHA-256 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125.

```bash
# From the research root, before each replay in an empty work directory.
mkdir -p work/window21/rounds
git -C ../.. show feb32fbdaeeee386b8d81034cb35e77aefdba446:qmbl-gas-rounds/state.py > work/window21/rounds/state.py
export HOURS=5 CHUNK=2 HEG_CORES=16,18,20,26
# Choose the matching pair and interpreter in each export.
sha256sum -c finepairs/data/plain/input.sha256
bash window21/verify.sh starFine pair 9122961 9122962
python3 -B window21/receipt.py --plain starFine 9122961 9122962
# In the other export with its own INDEX and VPY
sha256sum -c finepairs/data/upstream/input.sha256
bash window21/verify.sh starFine upstream 9122963 9122964
python3 -B window21/receipt.py --upstream starFine 9122963 9122964
```

These commands reproduce the original measurements. Reserve any independent follow-up through the current index with new seeds, fresh directories and current scorer instructions.
