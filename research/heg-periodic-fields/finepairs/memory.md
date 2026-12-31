# Plain starFine on the December 30 memory-aware verifier

**Passed at −32062.730 ± .094 µHa per electron** on HEG2D/square_21_P_21_0_30. The two measurements differ by 1.02 combined SE. This is an independent research check. It uses the same starFine state as the [original two pairs](README.md). No training or solver changes. Both the prior and new plain pins identify as research 2.10.0. Their commits differ. Keep all results separate.

[Reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-fine-memory.md) · [frozen index](https://github.com/jjoshua2/open-problems/tree/a6b16ff6013f67f261d50c8c4c28b026b6592704) · [research-stable](https://github.com/jjoshua2/verifier/tree/986670bb285847f33a3fe917b9f64bea7a374723) · [inputs](data/memory/input.sha256) · [plan](data/memory/plan.json) · [summary](data/memory/summary.json) · [entry](data/memory/entry.json) · [audit](data/memory/audit.json) · [all contrasts and slopes](data/memory.json)

| Move and kinetic method | Seed | Burn moves | Energy ± SE | Variance | ESS bulk / tail | IAT | Halves z | Kinetic z | Hill | Max R-hat | Wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [All, reverse Hessian](data/memory/first.json) | 9122965 | 2000 | −32062.643 ± .127 | 637.9 | 38271 / 43449 | 1.61 | −.55 | .20 | 3.05 | 1.0089 | 7843 |
| [One, finite differences of ψ](data/memory/second.json) | 9122966 | 42000 | −32062.837 ± .141 | 655.5 | 30423 / 36877 | 1.98 | +.17 | 1.07 | 2.89 | 1.0128 | 3660 |

128 chains × 512 retained draws, 21 moves per draw. Both completed all 65536, qualified and passed all ten physics gates. The first had no warnings. The second had R-hat and tail warnings. Neither had an unreliable sigma tag, burn cap, nonfinite result, skipped kernel check or reported fallback. Speedups off, one worker, chunk 2, no custom kernel. Bulk ESS/s 4.88 and 8.31. Variances are (µHa/e)². In 256 checks each, independent kinetic discrepancies had maxima .00459 and .00110 µHa/e. Of 128 crowded starts, 126 dispersed in 1000 moves (34.8 s) and the other two remained at log magnitude ≤6.3 versus ordinary 28.7. With single-electron proposals all 128 dispersed in 2650 moves (89.9 s). Both clear. The complete job including checks took 11944.1 s, 5.92 CPU core hours, peak tree RSS 2.07 GB. Time outside the two sampler clocks totaled 441.0 s.

## What repeated

| Same checkpoint, new minus earlier | µHa/e | Combined SE units |
|---|---:|---:|
| [Plain 248067cf](data/plain/summary.json) | +.081 ± .137 | .59 |
| [Unmodified upstream 83528b6f](data/upstream/summary.json) | +.260 ± .135 | 1.92 |
| [Older research c33ce403](../window21/data/pairstarFine/summary.json) | +.376 ± .141 | 2.66 |

The two planned comparisons clear the three-SE consistency criterion. The last is historical context. Differences between pins conflate new seeds and software changes. The marginal slopes below exceeded three errors each in all four plain cards with matching sign. These new slopes use 64 test chains per move, in µHa/e per training SD of log amplitude.

| Band | All | One |
|---|---:|---:|
| charge 7 | −2.324 ± .307 | −1.867 ± .308 |
| charge 8 | +2.622 ± .294 | +2.533 ± .345 |
| charge 9 | −2.435 ± .291 | −2.559 ± .332 |
| charge 10 | +2.356 ± .270 | +2.284 ± .293 |
| charge 12 | +1.136 ± .294 | +1.421 ± .251 |
| triad 23,25,26,29 | +1.480 ± .257 | +1.681 ± .342 |

Charge 6 and 11 cleared both new cards only. These related tests do not establish a gain. Use the [previous finite-step result](../window21/curvature.md) to assess price before another fit. The matched unmodified-upstream comparison to #657 is still +.298 ± .170 µHa/e. The live organizer thread still showed the original head queued December 30 at 23:55 UTC. No entry change.

## Repeat

For the compact check run `python3 -B finepairs/memory.py` from the research root. For the historical run use an empty disposable export with the [original setup](README.md#replay) and the frozen index above as INDEX. VPY selects the research Python 3.13.15 CPU environment with JAX 0.8.3 and NetKet 3.23.0. The only changes in the scratch wrapper and receipt were the pin substitutions shown here. Both are checked bytewise by [compare.py](compare.py). Make no change to an active worktree.

```bash
# Same frozen state.py, trial and instance as in README.md.
export HEG_CORES=16,18,20,26 HOURS=5 CHUNK=2 JAX_ENABLE_X64=1
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_WAIT_POLICY=PASSIVE
sed -i 's/248067cfa4da20afa2d92c50c1670c1254aa2b9b/986670bb285847f33a3fe917b9f64bea7a374723/g' window21/verify.sh window21/receipt.py
sha256sum -c finepairs/data/memory/input.sha256
bash window21/verify.sh starFine pair 9122965 9122966
python3 -B window21/receipt.py --plain starFine 9122965 9122966
```

The pair wrapper adds --plain and --heg-residuals. An independent replication needs new seeds, the current index instructions and its own reservation.
