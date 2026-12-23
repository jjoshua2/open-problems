# 74 electrons, 2D square cell, rs 30: Gaussian-crowding state

**Update, 2026-12-23:** the recommendation below has been carried out. At 1:42 PM ET on Dec 23, 2026, Muse updated upstream [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) to this exact state, with the same `checkpoint.npz` (SHA-256 `924f3def…ee6b2`). [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) also now pins a `.npz` checkpoint, the one in `packages/heg2d-114-rs30-crowding` on branch `claude/project-thread-lwwcl2-114` (fork PR 7).

**Original recommendation: update the entry in [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) to this state.** It is lower in energy by 2.86 ± 0.21 µHa per electron, and the flagged kinetic check is resolved. The checkpoint file that #95 points to now also can't be read by the official verifier, so #95 needs a change in any case.

Evidence kind: our own sampling, plus one reduced run of the official verifier's code. Nothing here is an official result.

## Results

| Check | Result |
|---|---|
| Energy, four new independent runs | **−31907.45 ± 0.23 µHa/e** (listed value to beat: −31662 ± 4) |
| Energy below the #95 state, same samples | **2.857 ± 0.210 µHa/e**; the four runs give 3.11, 2.63, 2.99 and 2.71 |
| Kinetic check, earlier flagged at +34.03 ± 13.90 | **−1.82 ± 2.06 µHa/e** |
| Weights against the reference C++ code | log\|psi\| within 3.2e-12, gradients within 6.1e-11, all signs equal |
| `op_verify.py logpsi-check` | pass, on 64 configurations with reference values from the C++ code |
| Reduced verifier run, 2,048 samples | all 9 physics gates pass; **the chain-mixing gate fails** (R-hat 1.198, limit 1.05) |
| Mixing at the full official length | 1.023 and 1.019 for the two samplers: a warning, which still qualifies |
| Full verifier measurement | **not done**, see below |

### The paired gain

The Q-03 log combined four estimates to 3.793 ± 1.351 µHa/e. The new value agrees with that and has an error bar six times smaller. The Q-03 estimates scattered more than their error bars suggest (chi-squared 6.0 for 3 degrees of freedom), because the finite-difference local energies were noisy. The runs here use the analytic local energy.

### The kinetic check

The kinetic energy can be computed from the Laplacian or from the squared gradient, and the two averages must agree. They differed by 2.4 standard errors in the published run of 12 chains with 464 samples each.

- Four new runs of 32 chains with 2,400 samples each differ by −4.95 ± 3.83, +0.10 ± 4.55, −3.24 ± 3.51 and +0.79 ± 4.63.
- Repeating the published run with its own seed and settings on this machine gives +8.62 ± 17.50. The random walk is different here, because rounding differs between processors.
- Chains started spread out and chains started compact agree.

So the flag was a statistical fluctuation, not a defect of the state.

### The checkpoint format

The verifier reads the parameters of a JAX state from `.npz` or `.msgpack` files. The checkpoints pinned by [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) and [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) are `.json` files. With verifier v1.14.2, both stop with `msgpack.exceptions.ExtraData` before any sampling. Of the entries on our `submit-*` branches, these are the only two with a `.json` checkpoint.

Here the weights are in `checkpoint.npz`, and `state.py` reads them from there. #141 needs the same change.

**Update, 2026-12-23:** both entries have since been changed. #95 now pins the `.npz` checkpoint of this package, and #141 pins an `.npz` checkpoint of the same 114-electron state.

### The verifier run and the gate that failed

`checks/reduced_score.py` calls the scoring code of verifier v1.14.2 with 32 chains and 2,048 samples, where the official budget is 128 chains and 65,536 samples. It gave −31908.68 ± 4.04 µHa/e. These gates passed: Madelung term, both kinetic gates, continuity, gradient, compression, repeat, antisymmetry and twist. The card's status is **fail**, because of the R-hat of log|psi|.

To see whether that would also happen officially, `checks/full_budget_mixing.py` repeats the verifier's sampling with the C++ code and applies the verifier's own `stats.diagnose`:

| Samples per chain | R-hat, moves of all electrons (first measurement, 128 chains) | R-hat, moves of one electron (second measurement, 32 chains) |
|---:|---:|---:|
| 64 | 1.150, fail | 1.135, fail |
| 128 | 1.102, fail | 1.059, fail |
| 256 | 1.058, fail | 1.033, warning |
| 512 (official) | 1.023, warning | 1.019, warning |

The failure comes from the short run. Warnings don't stop an entry from verifying. The second column used a quarter of the official chains and a burn-in of 20,000 moves instead of 148,000. No other statistical gate failed at 512 samples.

## What was not done

- **A full verifier measurement.** On this CPU the first one would take about four days, because each of the 65,536 local energies takes the verifier about 5 seconds. The two official measurements still have to be run on a GPU.
- **Memory on a GPU was not measured.** The verifier's `--chunk-size` option limits it if needed.
- **The 114-electron state was not repackaged.**

## Files

- `state.py`, `checkpoint.npz`: the state. SHA-256 of the checkpoint: `924f3deff26e8f298eea040608684855c88545a0faaae87aca1fc0572caee6b2`.
- `entry/`: `metadata.yaml`, `README.md` and `log.txt`, ready for the entry folder. The metadata passes the leaderboard's metadata schema and pins the commit that holds the code, so keep this branch.
- `results/`: output of every check.
- `checks/`: the scripts.

## Reproducing

```bash
cd checks
bash prepare.sh /tmp/work                # fetches the pinned states, builds the C++ sampler (about 3 minutes)
export WORK=/tmp/work
python compare_states.py configs.npz     # weights, and the input for logpsi-check
for i in 1 2 3 4; do python long_run.py 74302600$i y$i.npy; python paired.py y$i.npy 12 p$i.npz; done
python kinetic.py long_runs.json y?.npy
python combine_paired.py p?.npz
python reduced_score.py VERIFIER .. INSTANCE.json 7430 card.json        # about 30 minutes
python full_budget_mixing.py VERIFIER all 743027000 128 2000 512 1.1657 all.npz
python full_budget_mixing.py VERIFIER one 743028000 32 20000 512 11.7 one.npz
python full_budget_mixing.py VERIFIER judge all.json all.npz
```

`VERIFIER` is a checkout of the [verifier](https://github.com/quantum-many-body-leaderboard/verifier) with its `requirements.txt` installed. The instance file is `research/heg2d-rs50/neural/HEG2D-expansion/instances/74_P_37_37_30.json` in the folder that `prepare.sh` checks out.
