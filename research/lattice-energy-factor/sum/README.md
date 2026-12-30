# Sum of eight versions under the second-order factor, 256 and 432 sites

The pair states of pyrochlore 256 and 432 keep a pattern of strong hexagon bonds but break the pattern's own symmetry a little. Eight mirrors and rotations keep the pattern, and the eight versions of the state overlap by 0.74 to 0.96 at 256 sites and 0.54 to 0.86 at 432. Their sum, times a second-order factor of the sum's own local energy, was worked out at 128 sites (`research/spin-phase-map`, results 8 and 9, branch `claude/project-thread-04tkha`, commit 9fbe7904). `wide.py`, `mixfit.py`, `mixed.cpp`, `signsearch.py`, `pattern_symmetry.py`, `hexagon_start.py` and `sum2/` are copied from there. New here: `versions.py`, `sum2/long_sum.py`, and a one-number tuning in `sum2/sum2.py` with s = 0.188 t^2.

## Forecast, written 2026-12-30 22:35 UTC, before any direct sampling

| Sites | One version (sampled) | Sum, forecast | Listed |
|---|---:|---:|---:|
| 256 | -0.49038(1) | -0.4911(3), from 768 reweighted samples | -0.48558 |
| 432 | -0.48907(2) | -0.4897(4), one version plus the gain expected at 256 sites | -0.48851 |

Amplitudes fitted for the sum should lower both by another 0.0002 to 0.0005. At 128 sites they did by 0.0003(2).

Plan: `.github/workflows/pyrochlore-sum-sampling.yml` runs on GitHub's machines. Four `prepare` jobs take the old state (`asis`) or fit it for the sum (`fitted`), tune t and write a forecast from samples. Twelve `sample` jobs then measure the frozen states with new seeds, 32 chains each, half from random starts. Rule: leave out the first quarter of each run. The kind (`asis` or `fitted`) is chosen per cell by the forecast from the `prepare` jobs, not by the sampled energy. A fitted state whose plain sum came out higher than the old one is dropped.

## Collect

The runs need no attention. When they are done:

1. `gh api repos/jjoshua2/open-problems/actions/workflows/pyrochlore-sum-sampling.yml/runs` gives the run, and `actions/runs/<id>/artifacts` its files (kept 90 days): `prepare_<sites>_<kind>` holds the state (`.npz`), numbers and forecast (`.json`) and logs, `sample_<sites>_<kind>_<seed>` the samples.
2. `python collect.py <folder with the unpacked files>` gives the energies.
3. `sum2/make_entry.py state.npz numbers.json folder` writes the JAX and C++ files of an entry and compares them. The text of the one-version entries (PR 601 and PR 660) can be reused. A new entry goes on a new branch. Never push to theirs.

A first fit on our machine with rate 0.1, regulator 0.003 and 5,120 samples a step raised the plain sum from -0.48656 to -0.48602 within ten steps. The jobs therefore use rate 0.03, regulator 0.02 and 12,800 (256) or 9,600 (432) samples a step.
