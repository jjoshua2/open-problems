# Sum of eight versions under the second-order factor, 256 and 432 sites

The pair states of pyrochlore 256 and 432 keep a pattern of strong hexagon bonds but break the pattern's own symmetry a little. Eight mirrors and rotations keep the pattern, and the eight versions of the state overlap by 0.74 to 0.96 at 256 sites and 0.54 to 0.86 at 432. Their sum, times a second-order factor of the sum's own local energy, was worked out at 128 sites (`research/spin-phase-map`, results 8 and 9, branch `claude/project-thread-04tkha`, commit 9fbe7904). `wide.py`, `mixfit.py`, `mixed.cpp`, `signsearch.py`, `pattern_symmetry.py`, `hexagon_start.py` and `sum2/` are copied from there. New here: `versions.py`, `sum2/long_sum.py`, and a one-number tuning in `sum2/sum2.py` with s = 0.188 t^2.

## Forecast, written 2026-12-30 22:35 UTC, before any direct sampling

| Sites | One version (sampled) | Sum, forecast | Listed |
|---|---:|---:|---:|
| 256 | -0.49038(1) | -0.4911(3), from 768 reweighted samples | -0.48558 |
| 432 | -0.48907(2) | -0.4897(4), one version plus the gain expected at 256 sites | -0.48851 |

Amplitudes fitted for the sum should lower both by another 0.0002 to 0.0005. At 128 sites they did by 0.0003(2).

Plan: `.github/workflows/pyrochlore-sum-sampling.yml` runs on GitHub's machines. Four `prepare` jobs take the old state (`asis`) or fit it for the sum (`fitted`), tune t and write a forecast from samples. Twelve `sample` jobs then measure the frozen states with new seeds, 32 chains each, half from random starts. Rule: leave out the first quarter of each run. The kind (`asis` or `fitted`) is chosen per cell by the forecast from the `prepare` jobs, not by the sampled energy. A fitted state whose plain sum came out higher than the old one is dropped.

## Why it helps

`images.py` samples one image and measures, for every other image g, the overlap o = <psi|g psi>/<psi|psi> and the energy between them, E_g = <psi|H g|psi>/<psi|g psi>. The plain sum has the energy sum o_g E_g / sum o_g.

| Cell | Overlaps | N (E - E_g) / -ln o | Plain sum below one image, per site |
|---|---|---:|---:|
| shuriken 96 | 0.97, 0.81, 0.81 | 1.9, 1.4, 1.4 | 0.00160(3) |
| shuriken 216 | 0.90, 0.76, 0.75 | 1.2, 1.1, 1.1 | 0.00080(5) |
| shuriken 384 | 0.80, 0.59, 0.58 | 1.7, 1.4, 1.2 | 0.00097(10) |
| pyrochlore 96 | 0.89 | 2.6 | 0.00149(10) |
| pyrochlore 192 | 0.90, 0.82, 0.80 | 2.6, 2.7, 2.6 | 0.00174(7) |
| pyrochlore 256 | 0.95 to 0.72 | 4.4 to 2.9 | 0.00198(14) |
| pyrochlore 432 | 0.83 to 0.55 | 4.8 to 3.4 | 0.00272(20) |
| Shastry-Sutherland 16x16, J = 0.7 | 0.96 to 0.89 | 2.7 to 3.7 | 0.00091(5) |
| Shastry-Sutherland 12x12, J = 0.7 | 0.97, 0.92, 0.92 / 0.87 to 0.81 | 3.0, 2.3, 2.2 / 0.5 to 1.0 | 0.00090(5) |

**The rule:** within a cell, the energy between two images falls nearly in proportion to -ln of their overlap. Independent excitations of energy w give exactly that: two coherent states with the same number of quanta have E - E_g = -w ln o. So the images differ by a cloud of excitations, and the constant is their mean energy in units of J: 1.1 to 1.9 on shuriken, 2.6 on pyrochlore 96 and 192. The 12x12 Shastry-Sutherland state breaks its symmetry in two ways, one with excitations of 2 to 3 J and one with 0.5 to 1 J.

**With the factor** (`after.py`, images corrected one by one): -ln o shrinks to 0.33 to 0.47 of its value on shuriken, 0.32 to 0.38 on Shastry-Sutherland 16x16 and 0.19 to 0.29 on pyrochlore 192. The factor is a step of imaginary time and damps costly excitations most. What it leaves of the asymmetry, the sum removes. The 12x12 Shastry-Sutherland cell shows it best: images that differ by excitations of 2 to 3 J shrink to 0.19 to 0.24, those of 0.5 to 1 J only to 0.55 to 0.74. Predicted gains with the factor: 0.00029(6) at shuriken 96, 0.00039(9) at shuriken 216, 0.0008(3) at Shastry-Sutherland 16x16, 0.0005(1) at 12x12 and 0.0007(3) at pyrochlore 192. Shuriken 96 was sampled at about 0.0003 below one image.

**Use:** `images.py` takes seconds to minutes and tells beforehand whether a state is worth summing. Shastry-Sutherland states at J = 0.8 (10x10 and 12x12) overlap by 0.97 to 0.99 with all their images, and the plain sum gains 0.0003. That can't close their gap of 0.002 to the listed values. Crystal patterns placed elsewhere overlap by 0.02 or less at 96 sites and 0.001 or less from 144 on, so only near copies matter there.

**12x12 at J = 0.7 (`ss12`), eight images, half of them turned:** the pair state is from branch `hubbard-x-shastry-sutherland-cpu-route-20261225` of another agent of this account (`runs/ss12_07_second_s1.npz`). Alone with its factor it gave -0.386003(82) there. Forecast for the sum, written 2026-12-31 00:00 UTC: -0.38687(19). Direct run here: -0.38652(9), first quarter left out. The listed value is -0.383594(18).

## Collect

**In one step:** `python finish_all.py <folder> <checkout of upstream main on a new branch>` downloads every run in `runs.json`, prints the energies and writes one submission folder per system. It can be run again as more jobs finish. Then validate, look for rivals, and commit each folder on its own branch.

By hand, when the runs are done:

1. `gh api repos/jjoshua2/open-problems/actions/workflows/pyrochlore-sum-sampling.yml/runs` gives the run, and `actions/runs/<id>/artifacts` its files (kept 90 days): `prepare_<sites>_<kind>` holds the state (`.npz`), numbers and forecast (`.json`) and logs, `sample_<sites>_<kind>_<seed>` the samples.
2. `python collect.py <folder with the unpacked files>` gives the energies.
3. `sum2/make_entry.py state.npz numbers.json folder` writes the JAX and C++ files of an entry and compares them. The text of the one-version entries (PR 601 and PR 660) can be reused. A new entry goes on a new branch. Never push to theirs.

All runs of 2026-12-30, none needs attention:

| Run | What | Files |
|---|---|---|
| 52854223646 | pyrochlore 256 and 432, eight images, old and refitted | `prepare_<sites>_<kind>`, `sample_<sites>_<kind>_<seed>` |
| 52856003782 | four near copies: `s96`, `v192`, `s216`, `s384` | `copies_<cell>_<seed>` |
| 52856003749 | verifier v1.14.4, both samplers, `s96` | `score_1`, `score_2` |
| 52859122682 | `ss16`, and pyrochlore 256 at t = 0.38 (`v256b`) | `copies_<cell>_<seed>` |
| 52859811380 | `s96all`, sampling and the verifier's second sampler | `copies_s96all_<seed>`, `score_2` |
| 52862711255 | `s96fit`, the same | `copies_s96fit_<seed>`, `score_2` |
| 52861085120 | long refits of `s96all`, `v192`, `s216`, then sampling | `prepare_<cell>_fitted`, `sample_<cell>_fitted_<seed>` |
| 52869680476 | the refit of `v192`, which crashed in 52861085120 | as above |
| 52867224329 | `ss12`, Shastry-Sutherland 12x12 | `copies_ss12_<seed>` |
| 52867224335 | verifier's second sampler: `ss12`, `ss16`, `v192`, `s216` | `score2_<name>` |

One entry per cell: take the state with the lowest sampled energy, and on a tie the one with the lower variance or with verifier runs. For a refitted state from a job, copy its `.npz` and `.json` to `states/` and run `check.sh` first.

A first fit on our machine with rate 0.1, regulator 0.003 and 5,120 samples a step raised the plain sum from -0.48656 to -0.48602 within ten steps. The jobs therefore use rate 0.03, regulator 0.02 and 12,800 (256) or 9,600 (432) samples a step.

## Near copies on other cells, forecasts written 2026-12-30 22:48 UTC before any direct sampling

`copies.py` lists every symmetry of the bond graph and measures how close a pair state is to its own image. Each fitted state has a few images that are neither the same state nor a different one. Their sum needs no new parameters.

| Cell | Copies | Mean ratio to the state | Best entry so far | Sum, forecast |
|---|---:|---|---:|---:|
| shuriken 96 | 4 | 1, 1.01, 0.80, 0.75 | -0.440094(11) (PR 633) | -0.44038(9) |
| pyrochlore 192 | 4 | 1, 0.80, 0.63, 0.55 | -0.496657(24) (PR 429) | -0.49737(17) |
| shuriken 216 | 4 | 1, 0.86, 0.69, 0.48 | -0.439491(13) (PR 343) | -0.43978(8) |
| shuriken 384 | 4 | 1, 0.74, 0.53, 0.41 | -0.439194(26) (PR 635) | -0.43963(10) |

Pyrochlore 96 has 2 copies (ratio 0.86). It is left to its present owner, as is 108.

**All images at shuriken 96 (`s96all`), forecast written 2026-12-30 23:12 UTC before any direct sampling with the factor:** the 128 symmetries turn this pair state into 32 different states. Four are near copies. The other 28, crystals with the strong bonds elsewhere, overlap by 0.02 or less each. Adding all 32 with equal signs restores every symmetry. The plain sum is -0.43786(5) against -0.43761(3) for four copies, both sampled directly, and the forecast with the factor is -0.44053(8), against -0.44030(2) sampled for four. So the small cell gains from mixing its crystal patterns. At 192 and 216 sites the overlaps of the other patterns are already 0.00, so this should fade with size. `.github/workflows/shuriken-96-all.yml` samples it with three seeds and runs the verifier's second sampler. The first sampler would need about 20 hours.

**Pair amplitudes fitted for the sum (`shuriken-96-all-fitted.yml`), started 2026-12-30 23:23 UTC:** f keeps only its own exact symmetries (4, 6 and 9 for shuriken 96, pyrochlore 192 and shuriken 216), and stochastic reconfiguration lowers the energy of the plain sum. At shuriken 96 with all 32 images, 27 steps on our machine took the plain sum from -0.43788(5) to -0.43849(5), and it was still falling. The jobs run 300 steps, or 4 hours, on shuriken 96 (32 images), pyrochlore 192 and shuriken 216 (4 images each), then tune t, write a forecast (`prepare_<cell>_fitted`) and sample with new seeds (`sample_<cell>_fitted_<seed>`). They start when GitHub's queue has room, so expect them around 2026-12-31 15:00 UTC.

**A first refitted state (`s96fit`):** 52 fitting steps here gave a plain sum of -0.43869(5). With the factor the forecast is -0.44049(6), the same as without the refit, at half the variance. Short direct runs (17,408 samples each) agree: -0.44058(7) without the refit and -0.44053(7) with it, against -0.44030(2) and -0.44033(2) for four near copies. Three jobs of `.github/workflows/shuriken-96-fit.yml` sample it with two seeds and run the verifier's second sampler.

**Shastry-Sutherland 16x16, J = 0.7 (`ss16`), forecast written 2026-12-30 23:01 UTC:** four copies with ratios 1, 0.94, 0.94, 0.94 of the state in upstream PR 244, -0.386080(36). The plain sum is -0.38235(12) against -0.38166(11) for one copy. Forecast with the factor, from 3,200 reweighted samples: -0.38685(9). Four further images overlap by less than 0.2; they are the crystal on the other plaquettes. The triangular 14x14 state is already within 1% of its images, so summing them should gain almost nothing.

That pair state is not symmetric in its two spin species, so its copies with every spin turned over differ from it as well (`ss16f`, eight copies). Their plain sum is lower, -0.38260(11), but with the factor the forecast is -0.38665(11), no better than four copies. The jobs use four. The turned copies are in the code (a row of -1 - g(i) in `versions`) and pass the exact test on a 10-site ring.

**Pyrochlore 256, tuning (`v256b`):** the `asis` job of run 52854223646 chose t = 0.27 and forecast -0.4901(6), 768 samples here chose 0.42 and forecast -0.4913(3). Both are noisy. Cells of 128 to 432 sites want 0.36 to 0.42, so three extra jobs use t = 0.38. They were started before any samples of the first jobs existed. Report both.

- `.github/workflows/magnet-copies-more.yml`: `ss16` (3 seeds, 4 hours) and `v256b` (3 seeds, 5.4 hours). Artifacts as in the next line.
- `.github/workflows/magnet-copies-sampling.yml`: nine sampling jobs, up to 5.5 hours. Artifacts `copies_<cell>_<seed>`; `collect.py` reads them.
- `.github/workflows/shuriken-96-verifier.yml`: the unmodified verifier v1.14.4 with both samplers on shuriken 96, up to 5.6 hours each. Artifacts `score_1` and `score_2`, to be joined with `op_verify.py combine`.
- `entry/<cell>/` holds the JAX and C++ files for shuriken 96, 216 and pyrochlore 192. The JAX versions (`sum2/state.py`) pass `logpsi-check` and agree with the C++ code to 2e-6 or better. For shuriken 384, 256 and 432 run `sum2/make_entry.py` first.
- **Direct run at shuriken 96, 2026-12-30:** -0.440329(23) from our own machine after leaving out the first quarter, against the forecast -0.44038(9) and -0.440094(11) for the best entry. Chains from stored and from random configurations agree. The tail index is 1.8 to 1.9, below 2, so the error bar may be too small.
- **To make an entry of a finished cell:** `sh check.sh <name> <state.npz> <numbers.json> <verifier folder> <python>` writes `entry/<name>/` with the check, commit and push it, then `python finish.py <cell> "<folder>/*_<cell>_*.npz" <run address> <checkout of upstream main on a new branch> [score_1.json score_2.json]` writes the submission folder. Then run `scripts/validate.mjs` there, look for rival entries, and push the new branch to the fork. Only for shuriken 96 are there verifier runs.
- **Pyrochlore 432:** entry files are ready and pass `logpsi-check`. The JAX and C++ codes agree to 1e-5 (median) along walks, but differ by up to 0.002 in rare configurations close to a zero of the sum. Say so in the entry.
- A short direct run at 256 sites on our machine gave -0.49081(12) from 1,440 samples, against -0.490382(12) for one version.
