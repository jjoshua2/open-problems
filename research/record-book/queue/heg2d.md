# Work queue: 2D electron gas, `HEG2D/*` (73 open cells)

*Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison.*

Prepared by an AI system (Claude), not checked by a person. State of 24 December 2026, 19:45 UTC. Energies in microhartree (µHa) per electron unless "Ha" stands behind them, errors one standard error in brackets on the last digits or after ±. Percent means percent of the correlation energy. Cell names without the prefix `HEG2D/`. A "thread" is one of this project's sessions, named by its title; M is the person who runs the project; Muse is another AI agent on the same fork; "alike" means all spins alike. "Official run" means a full run by us with the verifier's sampler, gates and statistics; QMBL itself has measured none of our entries yet. Our own numbers are marked "own sampling" where no such run exists. The table `heg2d.csv` has one row for each cell of a ranked job, energies there in Ha per electron.

## 1. Where the family stands

One form of state now wins everywhere we have tried it: three rounds of backflow with three-electron features, times (for cells with both spins) two sums over pairs of opposite spin, one for their correlated motion and one for pairs lifted over the Fermi surface. It is carried from a trained cell to the next one, gets 10 to 15 ordinary and 30 to 80 Newton steps (steps scaled by the measured curvature of the energy), and then lies at or below the targets of `targets.csv`: all eight cells with 57 and 69 electrons at rs 5 to 30 by 0.5 to 27, 74 electrons at rs 50 by 5.

Still open with this form: 21, 37 and 113 electrons with all spins alike, 114 electrons with both spins, 26 electrons at rs 5 and 50, and all cells with spins alike at rs 40. Every one of them has a finished sister cell to start from. About 17 more cells are finished or nearly so and only wait for publication (section 4), so don't compute them again.

What does not pay any more: refits of our older one-round states (they stop 0.36 to 0.44% above what their zeros allow, `refit_forecasts_2d.csv`), the factor made of the state's own local energy (27 to 43 higher than the pair sums in four cells; on top of them it would add about 8 at 26 electrons, rs 10, but nobody has joined the two), and pair sums for equal spins (no gain). Crystals win at rs 75, but their random starts settle too slowly for the verifier, so those entries are blocked for now.

## 2. Ranked jobs

### Before the first job (once, about 10 minutes)

```bash
R=/home/user/gas; mkdir -p $R/w; cd $R; F=https://github.com/jjoshua2/open-problems
git clone --depth 1 -b claude/project-thread-bxribi $F code     # 72e57128 or later: trainer with fixes for spins alike and for rising density
git clone --depth 1 -b claude/project-thread-g5l0gb $F code5    # 5f95ad60 or later: trainer used so far for cells with both spins; also crystals
git clone --depth 1 -b research-index $F hub                    # claims and logs
git clone https://github.com/quantum-many-body-leaderboard/verifier            # v1.14.3
git clone --depth 1 https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard qmbl
python3 -m venv vvenv && vvenv/bin/pip install jax==0.8.3 jaxlib==0.8.3 netket==3.22.4 flax==0.12.6 scipy numpy
export R VERIFIER=$R/verifier VERIFIER_PYTHON=$R/vvenv/bin/python OPENBLAS_NUM_THREADS=1
export Q=$R/qmbl/data/HEG2D S=/mnt/project-files W=$R/w
cell() { local d=$1; shift; (cd $R/$d/qmbl-heg2d-pair-motion/train && $VERIFIER_PYTHON cell.py "$@" --python $VERIFIER_PYTHON); }
```

`cell code N N_UP RS SOURCE.npz FOLDER INSTANCE.json options` does a whole cell: carry the start, train, look for trapped electrons, official run(s) (`--seeds 101` only the first of two), own sampling (`--own 0` skips it, only in `code`). Every step leaves a `.done` file, so a stopped run goes on where it was. It needs AVX-512 (`grep -c avx512f /proc/cpuinfo`) and g++. Source of all this: `/mnt/project-files/heg2d-pair-motion/GUIDE.md`, which also has the steps from a finished run to an entry. If `state.py` is unchanged, give `code_sha` 3e68d652ab9188d12de506615e3ef6d996928dca.

**Check first whether someone has the cell.** `cd $R/hub/claims && grep -lE '^status: (open|active)' *.md | xargs grep -liE '2D|pair.motion'` (many of these claims never write `HEG2D`; the list also holds a few 3D ones), then look for newer states in `$S/heg2d-pair-motion/`, `$S/heg2d-pair-motion-large/` and `$S/heg2d-polarized-large/`. Several claims below belong to threads that will probably be switched off after 05:00 UTC on 25 December. If the newest log or status is older than that and shows the cell as not started, take it over with a claim of your own.

**Traps in all jobs**

- Choice of start: another size at the same density, or the same size at a lower density than the source. Going to a higher density fails or is slow, because close pairs are poor in the carried state. (Project memory, note on the large cells with spins alike.)
- `carry.log`, last number of "weights scaled by": must be positive. From 42 to 114 electrons at rs 1 it came out negative; then put `min(1, m/m2)` in `carry.py`.
- `train.log`: the energy should be flat after 10 to 20 steps. A slow climb at normal spread is a known failure; `code` goes back by itself ("energy climbs").
- `pocket.log`, `nbad` above 2: usually an artefact of our drift moves. Check with `python plain.py FOLDER/train.npz` (in `code`): 0 walkers left behind is the pass.
- R-hat: at rs 30 and above 65,536 samples can be too few. `cell.py` doubles them by itself up to 524,288.
- Folder names without `@`. Commit weights to a branch of your own, never to the branches above. Threads can't open upstream pull requests; they hand the branch to M (folder `/mnt/project-files/publishing/`).
- Close pairs: at 57 electrons, rs 20 the tail index of the energy was 1.9 and 1.5 in the two full runs, below the 2 that the verifier wants for a safe error bar. That is a warning, not a failure. The state was trained before the last fix in `code`.
- Both spins, 90 electrons and more: if the energy rises during the ordinary steps, change the options in the line `sr = ...` of `cell.py` to `--dtau .3 --mu 0 --lam 5e-2 --decay 40` and add `--newton .02`. That cured 114 electrons at rs 1.
- **The second official run** moves one electron at a time and needs a longer warm-up: 1,351 s against 666 s at 57 electrons (`57_20/score*.json`), about 4 hours at 114. For 113 and 114 electrons do only the first run and say so in the entry text.
- **QMBL's own clock.** Its measurement stops after 4 GPU-hours. By our estimate (log `2026-12-24-Q-04-measurement-time-Claude.md`) the older entries with a flow layer need far more: 56 to 450 hours for PRs 56, 63, 96, 114, 158, 336 (113 and 114 electrons), 23 to 180 for PRs 94, 97, 152, and 8 to 84 for PRs 98, 116, 151. They may never be measured as they stand. The three-round form has no such layer and needs under half an hour at 58 electrons; scaled up, 113 and 114 electrons need roughly 0.5 to 5 hours (guess). So a new entry in jobs 3, 4, 5, 6 and 8 is worth more than its µHa. For 113 and 114 electrons name `--chunk-size 16` in the entry text (48 GB, see the next line).
- 113 and 114 electrons: the verifier's Laplacian takes about 3 GB per configuration, so run once, before the first such cell:

```bash
sed -i 's/max_hours=50, chunk=4,/max_hours=50, chunk=1,/; s/el(x\[i : i + 4\])\[0\]) for i in range(0, len(x) - 3, 4)/el(x[i : i + 1])[0]) for i in range(len(x))/' $R/code*/qmbl-heg2d-pair-motion/train/score_fast.py
```

"Expected" is a forecast by the size formula at the end of this section unless called a guess. All chances are guesses.

### Job 1. 37 and 21 electrons, all spins alike, rs 5 to 30 (7 cells, about 8 core-hours in all)

| Cell | Best now, holder | Target | Room | Expected | Chance |
|---|---|---|---|---|---|
| `square_37_P_37_0_5` | -144649.1 ± 2.9, PR 131, official runs | -144729.7 ± 37 | 81, 0.58% | -144759 ± 8 | 97% |
| `square_37_P_37_0_10` | -84897.1 ± 1.4, PR 53, official runs | -84913.9 ± 12 | 17, 0.17% | -84933 ± 5 | 97% |
| `square_37_P_37_0_20` | -46322.9 ± 0.6, PR 47, own full-length runs whose first pair disagrees | -46344.9 ± 5.1 | 22, 0.35% | -46351 ± 4 | 97% |
| `square_37_P_37_0_30` | -31960.3 ± 1.3, PR 40, own sampling | -31978.1 ± 3.3 | 18, 0.38% | -31981 ± 3 | 95% |
| `square_21_P_21_0_5` | -146377.1 ± 3.1, PR 252, own sampling | -146433 ± 130 | 56, 0.40% | -146440 ± 40 (guess) | 85% |
| `square_21_P_21_0_10` | -85413.6 ± 4.4, PR 249, own sampling | -85423 ± 32 | 10, 0.10% | -85440 ± 15 | 90% |
| `square_21_P_21_0_30` | -32047.4 ± 0.5, PR 38, official runs | -32061.6 ± 4.7 | 14, 0.29% | -32061 ± 4 (guess) | 90% |

Target rule: fixed-node level from the size formula.

- **Method:** three rounds of backflow, one determinant, Newton steps. The pair sums drop out with spins alike, and there are no shared many-cell numbers for this spin state.
- **Evidence:** the same form lowered 57 electrons by 55, 37, 45 and 37 at rs 5, 10, 20, 30, 69 electrons by 89, 43, 41 and 15, and 21 electrons at rs 20 by 17 (official runs of the new states). 57 and 69 electrons came out 0.5 to 27 below the same kind of target. 69 electrons with the numbers of 57 at the same density were within about 5 of their minimum before the Newton steps.
- **Start:** branch `claude/project-thread-bxribi`, 72e57128, `qmbl-heg2d-pair-motion/train/cell.py`.

```bash
for rs in 5 10 20 30; do cell code 37 37 $rs $S/heg2d-polarized-large/57_$rs/train.npz $W/37p_$rs $Q/square_37_P_37_0_$rs.json --iters 50; done
for rs in 5 10; do cell code 21 21 $rs $S/heg2d-polarized-large/57_$rs/train.npz $W/21p_$rs $Q/square_21_P_21_0_$rs.json --iters 50; done
cell code 21 21 30 $S/heg2d-pair-motion/21p_20.npz $W/21p_30 $Q/square_21_P_21_0_30.json --iters 50
```

- **Cost for each cell:** 37 electrons 1.5 core-hours (training 0.4, own sampling and trap tests 0.2, first official run 0.35, second 0.55), scaled from the logs at 57 electrons (training 151 + 602 s, runs 634 and 1,351 s on 4 cores). 21 electrons 0.7 core-hours (guide: 10 minutes for everything).
- **Claims:** X-iterated-backflow-polarized (thread "Plan new physics for new records") names these cells, not started at 18:59 UTC and late in its list. Muse opened X-refit-37p20-ext49-muse tonight for rs 20 with the older one-round form.
- **Failure looks like:** after the 15 ordinary steps (`sr.log`) the energy is still above the entry; at 57 electrons it was already at its final value there. At rs 5 and 10 use `code` only, the other trainer stops at a singular matrix.

### Job 2. 26 electrons, both spins, rs 5 (2 core-hours)

`square_26_P_13_13_5`. Best now -149677.7 ± 8.4, PR 130, official runs. Target -150037.8 ± 81 (size formula through a projection with better zeros), room 360, 0.73%. Expected -150030 ± 40, chance 97%.

- **Method:** three rounds plus both pair sums plus Newton steps. The own-energy factor would add a few µHa more, but it isn't built together with the pair sums. A state from random-phase theory for the dense 2D gas (folder `research/gas-pair-amplitude-2d` on `claude/project-thread-lvyxf2`) was not pushed at 19:39 UTC and is untested; it is an option for this cell only if a test exists by then.
- **Evidence:** the same state lowered 26 electrons at rs 10 to 30 to the present best and 26 electrons at rs 1 by 1,800 against our one-round state. The size formula through 42 and 58 electrons at rs 5 (another extension of the three rounds, -150803.4 and -149878.1) gives -150024 ± 19, and at rs 10 the pair sums are 19 lower than that extension (42 electrons).
- **Start:** branch and code as in job 1. Try two starts and keep the lower one.

```bash
I=$Q/square_26_P_13_13_5.json
cell code 26 13 5 $S/heg2d-dense/pair-motion/26_1.npz $W/26_5a $I --iters 20 --until train                          # same size, from rs 1
(export RS1=5; cell code 26 13 5 $S/heg2d-polarized-large/scripts/58b5.npz $W/26_5b $I --lifts 102 --iters 20 --until train)  # same density, 58 electrons, no pair sums yet
tail -n 3 $W/26_5?/train.log; B=$W/26_5a          # or 26_5b
rm $B/train.done $B/export.done; cell code 26 13 5 none $B $I --iters 80
```

- **Cost:** training 0.6 (both starts), the two official runs and own sampling about 1.4 core-hours (guide: a whole 26-electron cell takes 25 minutes on 4 cores).
- **Claim:** X-pair-motion-second-order (thread "Plan new physics for new records"), not started at 18:59 UTC.
- **Failure looks like:** flat above -149,900 after 40 Newton steps (guess). Then try `$S/heg2d-pair-motion/26_10.npz`, but that goes to a higher density: allow 60 to 100 steps.

### Job 3. All spins alike at rs 40 as liquids: 57, 69, 37, 21 electrons, then 69 at rs 75 (11 core-hours)

| Cell | Best now, holder | Target | Room | Expected (guess) | Chance |
|---|---|---|---|---|---|
| `square_57_P_57_0_40` | -24425.5 ± 0.3, PR 115, official runs | -24439.7 ± 2.5 | 14, 0.37% | -24447 ± 5 | 95% |
| `square_69_P_69_0_40` | -24432.5 ± 0.2, PR 151, own sampling | -24451.5 ± 2.5 | 19, 0.50% | -24454 ± 4 | 95% |
| `square_37_P_37_0_40` | -24453.0 ± 0.3, PR 17, official runs | -24467.7 ± 2.5 | 15, 0.39% | -24471 ± 5 | 95% |
| `square_21_P_21_0_40` | -24498.2 ± 0.4, PR 39, official runs (its text says -24499.3 ± 0.6) | -24520.0 ± 3.1 | 22, 0.57% | -24513 ± 8 | 85% |
| `square_69_P_69_0_75` | -13459.3 ± 0.2, PR 181, official runs | -13474.9 | 16, 0.68% | -13478 ± 6 | 85% |

Target rules: fixed-node level at rs 40, size formula through the best sister cell at rs 75.

- **Why liquids:** 57 and 69 electrons at rs 40 were given to the crystal work. Our estimate for the crystals (lattice sum, vibrations of the finite cell, published higher terms; it gives -13491.8 for 69 electrons at rs 75, trained -13491.55 ± 0.06) is -24423 and -24439, so the liquid should win by about 24 and 15. At 113 electrons it is a tie. At rs 75 the crystal wins, but its official run is blocked (section 4); the liquid there is only a stopgap worth 19.
- **Evidence:** at rs 30 the form gained 37 and 15 at these sizes. Going from rs 20 to 30 at 57 electrons beat the open entry by 36 before any training (project memory).
- **Start:** as in job 1.

```bash
cell code 57 57 40 $S/heg2d-polarized-large/57_30/train.npz $W/57p_40 $Q/square_57_P_57_0_40.json --iters 50 --seeds 101
cell code 69 69 40 $S/heg2d-polarized-large/69_30/train.npz $W/69p_40 $Q/square_69_P_69_0_40.json --iters 50 --seeds 101
cell code 37 37 40 $W/37p_30/train.npz $W/37p_40 $Q/square_37_P_37_0_40.json --iters 50      # source: job 1
cell code 21 21 40 $W/21p_30/train.npz $W/21p_40 $Q/square_21_P_21_0_40.json --iters 50      # source: job 1
cell code 69 69 75 $W/69p_40/train.npz $W/69p_75 $Q/square_69_P_69_0_75.json --iters 50 --seeds 101
```

- **Cost with the first official run only:** 57 electrons 2.1 core-hours (training 1.0, tests and own sampling 0.4, official run 0.7), 69 electrons 3.0 (1.4, 0.6, 1.0) from the logs in `$S/heg2d-polarized-large/`. 37 and 21 electrons with both runs 1.5 and 0.7, 69 electrons at rs 75 3.5. Second official runs at 57 and 69 electrons: about 1.5 and 2.5 more. If R-hat asks for more samples, add up to 1.
- **Claim:** X-floating-crystal-2d wants crystals at 57, 69 and 113 electrons, rs 40 and 75; it was training 57 electrons at rs 75. Look into its log before you start.
- **Failure looks like:** log psi of the chains drifts and R-hat stays above 1.05 even at 524,288 samples: the liquid begins to freeze. Stop there and note it for the crystal work.

### Job 4. 113 electrons, all spins alike, rs 30, then rs 40 (18 core-hours)

- `square_113_P_113_0_30`: best now -31852.0 ± 0.5, PR 155 of another team (yiannosste, two verifier scores on a GPU as they state); listed value -31821.5 ± 3.0. Target -31926.2 ± 3.2 (fixed-node level), room 74, 1.57% (105, 2.21% from the listed value). Expected -31937 ± 3, chance 95%.
- `square_113_P_113_0_40`: best now -24414.2 ± 0.8, PR 336, own sampling. Target -24435.0 ± 2.4 (fixed-node level), room 21, 0.54%. Expected -24438 ± 5 (guess), chance 90%.
- **Method and evidence:** as in job 1; the step from 57 to 69 electrons at the same density needed no more than 50 steps and gained 15 to 89. An ordinary refit is forecast at -31909 ± 6 for rs 30, so even if the older form is entered first (open claim X-refit-113p30-capped-muse), this one should be about 28 lower.
- **Start:** as in job 1, after the memory fix above.

```bash
cell code 113 113 30 $S/heg2d-polarized-large/69_30/train.npz $W/113p_30 $Q/square_113_P_113_0_30.json --iters 30 --seeds 101 --own 0
cell code 113 113 40 $W/113p_30/train.npz $W/113p_40 $Q/square_113_P_113_0_40.json --iters 30 --seeds 101 --own 0
```

- **Cost for each cell:** about 9 core-hours (training 4, tests 0.5, first official run 4 to 5), scaled from 69 electrons with the third power of the size (guess, nobody has run 113). Leave out the second one, about 15 core-hours.
- **Failure looks like:** memory above 15 GB in the first gates of the official run (fix not applied), or no gain over the entry after the 15 ordinary steps.

### Job 5. 114 electrons, both spins, rs 20, 30, 50, 10 (about 38 core-hours, each cell stands alone)

| Cell | Best now, holder | Target | Room | Without training | Expected | Chance |
|---|---|---|---|---|---|---|
| `square_114_P_57_57_20` | -46247.3 ± 4.7, PR 94, own sampling | -46339.8 ± 4.8 | 92, 0.53% | -46357.4 ± 0.9 | -46367 ± 4 | 95% |
| `square_114_P_57_57_30` | -31893.6 ± 0.4, PR 141, own sampling | -31947.1 ± 3.3 | 54, 0.43% | -31953.3 ± 0.7 | -31962 ± 2 | 95% |
| `square_114_P_57_57_50` | -19772.4 ± 0.2, PR 158, own sampling | -19806.0 | 34, 0.42% | not measured | -19812 ± 2 | 95% |
| `square_114_P_57_57_10` | -85357.9 ± 2.7, PR 56, own sampling | -85531.4 ± 23 | 173, 0.57% | not measured | -85545 ± 15 | 95% |

Target rules: fixed-node level, at rs 50 the size formula.

- **Method:** three rounds, pair motion, all lifts by one rule of 12 numbers (`--law 1`; the list used in small cells holds only 17% of their weight here), Newton steps. The numbers trained on several sizes at once give a start that is already below the target at rs 20. The value without training at rs 30 is the 42-electron state carried over.
- **Evidence:** 74 electrons at rs 20, 30 and 50 came out 90, 64 and 61 below the older entries, 58 electrons at rs 30 by 131. 74 electrons at rs 10 stood at -85611 after 20 of 60 steps, 181 below its entry. 114 electrons at rs 1 were trained with this program (-0.209650(20) Ha against -0.208610(22)).
- **Start:** branch `claude/project-thread-g5l0gb`, 5f95ad60, same program, after the memory fix.

```bash
L=$S/heg2d-pair-motion-large
cell code5 114 57 20 $L/74_20.npz $W/114_20 $Q/square_114_P_57_57_20.json --law 1 --sr 10 --iters 30 --seeds 101
cell code5 114 57 30 $L/90_30.npz $W/114_30 $Q/square_114_P_57_57_30.json --law 1 --sr 10 --iters 30 --seeds 101
cell code5 114 57 50 $L/74_50.npz $W/114_50 $Q/square_114_P_57_57_50.json --law 1 --sr 10 --iters 30 --seeds 101
# rs 10: from $L/74_10.npz if it is there by then (in training on 24 December), else from the shared numbers:
git clone --depth 1 -b claude/project-thread-tsmlst $F $R/joint      # 71872df1
(cd $R/joint/research/joint-pair-motion && mkdir -p out && FROM=out $VERIFIER_PYTHON energy.py data/joint90.npz energies.json 4096 114@10)
D=$W/114_10; mkdir -p $D; cp $R/joint/research/joint-pair-motion/out/114@10.npz $D/start.npz; cp $D/start.npz $D/sr.npz
for s in carry sr; do echo by hand > $D/$s.done; touch $D/$s.log; done
cell code5 114 57 10 none $D $Q/square_114_P_57_57_10.json --law 1 --iters 30 --seeds 101
```

`code` has the same options, its fixes and `--own 0`, but nobody has tried it with both spins yet. The second way also works at rs 20 (`$S/heg-joint/pair-motion-starts90/114@20.npz` exists), at 30, and at 50, where the shared numbers were 4 above trained states at 42 and 58 electrons.

- **Cost for each cell:** about 9 core-hours (training 3 at 45 s per step on 4 free cores as the guide says, tests 0.5, first official run 4.5 to 5.6 as measured at rs 1), rs 50 up to 11 for more samples. After the official run `code5` samples once more with our own sampler, about 3 core-hours; stop it there if time is short. Leave out the second official run, about 15 core-hours.
- **Claim:** X-pair-motion-114 (thread "Plan new physics for new records"), not started at 18:59 UTC and last in its list. X-extended-backflow-sizes names 114 electrons at rs 5, 10 and 20 with another extension.
- **Failure looks like:** the first energies of `sr.log` lie above the older entry (then use the shared numbers), or the energy rises during training. For that see the traps above.

### Job 6. rs 5 with both spins, upwards in size: 42, then 114 electrons (14 core-hours, after job 2)

- `square_42_P_21_21_5`: best now -150710.6 ± 3.5, PR 142, official runs. A finished lower state, -150803.4 ± 2.8, waits for M's yes. Target -150880 (size formula), room 170, 0.34% (77, 0.15% from the finished state). Expected -150840 ± 30 (guess), chance 80% to beat the finished state.
- `square_114_P_57_57_5`: best now -149453.6 ± 9.7, PR 97, own sampling. Target -149825 ± 43 (size formula through a projection with better zeros), room 371, 0.75%. Expected -149870 ± 30, chance 90%. In percent this is the largest room of all cells with both spins at rs 5 and above.
- **Method:** as in job 5. No state with the pair sums exists at rs 5 yet, so job 2 makes the first one and it is carried up at the same density.
- **Evidence:** at 42 electrons, rs 10 the pair sums lowered the three-round state by 56, the other extension by 37; that extension gained 93 at 42 and 94 at 58 electrons at rs 5. States of the three rounds carried from 58 to 42 and 74 electrons at rs 5 needed only 25 to 30 more.
- **Start:** `code`, sources from the jobs before.

```bash
cell code 42 21 5 $W/26_5a/train.npz $W/42_5 $Q/square_42_P_21_21_5.json --iters 80      # or 26_5b, whichever job 2 kept
cell code 114 57 5 $W/42_5/train.npz $W/114_5 $Q/square_114_P_57_57_5.json --law 1 --iters 40 --seeds 101 --own 0
```

- **Cost:** 4 core-hours (guide: 42 electrons about an hour in all) and 10 (40 steps, first official run).
- **Failure looks like:** a negative scale in `carry.log` from 42 to 114 electrons, see the traps. The shared numbers are poor at rs 5 (several hundred too high); a version trained from rs 4.5 to 55 was running on 24 December and would be a better start if it appears in `$S/heg-joint/`.

### Job 7. 26 electrons, both spins, rs 50 (3 core-hours)

`square_26_P_13_13_50`. Best now -19824.8 ± 0.3, PR 15, official runs. No target. Expected -19838 ± 1, 13 lower or 0.16%, chance 95%.

- **Method and evidence:** three rounds, pair sums, Newton steps, which matter most at low density because they put the total spin right. 42, 58 and 74 electrons at rs 50 came out at -19826.8, -19819.4 and -19817.2; the size formula through them gives this forecast. A state with the own-energy factor reached -19819.0 ± 0.8 and did not beat the entry.
- **Start:** `cell code5 26 13 50 $S/heg2d-pair-motion/26_30.npz $W/26_50 $Q/square_26_P_13_13_50.json --iters 80`
- **Cost:** training 0.5, both official runs and own sampling 1.5 to 2.5, depending on the samples R-hat asks for.
- **Failure looks like:** `S2` in `train.log` stays above 5 (58 electrons at rs 50 still had 4 to 5 and were good enough).

### Job 8. 113 electrons, all spins alike, rs 10, 5, 20 (27 core-hours; only if left over)

| Cell | Best now, holder | Target | Room | Expected | Chance |
|---|---|---|---|---|---|
| `square_113_P_113_0_10` | -84579.3 ± 1.8, PR 63, own sampling | -84607.3 ± 8.7 | 28, 0.29% | -84622 ± 4 | 95% |
| `square_113_P_113_0_5` | -143693.9 ± 5.8, PR 96, own sampling | -143743 ± 16 | 49, 0.35% | -143751 ± 7 | 95% |
| `square_113_P_113_0_20` | -46225.4 ± 0.8, PR 114, own sampling | -46245.8 ± 4.6 | 20, 0.33% | -46254 ± 4 | 95% |

The thread "Improve large spin-polarized 2D gas records" does them in this order after its last runs at 57 and 69 electrons, and wants to finish or save by 05:00 UTC (its script: `$S/heg2d-polarized-large/scripts/queue.sh`). Method, evidence, cost and traps as in jobs 1 and 4. Look for `$S/heg2d-polarized-large/113_*` first.

`for rs in 10 5 20; do cell code 113 113 $rs $S/heg2d-polarized-large/69_$rs/train.npz $W/113p_$rs $Q/square_113_P_113_0_$rs.json --iters 30 --seeds 101 --own 0; done`

### Job 9. 58 electrons, both spins, rs 10, 20 and 5 with the pair sums (13 core-hours)

| Cell | Live entry | Finished, waits for M | Target | Room (live / finished) | Expected | Chance to beat the finished one |
|---|---|---|---|---|---|---|
| `square_58_P_29_29_10` | -85519.5 ± 1.1, PR 76 | -85552.0 ± 0.9 | -85553.4 ± 21 | 34, 0.11% / 1 | -85582 ± 4 | 95% |
| `square_58_P_29_29_20` | -46359.8 ± 0.5, PR 75 | -46371.3 ± 0.4 | none | | -46389 ± 3 | 95% |
| `square_58_P_29_29_5` | -149783.6 ± 3.2, PR 135 | -149878.1 ± 2.4 | -149854.5 ± 6 | 71, 0.14% / passed | -149915 ± 30 (guess) | 75% |

- **Evidence:** the start from the shared numbers gives -85573.7 ± 2.6 at rs 10 with no training, 22 below the finished state.
- **Start:** `code5` for rs 10 and 20, `code` for rs 5.

```bash
D=$W/58_10; mkdir -p $D; cp $S/heg-joint/pair-motion-starts90/58@10.npz $D/start.npz; cp $D/start.npz $D/sr.npz; for s in carry sr; do echo by hand > $D/$s.done; touch $D/$s.log; done
cell code5 58 29 10 none $D $Q/square_58_P_29_29_10.json --law 1 --iters 50 --seeds 101
cell code5 58 29 20 $S/heg2d-pair-motion-large/74_20.npz $W/58_20 $Q/square_58_P_29_29_20.json --law 1 --iters 50 --seeds 101
cell code 58 29 5 $W/42_5/train.npz $W/58_5 $Q/square_58_P_29_29_5.json --law 1 --iters 50 --seeds 101    # after job 6
```

- **Cost for each cell:** 4 to 5 core-hours (training 1.2, official run 1.8, tests and own sampling 1; from the logs at rs 30 and 50).
- **Trap:** three updates of these pull requests wait for M already, and their owner asks to leave the pull requests alone until then. Hand the lower state to the publishing folder, don't open a second entry.

### Job 10. 74 electrons, both spins, rs 5 (7 core-hours; only if left over)

`square_74_P_37_37_5`. Best now -150111.6 ± 2.5, PR 92, official runs. Target -150142.5 ± 80 (size formula through a projection with better zeros), room 31, 0.06%. Expected -150203 ± 13, chance 90%: the size formula through 42 and 58 electrons, both already below their entries by 93 and 94 with the other extension.

- **Start:** `cell code 74 37 5 $W/42_5/train.npz $W/74_5 $Q/square_74_P_37_37_5.json --law 1 --iters 50 --seeds 101`, after job 6. Or from `$S/heg2d-pair-motion-large/74_10.npz` once it exists: same size, but towards a higher density.
- **Cost:** 7 core-hours with one official run (logs at 74 electrons, rs 30, on shared cores: training 1,246 + 3,402 s, run 1,110 s).
- **Claims:** X-pair-terms-larger-cells has it next after rs 10; X-extended-backflow-sizes runs the other extension on it. Look into both logs first.

### The size formula behind the forecasts

E(N) = E(infinite) + smooth random-phase shift (no fitted number) + λ x (kinetic energy of the free electrons in the cell minus the infinite value). Fitted to our finished states:

| rs, spins | E(infinite) | λ | Cells in the fit | Largest miss |
|---|---|---|---|---|
| 5 both | -149808.4 | 0.82 | 42, 58 (other extension) | two cells, no test |
| 10 both | -85510 ± 7 | 0.52 | 26, 42, 58, 74 | 12 to 46 (74 untrained) |
| 20 both | -46352.0 | 0.35 ± 0.06 | 26, 42, 74 | 4 |
| 30 both | -31952.5 | 0.22 ± 0.05 | 26, 42, 58, 74, 90 | 1.4 |
| 50 both | -19808.5 | 0.21 ± 0.08 | 42, 58, 74 | 0.1 |
| 5 alike | -143710.1 | 1.40 | 57, 69 | two cells, no test |
| 10 alike | -84596.4 | 1.46 | 57, 69 | two cells, no test |
| 20 alike | -46241.7 | 1.50 ± 0.08 | 21, 57, 69 | 4 |
| 30 alike | -31928.3 | 1.0 to 1.24 | 57, 69 | two cells, no test |

So forecasts for 21 electrons at rs 5 and 10 are weak: they multiply the uncertainty of λ by 1,250 and 310 µHa.

## 3. The rest

| Cell | Best now | Target | Room | Method | Remark |
|---|---|---|---|---|---|
| `square_18_P_9_9_0.1` | 40.13027 ± 0.00035 Ha, PR 296 | none | | pair sums, done | level with another team's PR 211, 40.1311 ± 0.0007 Ha |
| `square_18_P_9_9_0.5` | 0.492644 ± 0.000054 Ha, PR 297 | none | | done | PR 212 of another team is 0.0006 Ha higher |
| `square_18_P_9_9_1` | -258678 ± 23, PR 298 | -258766 ± 380 | 88, 0.08% | done | |
| `square_18_P_9_9_2` | -272168 ± 10, PR 299 | -273820 ± 950 | 1652, 1.98% | random-phase state, once tested | target doubtful, see section 5 |
| `square_26_P_13_13_0.1` | 45.81021 ± 0.00037 Ha, PR 300 | 45.80933 ± 0.0002 Ha | 887, 0.52% | done | room is 2 standard errors; needs a sharper state, not samples |
| `square_26_P_13_13_0.5` | 0.731586 ± 0.000056 Ha, PR 301 | none | | done | |
| `square_26_P_13_13_1` | -198484 ± 30, PR 302 | none | | done | |
| `square_26_P_13_13_10` | -85737.8 ± 1.2, PR 303 | none | | done | projection with its zeros gives -85743 ± 2, so at most about 10 left |
| `square_26_P_13_13_20` | -46454.9 ± 0.5, PR 304 | none | | done | |
| `square_26_P_13_13_30` | -32015.0 ± 0.3, PR 305 | none | | done | |
| `square_42_P_21_21_0.1` | 42.16390 ± 0.00023 Ha, PR 306 | none | | done | |
| `square_42_P_21_21_0.5` | 0.588859 ± 0.000034 Ha, PR 307 | none | | done | |
| `square_42_P_21_21_1` | -231650 ± 16, PR 308 | none | | done | |
| `square_42_P_21_21_10` | -85782.6 ± 0.9, PR 346 | none | | done | the update written for PR 93 (-85763.6) is higher, so it isn't needed |
| `square_42_P_21_21_20` | -46432.5 ± 0.4, PR 347 | none | | done | |
| `square_42_P_21_21_30` | -31993.7 ± 0.2, PR 309 | none | | done | |
| `square_42_P_21_21_50` | -19826.8 ± 0.1, PR 348 | none | | done | crystal with both spins planned by "Plan new physics for new records" |
| `square_58_P_29_29_1` | -205621 ± 22, PR 134 | -205721 ± 370 | 100, 0.09% | done | |
| `square_58_P_29_29_30` | -31973.7 ± 0.2, PR 310 | none | | done | |
| `square_58_P_29_29_50` | -19819.4 ± 0.1, PR 311 | none | | done | total spin still 4 to 5, worth 1 to 3 at most (guess) |
| `square_74_P_37_37_30` | -31971.2 ± 0.2, PR 349 | none | | done | |
| `square_21_P_21_0_20` | -46507.7 ± 0.3, PR 345 | none | | done | |
| `square_21_P_21_0_75` | -13496.8 ± 0.2, PR 16 | -13499.8 | 3, 0.13% | three rounds | from the rs 40 state of job 3, 1 core-hour, 3 to 4 lower (guess); no stable lattice fits this cell |
| `square_37_P_37_0_75` | -13480.2 ± 0.2, PR 22 | -13481.2 | 1, 0.04% | three rounds | free again: Muse's refit with the older form ended 3 higher tonight. From the rs 40 state of job 3, 2 core-hours, 2 to 4 lower (guess) |
| `triangular_16_P_16_0_30` | -31990.69, listed (Fermi Sets) | none; projection -31996.36 | 6 | none | open shell, needs several determinants; our one try ended at -31879 ± 9 |
| `triangular_91_P_91_0_30` | -31942.90 ± 0.12, listed (TorFormer) | none | | three rounds | forecast -31943.9 ± 2.5, a coin flip |
| `triangular_91_P_91_0_40` | -24442.02 ± 0.08, listed (TorFormer) | none | | three rounds or crystal | both estimates near -24444, a coin flip |
| `triangular_169_P_169_0_30` | -31920.77 ± 0.03, listed (self-attention) | -31930.7 | 10, 0.21% | three rounds | forecast -31933 ± 3, 40 to 60 core-hours. The program above is for square cells only; `qmbl-gas-rounds` on `claude/project-thread-g5l0gb` takes every cell shape but is untested on 2D liquids and has no 2D start file yet |

## 4. Taken

Finished or running, 19:42 UTC on 24 December:

- `square_57_P_57_0_{5,10,20,30}`: "Improve large spin-polarized 2D gas records", claim X-polarized-large-2d. Official runs: -143723.2 ± 2.1, -84636.0 ± 0.9, -46268.3 ± 0.4 (both runs, entry branch pushed), -31946.6 ± 0.2. Second runs of the other three under way, then entries. Weights in `/mnt/project-files/heg2d-polarized-large/57_*/`.
- `square_69_P_69_0_{5,10,20,30}`: same thread. -144391.3 ± 1.4, -84802.7 ± 0.6, -46301.1 ± 0.2, -31956.5 ± 0.2 from first official runs. Weights in `69_*/`, entries not made yet.
- `square_114_P_57_57_1`: "Improve dense 2D electron gas records", claim X-dense-2d-gas. -0.209650 ± 0.000020 Ha in the first official run, 0.0010 below PR 312, second run under way. The target -0.209289 is passed.
- `square_74_P_37_37_{20,50}` and `square_90_P_45_45_30`: "Map electron gas phases and spins", claim X-pair-terms-larger-cells. rs 50 -19817.2 ± 0.1 (official run, 61 below PR 21), rs 20 trained at -46385.5 (90 below PR 98), 90 electrons trained at -31966.5 (61 below PR 152); official runs of the last two are queued. All three pass their targets. Weights in `/mnt/project-files/heg2d-pair-motion-large/`. Muse's claim on 74 electrons at rs 20 with the older form ended without a gain.
- `square_74_P_37_37_10`: same thread and claim. In training, -85611 after 20 of 60 steps, target -85613.7 ± 24, forecast -85625 ± 10. It will replace the state at -85566.7 that waits for M (live: PR 55, -85430.0 ± 2.2).
- `square_74_P_37_37_1`: claim X-extended-backflow-74b1 (19:20 UTC), branch `claude-n09-heg2d-58-rs5-20261223`. PR 139 says -217007 ± 159, two full runs of it gave -216882 ± 27. Target -217604 ± 350, our size formula says -217840 ± 210.
- `square_57_P_57_0_75`, `square_113_P_113_0_75` and the crystal at `square_69_P_69_0_75`: "Plan new physics for new records", claim X-floating-crystal-2d. 69 electrons are trained (-13491.55 ± 0.06, own sampling, `/mnt/project-files/heg2d-pair-motion/69_75c.npz`), 57 in training, 113 next (estimate -13493 against PR 182 at -13444.0 ± 0.7; 57 has PR 177 at -13471.5 ± 0.2). Entries wait because more than half of the random starts become crystals only after the verifier's warm-up. If left over: `cell code5 113 113 75 $S/heg2d-pair-motion/69_75c.npz ... --crystal 113`, but only after a cure for the settling is in the notes.
- Finished states whose pull requests wait for M's yes: 42 electrons rs 5 (PR 142), 58 electrons rs 5, 10, 20 (PRs 135, 76, 75), 74 electrons rs 10 (PR 55). Branches `claude-heg2d-refits-20261223` (5648b5e6 and 80140522) and `claude-n09-heg2d-58-rs5-20261223` (db0dbc2a, c5e30c31, 2c52ee85).
- Shared numbers for rs 5 to 50: "Train electron gas across sizes", claim X-joint-pair-motion-wide, running; the training broke six times near rs 5.

## 5. Corrections

- `cells.csv` has 73 open 2D cells, not 68; 68 is the number with an entry of ours. 49 have a target.
- `targets.csv` is behind for 114 electrons rs 1, 74 at rs 10, 20 and 50, 90 at rs 30, 42 at rs 5, 58 at rs 5 and 10, 57 and 69 at rs 5 to 30 and 69 at rs 75 (values in section 4). Of these only 42 at rs 5, 74 at rs 10 and, by 1, 58 at rs 10 are still above their target.
- `targets.csv` and `open_entries.csv` don't know PR 155 (another team, nine cells). It holds 113 electrons at rs 30 at -31852.0 ± 0.5, 30 below the listed value. At 57 electrons, rs 20 and 30, it is above our entries; I did not see its other six cells.
- `targets.csv` gives -32058.1 as best energy for 21 electrons at rs 30. That is a state with the own-energy factor that was never entered. PR 38 stands at -32047.4 ± 0.5.
- The rule "fixed-node level" is no floor any more: finished states lie up to 27 below it. A cell close to its target is not finished for that reason.
- The target of 18 electrons at rs 2 is probably too low. It asks for 1.98% where the same state misses 0.08% at rs 1, its own error is 950, and two independent states agree within 240.
- The targets at rs 75 for 57 to 113 electrons with spins alike assume a liquid. The crystal is lower: -13491.5 against -13474.9 at 69 electrons.
- 57 and 69 electrons at rs 40 were assigned to the crystal work, but by our estimates the liquid is lower there (job 3).
- Four claims that are alive have `status: active`, not `open`: X-pair-motion-114, X-pair-motion-second-order, X-floating-crystal-2d, X-iterated-backflow-polarized. A search for `status: open` misses them, and a search for `HEG2D` misses 7 of the 13 live claims of this family, because they say "2D squares".
- `GUIDE.md` says that the second official run takes 5 times as long as the first at 57 electrons. Measured: 2 times.
- `targets.csv` has -24498.18 for 21 electrons at rs 40, `open_entries.csv` -24499.26 for the same state. The first is the mean of two full runs, the second the entry's own sampling.
- The table in `RESULTS.md` of the research index is out of date for the dense cells (still PR 86) and for most cells with 57 and more electrons; `data/our-results.csv` is right.
- `/mnt/project-files/heg2d-dense/pair-motion/114_1.npz` was saved after 6 training steps and is not the state with -0.209650 Ha.

**Not checked:** none of the commands was run as a whole (no training was allowed here). Files, options and the memory fix were checked against the code at the commits named; that the QMBL clone holds the instance files in `data/HEG2D` is taken from the guide. The costs at 37 and 113 electrons are scaled, not measured. The 3 GB, the options for 114 electrons and the length of its second run come from a message of the thread "Improve dense 2D electron gas records". Facts from project memory: the choice of start, the refit floor, the step from rs 20 to 30 before training, and the formula for the crystals' higher terms.

**Sources:** best energies from `data/our-results.csv` and `log/2026-12-23-Q-04-full-checks-Claude.md` on `research-index` (8e8733bb) and `open_entries.csv`; targets from `targets.csv`; listed values from `cells.csv`; new states from the `score*.json`, `train.log` and `sr.log` files in the shared folders and on branches `claude/project-thread-8jroxg` (eab1790f) and `claude/project-thread-6ifxwq`, and from the logs X-polarized-large-2d, X-pair-motion-second-order, X-extended-backflow-42b5, -42b10 and -58, X-joint-pair-motion-sizes of 24 December. The size formula and the crystal estimates are my own fits to these numbers.
