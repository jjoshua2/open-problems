# Work queue: frustrated Heisenberg magnets and Shastry-Sutherland

*Timed runs of `/mnt/project-files/effort-trial/`: please close this file, it would spoil the comparison.*

24 December 2026, 19:49 UTC. Written by an AI session (Claude). Same rows in `magnets.csv`.

**Units.** Energy per site for spins S = 1/2, written as S.S: QMBL's totals divided by 4N. Errors in brackets count in the last digits. "Room" is the best energy minus the target, in percent of the energy and of the correlation energy ("corr.": target minus the energy of the best classical spin pattern, which is -0.25 for kagome, pyrochlore and shuriken, -0.375 for the periodic triangular lattice, -0.125 per bond with open edges, -0.2475 for Shastry-Sutherland at J/Jd = 0.7). Core-hours are for our 4-core machine. Estimates and guesses are mine unless a source is named.

## Where the family stands

Our best state is a *pair state* (each configuration gets one N/2 x N/2 determinant of a table f(up site, down site)) times a *factor of its own local energy*; with the squared Hamiltonian in it ("second order", six numbers tuned on samples in minutes) the factor removed 73, 77, 83 and 87 percent of the pair state's error on the four cells with a published reference. It beats the listed values on every pyrochlore cell from 64 to 256 sites, on shuriken 96 and 216, and on Shastry-Sutherland 16x16 at J/Jd = 0.7. It doesn't win on kagome up to 768 sites, where our kind of state ends about 0.001 above the listed values, nor on the periodic triangular lattice and open squares, where the listed states miss 0.2 percent or less. The largest room left is on the open triangular clusters, 1 to 3 percent, with no entry and no claim. The brake is the official verifier: its first run costs about 4 core-hours at 108 sites and grows like N^2.55.

The four references: triangular J2 = 1/8 at 100, 196 and 400 sites (published extrapolations, arXiv 1601.06018) and pyrochlore 128 (arXiv 2311.11561).

## Overview of the ranked jobs

| Rank | Cell | Best now | Target | Room | Expected | Chance of a record (guess) | Core-hours |
|---|---|---|---|---|---|---|---|
| 1 | triangular_144_O | -0.515065 | -0.5255 | 0.0104 = 2.0%, 5.5% of corr. | -0.521 | 85% | 9 |
| 1 | triangular_196_O | -0.513781 | -0.5285 | 0.0147 = 2.9%, 7.8% of corr. | -0.524 | 90% | 20 |
| 1 | triangular_256_O | -0.516680 | -0.5310 | 0.0143 = 2.8%, 7.7% of corr. | -0.526 | 90% | 38 |
| 1 | triangular_100_O | -0.514767 | -0.5200 | 0.0052 = 1.0%, 2.7% of corr. | -0.5156 | 60% | 4 |
| 2 | square_144_P_J0.7_Jd1 | -0.383594 | -0.3872 | 0.0036 = 0.9%, 2.6% of corr. | -0.3862 | 95% | 10 |
| 3 | pyrochlore-2x2x4_64_P | -0.496527 | -0.4998 | 0.0033 = 0.7%, 1.3% of corr. | -0.498 | 90% | 2, with the sum 8 |
| 4 | pyrochlore-3x3x3_108_P | -0.490985 | -0.4925 | 0.0015 = 0.3%, 0.6% of corr. | -0.4916 | 70% | 30 |
| 5 | triangular_256_O | -0.516680 | -0.5310 | 0.0143 = 2.8%, 7.7% of corr. | -0.529 | 70% | 80 |
| 6 | shuriken_384_P | -0.437129 | -0.4401 | 0.0030 = 0.7%, 1.6% of corr. | -0.43939 | 70% | 12 (second run with repaired warm-up); first run 80 or more |
| 7 | pyrochlore-3x3x3_432_P | -0.488510 | -0.4923 | 0.0038 = 0.8%, 1.6% of corr. | -0.48905 | 60% | 12 (second run); first run about 140 |
| 8 | triangular_144_P | -0.551477 | -0.5526 | 0.0011 = 0.2%, 0.6% of corr. | -0.5512 | 30% | 20 |

For jobs 3 and 4 "record" means lower than our own entry, which already beats the listed value. Job 5 is listed at 256 sites but serves all four open clusters. A good first session does job 1 at 144 sites and job 2: together about 19 core-hours, five hours on four cores.

## Once per session

```sh
git clone https://github.com/quantum-many-body-leaderboard/verifier /home/user/verifier
git -C /home/user/verifier checkout 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be          # v1.14.3, the version behind our entries
pip install -r /home/user/verifier/requirements.txt scipy
cd /home/user/open-problems                                                  # clone of the fork jjoshua2/open-problems
git fetch origin claude/project-thread-tnoj1t claude/project-thread-2b4jyv claude/project-thread-04tkha
git worktree add -b magnets-queue /home/user/magnets 7f2a8959f8172c2c52644e6657763c08ff315679          # jobs 1, 2, 5
git worktree add /home/user/pair2  60ea2a5484b5bca83538671f8f8b84acee0207a2          # jobs 3, 6, 7 and the faster scoring library
git worktree add /home/user/phases 9fbe79047c6b465b64b63aa0577433bae18f9a8e          # sums of copies: jobs 3 and 4
sh /home/user/magnets/research/weak-magnets/build.sh
sh /home/user/pair2/research/lattice-energy-factor/build.sh; sh /home/user/pair2/research/lattice-energy-factor/second/build.sh
sh /home/user/phases/research/spin-phase-map/sum2/build.sh
cp /home/user/pair2/research/lattice-energy-factor/second/libfast.so /home/user/magnets/research/weak-magnets/entry/
```

- `magnets` is the branch `claude/project-thread-tnoj1t`, `pair2` is `claude/project-thread-2b4jyv`, `phases` is `claude/project-thread-04tkha`, each at its newest commit of 24 December.
- The last line replaces an older scoring library. Both read the same `state.bin`; on 112 amplitudes of the 16x16 state they differ by at most 8e-11 (I tested it), and the new one needs about 0.65 of the time.
- Keep the folder name `pair2`: line 4 of `wide.py` in `phases` looks for `/home/user/pair2/research/lattice-energy-factor`.
- All commits, code and start files named here exist (checked with `git ls-tree` and by loading the states). I built the libraries on this machine; nothing was run in a fresh container.

**The official check**, the same for every job. `I` is the instance file, `S` the folder with `state.npz`, `state.bin` and `configs.npz`, and the commands run in the folder that holds `state.py` and `libfast.so`:

```sh
python /home/user/verifier/op_verify.py logpsi-check --instance-file $I --state jax:state.py:build --params $S/state.npz --configs $S/configs.npz
python /home/user/verifier/op_verify.py score --instance-file $I --state c:libfast.so --params $S/state.bin --seed 2 --second --max-hours 60 --out $S/score_2.json
python /home/user/verifier/op_verify.py score --instance-file $I --state c:libfast.so --params $S/state.bin --seed 1 --max-hours 60 --out $S/score_1.json
python /home/user/verifier/op_verify.py combine --instance-file $I $S/score_1.json $S/score_2.json --out $S/entry.json
```

- Run the second sampler first. It costs about a twelfth of the first one and already tells whether the state wins.
- Both runs must use the same build of the library, or the verifier won't combine them. Copy `libfast.so`, `state.bin` and each score file to `/mnt/project-files` at once.
- An entry with only one of the two runs is possible (pull request 244 did that); say so in its text.
- **Cost rule.** One pair state with second order: first run 4.0 core-hours x (N/108)^2.55, second run 0.32 core-hours x (N/108)^2.55 at three bonds per site, about a third less at two bonds. Measured: pyrochlore 96 (1.50 h and 0.10 h on 2 cores), pyrochlore 108 (2.02 h, 0.16 h), shuriken 96 (0.97 h, 0.08 h), shuriken 216 (7.89 h, 0.57 h), from the logs of pull requests 245, 325, 246 and 343; "2 cores" is from the log X-pyrochlore-shuriken on `research-index`. A sum of eight copies costs about five times as much: 8.17 h and 0.81 h on 4 cores at 128 sites (pull request 344).

**Traps for every job**

- Short samples read low, because rare configurations near zeros of the state pull the energy up: -0.5110(3) became -0.510427(37) on the triangular 14x14 cell at J2 = 1/8 (README of `weak-magnets`).
- The verifier warns about heavy tails (index below 2) on nearly all our second-order states. They still qualify, but the error bars are less certain.
- The verifier runs only 16 of its 4,096 warm-up sweeps on lattices (its issue 2). Above 300 sites our chains may not have settled then. If this is repaired, runs will cost about 15 times more (my estimate), so check the version first.
- Before you start, put a claim into `claims/` on the fork's branch `research-index` (its README says how).

## Job 1: open triangular clusters, 144, 196, 256 and 100 sites

**Cells:** `Heisenberg/triangular_144_O`, `_196_O`, `_256_O`, `_100_O`. Free: no claim, no entry.

| Sites | Best now | Holder | Target | Needed share of the error | Expected |
|---|---|---|---|---|---|
| 144 | -0.515065 | listed DMRG, not official | -0.5255(20) | 43% | -0.521(2) |
| 196 | -0.51378(10) | listed recurrent network, not official | -0.5285(20) | 23% | -0.524(2) |
| 256 | -0.51668(9) | listed recurrent network, not official | -0.5310(20) | 26% | -0.526(2) |
| 100 | -0.514767 | listed DMRG, not official | -0.5200(15) | 70% | -0.5156(20) |

**Where the targets come from (my estimate; the record book has -0.5158 at 196 sites, which is wrong, see corrections).** E = e N + b (L + M) + c with the bulk value e = -0.5517 and b, c from exact 3x4, 4x4, 3x6 and 4x5 clusters. The same fit on open squares misses the known values at 100 to 256 sites by 0.0005, and by 0.002 without the 3x4 cluster. Extrapolating the published energies to zero variance agrees within 0.002.

**Method.** The projected Dirac state (a pair state with fluxes 0 and pi through the triangles) with open edges and nothing trained, times the second-order factor. This is the code of our 20x20 entry at J2 = 1/8 with another bond list.

**Evidence.** I computed it exactly on small open clusters, with all configurations and no sampling:

| Cluster | Exact | Pair state | First order | Second order |
|---|---|---|---|---|
| 4x4 | -0.481853 | -0.47186 (2.1% off) | -0.47997 (0.39%) | -0.48105 (0.17%) |
| 3x6 | -0.480985 | -0.47121 (2.0% off) | -0.47931 (0.35%) | -0.48042 (0.12%) |
| 4x5 | -0.486865 | -0.47603 (2.2% off) | -0.48472 (0.44%) | -0.48604 (0.17%) |

On the 4x4 cluster the fork's own library gives the same local energies as the matrix (to 1e-12) once the open bonds are in. For large cells the pair state is worse: without edges it is 4.1% off (-0.52905(1), arXiv 1601.06018, against -0.5517), so I assume 3.4 to 3.7% here. "Needed share" above is the part of that error the factor must remove to reach the listed value. On sister cells it removed 73 to 87%. The listed states are poor: the network at 256 sites and the DMRG at 144 are 2 to 3% off by my targets.

**Start.** Add the two pieces of the appendix to `/home/user/magnets/research/weak-magnets`, then:

```sh
python otri.py 12 o12.npz                                       # start file, about a minute
python scan.py otri-12x12-0 o12.npz 120 0.4 0.035 o12.json      # tunes the six numbers and prints the forecast
python pack.py o12.npz o12.json o12_state.npz
python measure2.py o12_state.npz 400 1                          # own energy, half of the chains from random starts
cd entry && python make_entry.py ../o12_state.npz otri12        # writes the entry files, compares the JAX and C++ codes
```

Then the official check with `S=otri12` and `I=/home/user/verifier/instances/Heisenberg/triangular_144_O.json`.

**Cost.** Tuning and own energy 0.3 (144 sites) to 1 core-hour (256), scaled from our 400-site run (8 and 33 minutes on 4 cores, `runs/tri20_scan.log` and `runs/tri20_direct_long.log`). Verifier by the cost rule: 8, 18, 36 and 3 core-hours for 144, 196, 256 and 100 sites. QMBL's own measurement of 256 sites should take 1 to 3 GPU-hours (estimate), inside its cap of 4.

**Fails early if** `scan.py` forecasts more than -0.517 at 12x12. That takes ten minutes. Then go to job 5. Test the code first with `otri.py 4` and `scan.py otri-4x4-0 o4.npz 400 0.6 0.08 o4.json`: the pair state must give -0.47186 and the second order about -0.4810.

**Traps.** L must be even. `fit.py` ties f by translations, which an open cluster doesn't have, so don't train with it here. The true state is probably magnetically ordered and ours is not, so the removed share will drop with size. DMRG is no short cut: 400 multiplets gave -0.5112 at 100 sites and converged slowly (log of X-cylinder-dmrg on the branch `research-index`).

## Job 2: Shastry-Sutherland 12x12 at J/Jd = 0.7

**Cell:** `ShastrySutherland/square_144_P_J0.7_Jd1`. Free. Our 16x16 log names it as the next cell to try.

- **Best now:** -0.383594(18), a graph network of the user yiannosste, official. **Target:** -0.3872(5), my estimate. Room 0.0036, 0.9% of the energy, 2.6% of the correlation energy.
- **Rule for the target:** exact 6x6 energy -0.388578; our recipe misses it by 0.0010(3); the same miss added to our expected value.
- **Method:** the recipe of our 16x16 entry: train the pair function from a magnetic start, then add the second-order factor.
- **Evidence:** 16x16 went from the trained pair state's -0.38177(11) to -0.386080(36) in the verifier's second sampler, where the same user's network reaches -0.380453(21) (pull requests 244 and 154). At 6x6 the recipe gives -0.3876(3). 12x12 should lie between.
- **Expected:** -0.3862(3). Chance of a record 95% (guess).

**Start.** In `/home/user/magnets/research/weak-magnets`:

```sh
python fit.py ss-12x12-0.7 ss12a.npz init=neel seed=1 steps=250 S=4000 maxt=2400          # 576 numbers
python fit.py ss-12x12-0.7 ss12.npz start=ss12a.npz seed=2 steps=200 S=4000 rate=.03 maxt=1800
python scan.py ss-12x12-0.7 ss12.npz 120 0.5 0.045 ss12.json
python pack.py ss12.npz ss12.json ss12_state.npz
python measure2.py ss12_state.npz 400 1
python order.py ss12_state.npz 100                                                        # expect singlets on every second empty plaquette
cd entry && python make_entry.py ../ss12_state.npz ss12
```

I compared the bond list of `cells.py` for 12x12 with the verifier's: identical, 360 bonds.

- **Cost:** training 1 to 2 core-hours (16x16 took an hour on 4 cores), tuning and own energy 0.5, verifier 7.5.
- **Fails early if** the pair state sits near -0.375: that is the plain dimer state. Starts from singlets (`init=dimer`, the default, and `plaq+`) end there, so set `init=neel`. A good pair state reads about -0.382.
- **Traps:** `fit.py` saves only at the end, so keep `maxt`. Don't train with the factor in place: at 16x16 it made the energy worse. Don't copy the 16x16 table: it doesn't fall off with distance.

## Job 3: pyrochlore 64, second order, then the sum of four copies

**Cell:** `Heisenberg/pyrochlore-2x2x4_64_P`. Covered by the open claim X-pyrochlore-shuriken, whose thread has finished this cell at first order and plans nothing more there.

- **Best now:** -0.496527(37), ours, both official runs, pull request 183. Listed: -0.4924(2). **Target:** -0.4998(8), my estimate from the rule "the second-order factor removes 80% of the pair state's error" (73 to 87% on sister cells). Published DMRG extrapolation for a 64-site cluster, perhaps of another shape: -0.4972(25) (arXiv 2010.03563).
- This improves our own entry. It is third because it costs so little. A rival holds 48 sites with the same idea (pull request 143: four images of a pair state with Jastrow factor and Lanczos steps) and may take 64 next.
- **Step 1, second order.** Going from first to second order gave 0.0014 at 96 sites and 0.0017 at 108. Expected here: -0.4980(4), chance 90%.
- **Step 2, sum of symmetric copies.** The state breaks lattice symmetries. On its 16 stored configurations I found four copies that overlap, with typical amplitude ratios of 1, 0.97, 0.22 and 0.13. At 128 sites the sum of eight copies brought 0.0009 at first order. Expected: -0.4987(5), a guess. The sum's code gives the right local energy for these four copies (compared with a direct calculation, 6e-15).

```sh
cd /home/user/pair2/research/lattice-energy-factor/second
python scan.py ../data/pyro64_refit.npz 200 0.4 0.035 p64.json
# add to cells.json: "pyrochlore-2x2x4_64": {t, s, q, k, m, w from p64.json, "host": "pyro64_refit.npz"}
python sample.py pyrochlore-2x2x4_64 1000 1
python make_entry.py pyrochlore-2x2x4_64                         # S=entry/pyrochlore-2x2x4_64
# step 2
cd /home/user/phases/research/spin-phase-map/sum2                         # copies.py: see the appendix
python copies.py /home/user/pair2/research/lattice-energy-factor/data/pyro64_refit.npz 2x2x4 p64_copies.npz
python sum2.py tune p64_copies.npz 160 p64_sum.json 0.4 0.03
python sum2.py run p64_copies.npz p64_sum.json 400 1 60 p64_sum_energy.json
python make_entry.py p64_copies.npz p64_sum.json entry64         # S=entry64, library libsum.so instead of libfast.so
```

- **Cost:** step 1 about 2 core-hours (verifier 1.2), step 2 about 6 more.
- **Fails early if** the forecast of `sum2.py tune` is not below step 1 by more than two errors.
- **Trap:** the energy of the sum needs the sign rule in `sum2.py` (determinant times (-1)^(sum of the up sites)). Don't push to the branch of pull request 183; make a new entry.

## Job 4: pyrochlore 108, sum of symmetric copies

**Cell:** `Heisenberg/pyrochlore-3x3x3_108_P`. Covered by the open claim X-pyrochlore-shuriken; this step is not planned there.

- **Best now:** -0.490985(30), ours, both official runs, pull request 325. Listed: -0.4871(1). **Target:** -0.4925(5) (record book: published values extrapolated at 128, 432 and 1024 sites). Room 0.0015, 0.3%, 0.6% of the correlation energy.
- **Evidence:** the 108-site state has eight overlapping copies with ratios of 0.66 to 1.02 in size (my test on 16 stored configurations). At 128 sites the same step gave 0.0009 at first order, and the end result moved from -0.4920(3) to -0.492643(24).
- **Expected:** -0.4916(3), chance 70% of beating our own value by more than two errors (guess). This is polishing.
- **New trap, found today:** four of the eight copies carry a minus sign, the parity of the site permutation. At 128 and 256 sites all stored copies are even, so the code never needed a sign, and a plain sum would cancel here. `copies.py` keeps the four copies with a plus sign, which form a group of their own. For all eight, multiply each copy by its parity in `sum.cpp` and `state.py`.
- **Start:** as step 2 of job 3 with `data/pyro108_refit.npz` and `3x3x3`. Refitting the table for the sum (`sumfit.py`, usage text in the file) brought 0.0015 at 128 sites, but only with 6,400 samples per step; 1,600 made it worse.
- **Cost:** tuning and refit 5 to 10 core-hours, verifier about 12 for four copies and 23 for eight.

## Job 5: open triangular clusters with a magnetic parent state

**Cells:** the four of job 1. Do it after job 1, or instead if job 1 stops at its first test. Free. **Needs new code** (one to two hours of a session).

- **Method:** fermions that hop with the same fluxes in a magnetic field that turns by 120 degrees from sublattice to sublattice, filled with one fermion per site, times exp(sum of v(r) Sz Sz). One N x N determinant with complex numbers; the ratio for exchanging two spins is a 2x2 determinant of its inverse table. Then the factor, first order first.
- **Evidence:** in the bulk such a state gives -0.545321(7) against -0.52905(1) for the plain Dirac state (both arXiv 1601.06018) and -0.5517 for the true value. On the 3x6 cluster I get -0.47378 instead of -0.47121 for the parent, but the same -0.4804 after the second-order factor. So it pays only on large cells.
- **Expected:** -0.529(2) at 256 sites, chance 70% of beating job 1 by a clear margin (guess).
- **Cost (guess):** about 10 core-hours for a few parameters. The verifier takes about twice the cost rule at first order, because the determinant has twice the size but the expensive second-order term is missing: 17 core-hours at 144 sites, 70 at 256. Start with 100 and 144 sites.
- **Fails early if** on 16 sites the plain state with field 1 and a Jastrow factor doesn't give -0.4720.

## Job 6: shuriken 384

**Cell:** `Heisenberg/shuriken_384_P`. Open claim X-pyrochlore-shuriken: its thread wrote at 18:13 UTC that this cell waits for a bigger machine.

- **Best now:** listed -0.4371(1). Ours: -0.43899(3) from the verifier's second sampler, which failed the settling check because of the skipped warm-up. Forecast: -0.43939(13). **Target:** -0.4401(4) (80% rule). The record book's -0.43871 is already passed.
- **State and files:** `/home/user/pair2/research/lattice-energy-factor/second/entry/shuriken_384/`, numbers in `second/cells.json`, own energy with `python sample.py shuriken_384 200 1`.
- **What is missing:** a long own sample, and a second run with the warm-up repaired (as was done for shuriken 96, 256 sweeps), stated openly in the entry.
- **Cost:** about 12 core-hours for that; the first run would take 80 or more. Chance 70% (guess).

## Job 7: pyrochlore 432

**Cell:** `Heisenberg/pyrochlore-3x3x3_432_P`. Same claim, also waiting for a bigger machine.

- **Best now:** listed -0.48851(3). **Target:** -0.4923(11). Room 0.0038, 0.8%, 1.6% of the correlation energy.
- **State:** `second/entry/pyrochlore-3x3x3_432/`, second-order forecast -0.48905(17), never sampled directly. The sum of eight copies already gives -0.48877(18) at first order (`/home/user/phases/research/spin-phase-map/pairs/n432_12.npz` holds the copies), so sum plus second order should reach about -0.4896(4) (guess).
- **Cost:** second run about 12 core-hours for one copy, first run about 140. By an operation count the state sits at or above QMBL's cap of 4 GPU-hours, so ask before spending the time. Chance 60% (guess).

## Job 8: triangular 12x12, periodic

**Cell:** `Heisenberg/triangular_144_P`. Free. Only if job 5 works.

- **Best now:** -0.551477(10), a residual network of the user jquesnelle, official. **Target:** -0.552567 (record book, neighbouring sizes). Room 0.0011, 0.2%.
- **Evidence:** the magnetic parent with Jastrow factor is listed at -0.546236(23) for this cell. If the factor removes 75 to 85% of its error, the result is -0.5510 to -0.5516. So about 30%, at 20 core-hours.

## The rest

"Network" means a neural state trained on a GPU: nothing for these sessions.

| Cell | Best now | Target | Room | Method | Remark |
|---|---|---|---|---|---|
| kagome-8x8_192_P | -0.436252 | -0.43674 | 0.00049 (0.11%) | network | two published Lanczos steps on the Dirac state give -0.435255, and our factor ends near there |
| kagome-10x10_300_P | -0.435947 | -0.43837 | 0.00242 (0.56%) | network | Dirac state plus our factor would end near -0.4348 (estimate) |
| kagome-12x12_432_P | -0.435813 | -0.43652 | 0.00071 (0.16%) | network | Dirac state plus our factor would end near -0.4346 (estimate) |
| kagome-14x14_588_P | -0.435749 | -0.43903 | 0.00328 (0.75%) | network | Dirac state plus our factor would end near -0.4346 (estimate); probably above QMBL's 4 GPU-hours |
| kagome-16x16_768_P | -0.435210 | -0.43571 | 0.00050 (0.12%) | network | Dirac state plus our factor would end at -0.4343 to -0.4348 (estimate); probably above QMBL's 4 GPU-hours |
| kagome-20x20_1200_P | -0.428718 | -0.43568 | 0.00696 (1.62%) | none | our untrained state would beat it, but the cell is too large for QMBL's 4 GPU-hours (estimate, see corrections) |
| kagome-24x24_1728_P | -0.428725 | -0.43566 | 0.00693 (1.62%) | none | our untrained state would beat it, but the cell is too large for QMBL's 4 GPU-hours (estimate, see corrections) |
| kagome-28x28_2352_P | -0.428711 | -0.43565 | 0.00694 (1.62%) | none | our untrained state would beat it, but the cell is too large for QMBL's 4 GPU-hours (estimate, see corrections) |
| kagome-2r3x2r3-4x4_576_P | -0.428720 | -0.43575 | 0.00703 (1.64%) | none | the verifier can't build this cluster |
| pyrochlore-4x4x4_1024_P | -0.488002 | -0.49210 | 0.00410 (0.84%) | none | too large for QMBL's 4 GPU-hours (estimate) |
| triangular_108_P | -0.553150 | -0.55340 | 0.00025 (0.04%) | network | listed graph network misses about 0.05 percent |
| triangular_300_P | -0.551691 | -0.55185 | 0.00016 (0.03%) | network | listed transformer misses 0.03 percent of the energy |
| triangular_324_P | -0.551703 | -0.55200 | 0.00030 (0.05%) | network | listed transformer misses 0.05 percent of the energy |
| triangular_576_P | -0.551602 | -0.55189 | 0.00029 (0.05%) | network | listed transformer misses 0.05 percent of the energy |
| triangular_768_P | -0.551553 | -0.55180 | 0.00025 (0.04%) | network | listed transformer misses 0.04 percent of the energy |
| triangular_900_P | -0.551528 | -0.55180 | 0.00027 (0.05%) | network | listed transformer misses 0.05 percent of the energy |
| triangular_1200_P | -0.551528 | -0.55175 | 0.00022 (0.04%) | network | listed transformer misses 0.04 percent of the energy |
| triangular_1728_P | -0.551525 | -0.55170 | 0.00017 (0.03%) | network | listed transformer misses 0.03 percent of the energy |
| triangular_1764_P | -0.551429 | -0.55171 | 0.00028 (0.05%) | network | listed transformer misses 0.05 percent of the energy |
| square_900_O | -0.655241 | -0.65547 | 0.00022 (0.03%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.034 |
| square_1296_O | -0.657523 | -0.65777 | 0.00025 (0.04%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.038 |
| square_1600_O | -0.658657 | -0.65893 | 0.00027 (0.04%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.041 |
| square_1936_O | -0.659565 | -0.65988 | 0.00031 (0.05%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.047 |
| square_2116_O | -0.659941 | -0.66029 | 0.00035 (0.05%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.053 |
| square_2500_O | -0.660649 | -0.66102 | 0.00037 (0.06%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.056 |
| square_2704_O | -0.660967 | -0.66134 | 0.00037 (0.06%) | network | exact value known, no sign problem; a Jastrow state plus our factor would miss 0.05 to 0.1 percent (guess), the listed network misses 0.056 |
| square_100_P_J0.8_Jd1 | -0.449342 | -0.44947 | 0.00013 (0.03%) | network | needs a GPU, not for 4 cores |
| square_144_P_J0.8_Jd1 | -0.449078 | -0.44931 | 0.00023 (0.05%) | network | needs a GPU, not for 4 cores |
| square_196_P_J0.8_Jd1 | -0.448929 | -0.44920 | 0.00027 (0.06%) | network | needs a GPU, not for 4 cores |
| square_256_P_J0.8_Jd1 | -0.448881 | -0.44910 | 0.00022 (0.05%) | network | needs a GPU, not for 4 cores |
| square_324_P_J0.8_Jd1 | -0.448859 | -0.44910 | 0.00024 (0.05%) | network | needs a GPU, not for 4 cores |
| square_400_O_J0.8_Jd1 | -0.442928 | -0.44310 | 0.00017 (0.04%) | tensor network | needs a GPU, not for 4 cores |
| pyrochlore-2x2x3_48_P | -0.503864 | none |  | none | no target; our pair state alone reaches only -0.4945 |

**The 18 cells that the verifier can score but that have no target in the record book.** My estimates:

- Open triangular 100, 144, 256: -0.5200, -0.5255, -0.5310 (rule in job 1).
- Shastry-Sutherland at 0.7, 12x12 and 16x16: -0.3872, -0.3871 (rule in job 2).
- Pyrochlore 64, 96, 192 and shuriken 96, 216: -0.4998, -0.4986, -0.4980, -0.4408, -0.4401 (the factor removes 80% of the pair state's error, give or take 5).
- Periodic triangular 108, 768, 1200, 1728: -0.5534, -0.5518, -0.55175, -0.5517, from e(N) = -0.5517 - 1.87/N^1.5, fixed by the exact 36-site value.
- Shastry-Sutherland at 0.8, 256 and 324 sites: -0.4491 (neighbouring sizes); the open 20x20 cell: -0.4431 (the same group's method misses open squares by 0.013%; a guess).
- Pyrochlore 48: no rule found.

QMBL lists no maple-leaf cell.

Cells of the running test of effort levels are left out on purpose.

## Taken

- **Pyrochlore 192** (`pyrochlore-2x4x6_192_P`): claim X-pyrochlore-shuriken. -0.49664(3) in the second run; the first run ends about midnight UTC. Listed -0.4915(2).
- **Pyrochlore 256** (`pyrochlore-4x4x4_256_P`): same claim. -0.49039(2) in the second run; the first ends on 25 December in the morning. Listed -0.485584(3). If either run is lost: files in `second/entry/`, 19 and 28 to 39 core-hours for both runs.
- **Pyrochlore 96**: pull request 245, -0.497184(28). Its two copies are nearly equal, so a sum gains little.
- **Pyrochlore 128**: pull request 344, -0.492643(24), already a sum of eight copies.
- **Shuriken 96 and 216**: pull requests 246, -0.439982(16), and 343, -0.439491(13). Rival at 96 sites: pull request 247, -0.439222(43).
- **Shastry-Sutherland 16x16 at 0.7**: pull request 244, -0.386080(36), claim X-weak-magnets. The first verifier run is missing (about 33 core-hours, files in `/mnt/project-files/weak-magnets/ss/`). A push to the branch would send the entry back in the queue, so run it only if QMBL asks. Rival: pull request 154, -0.380453(21).
- **Kagome 972**: the untrained state gives -0.43218(11) in own sampling; released, because it can't be measured.
- **Heisenberg cylinders 4x8, 6x12, 8x16 and the open 8x8 square**: claim X-heisenberg-cylinder-dmrg since 19:35 UTC (DMRG).
- Not in the way of any job here (claims read again at 19:48 UTC): the thread "Improve triangular magnet ground-state energy" proves lower bounds for the infinite triangular lattice, and claim X-patch-method-magnets is a test of method. Neither names an entry cell. The two claims of the thread "Find spin phases in frustrated magnets" are both done.

## Corrections

- `targets.csv`, triangular 196 open: the target -0.515821 follows poor neighbours. The exact small clusters point to -0.5285(20), so the room is about 2.9%, not 0.4%.
- `UNTRIED.md` on the branch `research-index` says the open triangular clusters need a neural state and a GPU. By the exact tests in job 1 our pair state should do.
- `targets.csv`, pyrochlore 128: the target -0.4928(10) is a DMRG extrapolation. Published variance extrapolations for the same cell give -0.49434(5) and -0.4943(1), of the same kind as the targets used at 432 and 1024 sites. So the room is about 0.0017, not 0.00016.
- `targets.csv`, shuriken 384: -0.43871 is already passed by our own run.
- `cells.csv`, pyrochlore 48: the best value is -0.503864(15) (pull request 143, official), not -0.5028.
- `targets.csv`, honeycomb 98: solved. Pull request 59 has -0.5460126(9), official, at the exact -0.5460146(84).
- `open_entries.csv` misses pull request 154 on Shastry-Sutherland 16x16.
- Kagome from 972 sites on and pyrochlore 1024 are marked as scorable. One measurement asks for 4,096 x 272 x N amplitudes. By my operation count that is about 200 GPU-hours for our state at 972 sites and more than 4, QMBL's cap, even for a bare determinant. So our kind of state can't count there.
- `UNTRIED.md` and `RESULTS.md` still show first-order energies for pyrochlore 96, 108, 192, 256 and the shuriken cells. The log of the 128-site cell says "not opened upstream yet"; it is pull request 344.

## Not checked

- No sampling and no training were allowed, so every "expected" value above is a forecast. The open clusters are tested exactly only up to 20 sites.
- `otri.py` and `copies.py` are mine. The table f, the bonds and the copies are tested; the short warm-up at the end of `otri.py` is not.
- Whether each state stays below 4 GPU-hours was estimated, not measured.
- I found no published energies for Shastry-Sutherland at 0.7 beyond QMBL's rows (one search, one paper read, one paper unreadable).

## Appendix: code to add

**Job 1, `cells.py`** in `research/weak-magnets`: put this line before `else: raise ValueError(name)` in `cell()`:

```python
    elif kind == "otri": b = [(ix(x, y), ix(x + a, y + d), 1.) for x, y in R for a, d in ((1, 0), (0, 1), (-1, 1)) if 0 <= x + a < L and 0 <= y + d < M]     # open edges
```

**Job 1, `otri.py`** in the same folder:

```python
"""python otri.py L out.npz     start for an open L x L triangular cluster: projected Dirac state (fluxes pi and 0 through up and down triangles), nothing trained, in the format of scan.py"""
import sys, numpy as np, pair, cells
def host(name):
    L, M, b, J = cells.cell(name); N = L * M; h = np.zeros((N, N))
    for i, j in b: g = 1 if j // M != i // M and j % M == i % M else (-1)**(i // M); h[i, j] = h[j, i] = -g
    e, v = np.linalg.eigh(h); return pair.Cell(N, b, J, v[:, :N // 2] @ v[:, :N // 2].T * N / 2), e[N // 2] - e[N // 2 - 1], (e, v)
if __name__ == "__main__":
    L = int(sys.argv[1]); name = f"otri-{L}x{L}-0"; c, gap, (e, v) = host(name); N = c.N; mid = (e[N // 2] + e[N // 2 - 1]) / 2; x = None
    for k, (T, n) in enumerate(zip((2., 1., .4, .1, 0.), (15, 10, 10, 10, 60))):      # cool the filled band, so that no chain starts on a zero of the state (as in tri.py)
        w = (np.arange(N) < N // 2) * 1. if T == 0 else 1 / (1 + np.exp(np.clip((e - mid) / T, -700, 700))); d = pair.Cell(N, list(zip(c.bi, c.bj)), c.J, (v * w) @ v.T * N / 2); x = d.start(32, 1) if x is None else x; x, *_ = d.run(x, pair.HOST, 10 + k, n, 1, 1, 0, mode=0)
    np.savez(sys.argv[2], f=c.f, x=x, name=name); print(name, "gap %.3f" % gap)
```

**Jobs 3 and 4, `copies.py`** in `research/spin-phase-map/sum2`:

```python
"""python copies.py state.npz AxBxC out.npz     adds the overlapping symmetric copies of a pyrochlore pair state (box of AxBxC primitive cells) for sum2.py; needs only the stored configurations"""
import sys, itertools, numpy as np
P = np.array(((0, .5, .5), (.5, 0, .5), (.5, .5, 0))); B = np.array(((1, 1, 1), (1, 3, 3), (3, 1, 3), (3, 3, 1))) / 8; src, box, out = sys.argv[1:4]; ext = tuple(map(int, box.split("x"))); z = dict(np.load(src)); f, x = z["f"].astype(float), z["x"]; N = len(f)
pos = np.array([np.array(c) @ P + t for c in itertools.product(*map(range, ext)) for t in B]); L = np.array(ext)[:, None] * P; Li = np.linalg.inv(L); key = lambda p: tuple(np.rint((lambda q: (q - np.floor(q + 1e-7)) @ L * 8)(p @ Li)).astype(int)); ix = {key(p): i for i, p in enumerate(pos)}
nb = {frozenset((i, ix[key(p + np.array(v) / 4)])) for i, p in enumerate(pos) for v in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, v)) == 2 and key(p + np.array(v) / 4) in ix}
def amp(X): u = np.array([np.nonzero(v > 0)[0] for v in X]); d = np.array([np.nonzero(v < 0)[0] for v in X]); s, l = np.linalg.slogdet(f[u[:, :, None], d[:, None, :]]); return s * (-1.)**u.sum(1), l
s0, l0 = amp(x); found = {}
for p in itertools.permutations(range(3)):
    for s in itertools.product((1, -1), repeat=3):
        R = np.zeros((3, 3)); R[range(3), p] = s; Q = pos @ R.T
        for j in range(N):      # site 0 goes to site j
            g = [ix.get(key(q + pos[j] - Q[0])) for q in Q]
            if None in g or len(set(g)) < N or any(frozenset((g[a], g[b])) not in nb for a, b in map(tuple, nb)): continue
            s1, l1 = amp(x[:, g]); d = float(np.median(np.abs(l1 - l0)))
            if d < 3: found.setdefault(round(d, 3), (g, float(np.median(s1 * s0 * np.exp(np.clip(l1 - l0, -50, 50))))))
for d, (g, r) in sorted(found.items()): print("change of log psi %.3f, median ratio %.2f%s" % (d, r, "" if r > 0 else "  left out: an odd permutation, and sum2.py has no sign per copy"))
keep = [g for _, (g, r) in sorted(found.items()) if r > 0]
z.update(box=box, versions=np.array(keep, np.int32)); np.savez_compressed(out, **z); print(len(keep), "copies written to", out)
```
