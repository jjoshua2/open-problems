# Why the two kinetic energies disagreed at rs 10

Item Q-05. **The mismatch came from sampling. We found no error in the formulas, and no wavefunction defect large enough to show above the error bars.** The old sampler freezes when it comes close to a zero of the wavefunction, so a finite run visits those places too rarely. The gradient-squared estimator gets part of its mean there and comes out too low. A sampler that moves freely near the zeros gives a mismatch consistent with zero in all three cells, for the same states.

All numbers are our own CPU sampling, in µHa per electron, with one standard error from independent chains. Nothing here is an official verifier run.

## The states in the notes

Mismatch means local (Laplacian) minus gradient-squared kinetic energy. Its exact mean is zero. "Near the zeros" is the part of it that only sees configurations with a large gradient (defined below). It has exact mean zero too, and much less noise.

Electrons | Old sampler, total | New sampler, total | Old, near the zeros | New, near the zeros
---|---:|---:|---:|---:
[74](data/mixed74_6000.json) | +156.06 ± 41.78 (notes, not rerun) | **−17.4 ± 22.0** | [+42 ± 63](data/old74_2294010.json) | −5.7 ± 12.0
[113](data/mixed113_6000.json) | [+527.8 ± 61.9](data/old113_331000.json) (reproduced) | **−33.7 ± 50.2** | +378 ± 69 | −6.3 ± 29
[114](data/mixed114_6000.json) | [+310.9 ± 45.9](data/old114_331000.json) (reproduced) | **−14.5 ± 42** | +132 ± 33 | +0.6 ± 15

The 113 and 114 rows rerun the original code with the original seed and land on the published numbers. For 74 electrons our own two runs of the old sampler gave [+81 ± 89](data/old74_331000.json) (the wave notes' number) and +76 ± 72. So at 74 we did not regenerate the +156, and the case there rests on the new sampler's value. The +154.52 in the notes belongs to a slightly different state. Its parent, which is the state sampled here, gave +156.06 on the same draws.

## The cause

- **Old chains freeze near the zeros.** We started 256 chains from configurations with a squared gradient above four times its typical value, drawn from the right distribution. After four moves of the old kernel [86% had not moved at all](data/stick113.json) at 113 electrons, [79%](data/stick114.json) at 114 and [73%](data/stick74.json) at 74. From ordinary configurations it was 11%, 3% and 4%. After one block of the new moves, at about the same cost, it was 0% everywhere.
- **That makes such places rare in a finite run.** The old rule is reversible, so chains that rarely leave also rarely enter. At 113 electrons the old bank has 0.049 ± 0.018% of its samples above that threshold. The new one has 0.361 ± 0.021%.
- **The size fits.** The mean squared gradient is 304.7 ± 1.0 in the old bank and 316.1 ± 1.0 in the new one. That difference is worth about 500 µHa/e at 113 electrons, which is the mismatch.
- **Why the old error bar looked safe.** At a simple zero the squared gradient has a finite mean and an infinite variance. A run that misses the tail reports a wrong mean with a small error.

The old kernel pushes each move along the gradient. Close to a zero that push is large, the reverse move is very unlikely, and the Metropolis test rejects.

## What we ruled out

- **Wrong derivatives.** Log, sign, squared gradient and Laplacian agree with differences of the separate NumPy evaluator, from typical configurations up to squared gradients about 1,000 times larger: [74 old](data/check_old74_331000.json), [74 new](data/check_mixed74_6000.json), [113](data/check_mixed113_6000.json), [114](data/check_mixed114_6000.json).
- **A kink in the wavefunction.** It would leave a mismatch under any correct sampler, and none is resolved. A kink effect smaller than the error bars above can't be excluded.

## Does it change energies?

Barely, because the local energy doesn't need the tail.

Electrons | Old sampler | New sampler
---|---:|---:
74 | −85,404.2 ± 7.5 and −85,384.8 ± 3.8 | −85,398.8 ± 2.4
113 | −84,555.5 ± 3.9 | −84,552.6 ± 1.7
114 | −85,274.1 ± 4.8 | −85,284.7 ± 2.5

One of the old 74-electron runs differs from the new one by 14.0 ± 4.5, and 114 differs by 10.6 ± 5.4. So the old error bars may be somewhat too small. The provisional label on these energies can go. Use the new column.

## The states in upstream PRs 63, 56 and 55

These are different states: the same transferred base, followed by a coordinate map and other amplitude terms. We rebuilt them and matched the [submitted code](data/pr_check_74.json) (also [113](data/pr_check_113.json), [114](data/pr_check_114.json)). We sampled them directly, without the reweighting used for the submitted energies.

PR | Electrons | Mismatch | Near the zeros | Direct energy | Submitted energy
---|---|---:|---:|---:|---:
[#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) | [113](data/pr113_8000.json) | +35 ± 113 | +16 ± 81 | −84,353 ± 34 | −84,270 ± 103
[#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) | [114](data/pr114_8000.json) | +68 ± 86 | −14 ± 35 | −85,109 ± 27 | −85,276 ± 58
[#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) | [74](data/pr74_8000.json) | +22 ± 102 | −14 ± 39 | −85,359 ± 33 | −85,280 ± 39

**We see no mismatch in any of the three.** The runs exclude one as large as the notes' at 113 electrons (by 4.4 standard errors) and at 114 (by 2.8). At 74 the error is too large to exclude 156.

**The submitted energy of #56 is probably about 143 µHa/e too low.** A [longer run](data/prlong114_9000.json) from fresh starts gives **−85,133 ± 15**, higher than the submitted value by 2.4 combined standard errors. Its chains settled: log-amplitude R-hat 1.005, 32 chains of 1,500 positions. It agrees with the shorter run in the table. The state still lies 903 ± 21 below the listed −84,230 ± 15. The submitted value was reweighted with only 8.7% of the weights effective. The entry text it should carry is in [PR56.md](PR56.md).

**#63 looks safer than its entry says.** It carries a margin of only 2.9 standard errors over the listed −83,965 ± 20 (N-02). Directly sampled, the margin is 388 ± 40. Its R-hat was 1.022.

## How the runs work

- **New sampler** ([walk.cpp](walk.cpp)): targets psi² (c + K|grad log psi|²), the [kinetic guide](https://github.com/jjoshua2/open-problems/blob/research-index/library/formulas/kinetic-guide-distribution.md) already in the library, and divides the guide out of every average. It mixes one-electron moves, all-electron moves, gradient-guided moves, and small all-electron moves of many sizes. The small ones matter: with the guide but without them, chains still stuck there. At 74 electrons the near-zero error was 53 with 64,000 positions [without them](data/guide74_2000.json) and 21 with 32,000 [with them](data/guide74_4000.json).
- **Near-zero part** ([stats.py](stats.py)): the same integration by parts for the field φ(q) grad log psi, where q is the squared gradient and φ rises from 0 to 1 between 1.5 and 3 times the median q.
- **PR states** ([transport.cpp](transport.cpp)): sampled in the coordinates before the map, with its Jacobian in the acceptance test. The Laplacian is estimated along one random direction per configuration, by differences of the wavefunction.
- **Chains:** 32 independent ones per run, half started uniform and half compressed. Kept positions per chain: 2,400 at 74 electrons, 1,200 at 113 and 114, and 400 for the PR states.

The new-sampler settings were improved after we saw the first runs. All full-size runs are in [data](data), including the early, noisier ones.

## Run it again

~~~sh
# HEG: a disposable checkout of branch heg-periodic-fields at 98e6197, PR: a folder with N/state.py and N/params.npz
export HEG=.../research/heg-periodic-fields PR=.../pr BANK=.../banks
bash setup.sh
python run.py old 113 331000 24 1000 512 && python stats.py old113_331000
python run.py mixed 113 6000 32 150 1200 && python stats.py mixed113_6000
python stick.py 113 guide113_5000 old113_331000   # needs: run.py guide 113 5000 32 150 400
python check.py mixed113_6000
python pr_long.py 114 9000 32 600 6 250 4         # 72 minutes
python pr.py check 113 && python pr.py run 113 8000 32 300 400 2 1
~~~

The PR files are at `research/heg2d-rs50/neural/HEG2D-size/submission-113p10` (commit `01f0388`), `submission-114b10` (`3bedde1`) and `submission-74b10` (`68900f4`). `-march=native` can change the random path on other machines. The 113-electron run takes about 14 minutes on four cores, a PR state about 22.
