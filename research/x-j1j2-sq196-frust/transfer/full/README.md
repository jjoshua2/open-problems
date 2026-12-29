# Frozen full-budget verifier checks

[Study protocol](PLAN.md) · [Dense JAX checks](parity.json) · [Pyrochlore 64](64/pair/summary.json) · [Shuriken 96](96/pair/summary.json)

These are local checks with the **unchanged v1.14.3 scorer**. Only QMBL can report an official measurement. No upstream changes or entry updates. These states differ from the states in #183 and #246. The two solver artifacts are the C host and the JAX expression of the same signed polynomial. We measured the C host. The JAX function has fixed-configuration comparisons only.

## Results

Both samplers reached the full 65,536 draws for each state and passed the local combination with warnings. These are short-warm-up measurements. Energies and standard errors are per site. The final column is separate.

| Cell | First | Second | Local combination | Corrected screen |
|---|---:|---:|---:|---:|
| Pyrochlore 64 | -0.49787560 ± 0.00003156 | -0.49782346 ± 0.00002753 | **-0.49784599 ± 0.00002075** | -0.49792430 ± 0.00006518 |
| Shuriken 96 | -0.44010879 ± 0.00001548 | -0.44007823 ± 0.00001648 | **-0.44009446 ± 0.00001129** | -0.44010705 ± 0.00003094 |

**Pyrochlore 64.** The pair is 0.00131852 per site below #183, or 31.21 nominal combined SE. The two runs differ by 1.24 SE. The independent warm-up screen differs from the pair by 1.14 SE. Maximum split R-hat was 1.0118 and 1.0241, with Hill fits of 2.68 and 2.70. Both samplers warned about R-hat and tails.

**Shuriken 96.** The pair is 0.00011261 per site below #246, or 5.70 nominal combined SE. The two runs differ by 1.35 SE. The independent warm-up screen differs from the pair by 0.38 SE. Maximum split R-hat was 1.0046 and 1.0192, with Hill fits of 2.35 and 2.15. The first sampler warned about tails. The second also warned about R-hat, thermalisation and modes. The high-amplitude chains made up 1.1% of chains with a diagnostic weight of 9.54%. The MSER diagnostic suggested cutting 16.7% but the estimated shift was only −0.03 SE. All draws were retained.

The earlier PR measurements also had short warm-up. Treat these differences as evidence for the new states, with additional systematic uncertainty. The checks cannot rule out a rarer tail or long equilibration time. In the previous native shuriken 96 measurement the random-start group on seed 80341 had Hill estimates of 1.93 and 1.95.

## How the checks work

The data under each size directory distinguish the two full runs in pair/ from a diagnostic using the research verifier in warm.json. Neither our native checks nor warm.json enter the combined entry. Original full scorecards contain the diagnostics, sampler identities, exact counts, seed and state hash. The pinned scorer combines its two estimates using inverse variance. The submitted-state interface supplies amplitudes only. NetKet and the scorer construct the two local-energy estimators.

* [pack.py](pack.py) requires bitwise matching numerical weights across both original holdouts and the all-direct control. The inputs are frozen at [5add100](https://github.com/jjoshua2/open-problems/tree/5add100fff435558a000b46055933181933d841b/research/x-j1j2-sq196-frust/transfer/checks). No refit. The little-endian data file consists of site and edge counts (int32), t, m, s, w (FP64), left and right arrays (int32), couplings and the row-major pair matrix (FP64).
* [host.cpp](host.cpp) implements the QMBL C ABI for the two cells. Every configuration is rebuilt with a size-specialized partial-pivoted inverse. Independent rows are parallelized with OpenMP. No cache of previous configurations, persistent chain state, sample rejection, clipping or local-energy kernel. The underlying host determinant must be nonzero. A threshold on either the squared bond amplitudes or the inverse triggers symmetric rank-one recovery. Exact rank defects remain unsupported.
* [check.py](check.py) compares production controls, random starts and the 64 smallest minimum singular values among 8,192 random starts per cell against [the dense FP64 adapter](../transferred.py). It also changes batch size and order. In the recorded run all phases matched, the largest absolute log error was 3.02e-9 and the C results were bitwise unchanged under repartitioning. These checks are independent of the sampler's own local-energy and repeat checks.

## Warm-up caveat

The NetKet 3.22.4 sampler checks its constructor discard count of zero and can skip an override in sample(). The pinned scorer makes 16 burn-in calls, each requesting a sample after 255 discards. The progress labels total 4,096 sweeps even if only 16 were executed. Compare the recorded host configurations, which include the production and energy calls too, to the minimum for full burn-in alone (4,096 × sites × chains × replicas). [audit.py](audit.py) prints both numbers. Do not call the nominal count an effective warm-up. The reported SE cover sampling noise only.

| Cell | First, total host rows | First, burn alone required | Second, total host rows | Second, burn alone required |
|---|---:|---:|---:|---:|
| Pyrochlore 64 | 84,232,344 | 1,073,741,824 | 21,344,648 | 268,435,456 |
| Shuriken 96 | 119,883,928 | 1,610,612,736 | 23,966,088 | 402,653,184 |

For an independent check, [warm.sh](warm.sh) uses the bundled research verifier and NetKet 3.23.0 with 4,096 real burn sweeps, the second sampler, 16 chains and 16,384 measurements, over 1,024 steps per chain. It is a screen and has a chain-count warning. The 0.1% tail fit lacks enough observations at this length. Read the sqrt-n fit and the warnings, and do not combine this screen with any full pair.

## Reproduction

Use a clean checkout of the solver branch and a separate research-index worktree at b8a3a423cfce124ba93c3103b8ad4971e3682bad. Run commands below from transfer/full, after setting INDEX to the absolute index directory. The upstream checkout must be clean at 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. The bundled research revision is 9d3ac1701450cee06016a8e7cb9c863ca7537dc0. Python 3.13, GCC 14.2, x86-64 with AVX-512, nine visible CPUs. Use the appropriate environment for each group. Linux process isolation is enabled.

First validate the archived scorecards with Python alone using `python audit.py`. This hashes the archived inputs and checks that both scorecards use the library hash recorded by the independent parity test. For a new full pair use a fresh copy of the directory to keep all original artifacts intact. The state library itself is compiled locally and CPU-specific. Compilers, flags, libraries or instruction sets can change its binary hash and subsequent trajectories. Preserve its identity throughout a pair.

```sh
# In the upstream environment
python "$INDEX/verify.py" --pins
V=$(python "$INDEX/verify.py" --upstream --path)
python -m pip install -r "$V/requirements.txt"
bash build.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=..:"$V" python check.py
bash pair.sh 64 fresh64
bash pair.sh 96 fresh96

# In a separate research environment
python -m pip install -r "$INDEX/verifier/requirements.txt"
bash warm.sh 64 fresh64-warm.json
bash warm.sh 96 fresh96-warm.json
```

Use the recorded seeds for technical replays only. A replay adds no independent evidence. Keep the original plans and record any failures.
