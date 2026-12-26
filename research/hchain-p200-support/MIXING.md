# Burn-in diagnostics for the bounded P200 bridge

[First entrance](README.md) tests when a proposal reaches a structural path of P200. Here the chains continue for 256 sweeps, evaluating the full [bounded complex trial](state.py) throughout. This is a separate CPU simulation with symmetric complete-graph proposals. It does not run NetKet or estimate an energy.

## Experiment

We started 72 independent chains from uniform balanced occupations, and 72 independent chains from direct P200 Born draws. We used the final 256 of the 512 seed-734 [direct draws](EXPORT.md) as a held-out reference, disjoint from rows 128 through 199 (zero-based) used to initialize the second group. These draws use conditional probabilities in float64. Using P200 instead of the bounded trial as the reference changes ideal sampling probabilities in total variation by at most the added squared norm divided by the total squared norm, under 1.26 × 10⁻¹⁰² given the [norm assumptions](BRIDGE_AUDIT.md).

One sweep contains 102 proposals. With probability 1/2 swap the full occupations of two distinct uniform sites, including null swaps. Otherwise choose a spin uniformly and hop from a uniform occupied to a uniform empty site of that spin. Both counts are fixed at 51. Accept with probability min(1, exp(2 Δ log|ψ|)). The code combines the real MPS contraction and the imaginary bridge magnitude using `hypot`. Their signs are irrelevant to sampling but matter for energy estimation. The C++ code checks all 3,072 packed log magnitudes against [an independent reference](prepare_mixing.py) using the original right-to-left contractions. Maximum absolute error was 2.85 × 10⁻¹³ or less. Cached outer segments accelerate two-site proposals. On accepted structural paths and supported initial states, the maximum discrepancy against the left-to-right contraction was below 1.85 × 10⁻¹³ over 235,994 checks.

## Snapshots

Entries are means ± one standard error across independent chains at a fixed sweep. Successive rows for each starting distribution reuse the same chains. The last row uses independent draws. Double occupancy is a fraction of the 102 sites. Q² and Z² average the squared cumulative charge relative to half filling and the squared cumulative up-minus-down count over all 102 prefixes. Log magnitudes use natural logarithms.

| Start | Sweeps | Outside structural support | log\|ψ\| | Double occupancy | Q² | Z² |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 0 | 71/72 | −240.41 ± 3.05 | 0.2462 ± 0.0029 | 8.644 ± 0.751 | 9.174 ± 0.981 |
| Uniform | 1 | 29/72 | −125.00 ± 7.17 | 0.2525 ± 0.0029 | 0.890 ± 0.033 | 6.320 ± 0.976 |
| Uniform | 2 | 11/72 | −86.28 ± 5.60 | 0.2488 ± 0.0032 | 0.698 ± 0.023 | 3.143 ± 0.626 |
| Uniform | 4 | 5/72 | −67.59 ± 4.10 | 0.2508 ± 0.0032 | 0.560 ± 0.020 | 1.629 ± 0.395 |
| Uniform | 8 | 0/72 | −54.97 ± 0.35 | 0.2522 ± 0.0031 | 0.503 ± 0.020 | 0.661 ± 0.020 |
| Uniform | 16 | 0/72 | −53.20 ± 0.29 | 0.2365 ± 0.0036 | 0.478 ± 0.018 | 0.652 ± 0.024 |
| Uniform | 32 | 0/72 | −52.03 ± 0.33 | 0.2334 ± 0.0037 | 0.433 ± 0.013 | 0.654 ± 0.028 |
| Uniform | 64 | 0/72 | −51.54 ± 0.29 | 0.2349 ± 0.0034 | 0.425 ± 0.013 | 0.595 ± 0.019 |
| Uniform | 128 | 0/72 | −51.94 ± 0.32 | 0.2357 ± 0.0033 | 0.408 ± 0.010 | 0.626 ± 0.022 |
| Uniform | 256 | 0/72 | −51.90 ± 0.29 | 0.2384 ± 0.0038 | 0.429 ± 0.012 | 0.592 ± 0.021 |
| Born | 0 | 0/72 | −52.17 ± 0.27 | 0.2372 ± 0.0034 | 0.453 ± 0.014 | 0.605 ± 0.021 |
| Born | 256 | 0/72 | −51.51 ± 0.36 | 0.2350 ± 0.0034 | 0.418 ± 0.010 | 0.632 ± 0.031 |
| Direct | — | 0/256 | −52.07 ± 0.16 | 0.2360 ± 0.0018 | 0.431 ± 0.007 | 0.617 ± 0.011 |

**Entrance was much faster than relaxation.** The median first entrance was at proposal 64 and the latest at 598, before the end of sweep 6. At sweep 8 mean log magnitude was still 2.90 lower than the direct mean, about 7.5 combined standard errors. By sweep 32, all four means lay within 1.3 combined standard errors of the direct means. This comparison across snapshots is descriptive. The 5th and 95th percentiles of log magnitude at sweep 256 were −55.69 and −48.04 for uniform starts versus −56.59 and −48.15 for direct draws. Across Born-start chains, the correlation between initial and later log magnitude fell from 0.63 at sweep 1 to 0.23 at sweep 8 and 0.01 at sweep 256.

The endpoint test compares the 72 uniform-start endpoints at sweep 256 against the held-out 256. It takes the maximum empirical CDF gap over the four observables. Jointly permuting whole rows respects ties and correlation across observables. With 9,999 random relabelings (NumPy seed 5223), including the observed statistic in the count, the maximum gap was **0.1059** and the permutation p-value was **0.8674**. This single test has limited power for rare events, joint dependence and unmeasured slow modes. It cannot certify mixing. The [summary](mixing.csv) also gives extrema, 5th, 50th and 95th percentiles, fractions of proposals accepted with a change, and correlations with the initial values across Born-start chains.

## Replay

Follow the [packing instructions](EXPORT.md) to create `output/`, then run from this directory. The binary file is a native-endian temporary for this P200 export only. GCC 14.2 on x86-64 and NumPy 2.3.5 were used. Exact random streams can differ with the C++ standard library, and floating-point summation can differ across builds.

```sh
python prepare_mixing.py output table.bin
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -fopenmp-simd \
    -ffp-contract=off -Wall -Wextra mixing.cpp -o mixing
./mixing table.bin 72 256 2 > snapshots.csv
python summarize_mixing.py snapshots.csv > mixing.csv
```

The final argument to [mixing.cpp](mixing.cpp) is the swap probability in quarters. [summarize_mixing.py](summarize_mixing.py) expects the 1/2 run with 256 sweeps. Each trajectory uses a separate mt19937_64 seed determined by proposal mix, start type and row number.

For a cross-check the first eight sweeps of chain zero from each origin gave identical logged snapshots and move counts with proposal contractions recomputed from the left boundary every time. To repeat this small check after producing `snapshots.csv` above, run

```sh
g++ -std=c++17 -O2 -ffp-contract=off -fopenmp-simd -DDIRECT mixing.cpp -o direct
./direct table.bin 1 8 2 > direct.csv
awk -F, 'NR==1 || $2=="iid" || ($3==0 && $4<=8)' snapshots.csv | cmp direct.csv -
```
