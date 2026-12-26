# Getting the one-bohr H102 sampler onto the P200 state

**Research only.** The [P200 archive](../hchain-102-multiplets/README.md) stores an SU(2) singlet. It has many genuine zeros in the occupation basis. A direct signed amplitude export is accurate on the tested configurations, yet at least **87.71697%** of uniform balanced starts cannot reach any supported string in one allowed move. This matters when the evaluator uses literal log zero. See the [structural count and scorer limits](SCORER.md) and [exact counts](reach.txt). The old submission used a different adapter.

There are two separate entry points in [state.py](state.py).

- `build` evaluates the real P200 wavefunction and preserves its zeros. [Export and replay](EXPORT.md) explains the 3,072 reference checks.
- `build_bridge` evaluates a new complex trial. On all balanced configurations it adds a tiny imaginary singlet whose charge penalty favors small prefix imbalances. The [spin proof and numerical bounds](BRIDGE_AUDIT.md) show why this gives full support, with a conditional energy shift below 1.08 × 10⁻⁹⁶ Ha total in ideal arithmetic. This number measures only the perturbation. It says nothing about the trial's error relative to the ground state. Both serialized adapters passed the [fixed-configuration audit](audit.json).

## Time to first entrance

Each line below uses the same uniform starts and proposal seeds across three penalties. We stop on the first structurally allowed string, including step zero. On the complement the original amplitude is exactly zero, so a proposed move needs only the ratio of the singlet weights. The code contracts every hit and checks that its P200 magnitude exceeds the largest possible off-support magnitude, making its acceptance certain. No trajectory was censored at the 26,112 proposal limit.

| Set | Swap probability | Starts per setting | Mean, g=0 | Mean, g=1/8 | Mean, g=1/2 | Worst at 1/8 |
|---|---:|---:|---:|---:|---:|---:|
| [Pilot](first_hits.jsonl) | 0.25 | 1024 | 547.85 | 127.83 | 157.16 | 2200 |
| [Pilot](first_hits.jsonl) | 0.50 | 1024 | 458.07 | 95.55 | 114.15 | 962 |
| [Repeat](test_hits.jsonl) | 0.25 | 2048 | 557.20 | 129.47 | 154.51 | 2176 |
| [Repeat](test_hits.jsonl) | 0.50 | 2048 | 471.07 | 98.54 | 106.82 | 1038 |
| [Bounded](bounded_hits.jsonl) | 0.25 | 2048 | 536.10 | 129.74 | 154.23 | 1937 |
| [Bounded](bounded_hits.jsonl) | 0.50 | 2048 | 443.34 | 98.47 | 104.61 | 1588 |

The pilot and first repeat use the unbounded cost. The third seed tests the bounded exponent used in `build_bridge`. At the selected penalty, mean proposals fell by factors of 4.13 and 4.50 relative to the same singlet without a charge preference. Increasing g to 1/2 slowed first entrance in all six comparisons. Each row counts proposals, including null swaps. A step either swaps two uniformly chosen distinct sites or moves one randomly selected spin from a uniform occupied orbital to a uniform empty orbital. These are symmetric complete-graph proposals. The experiments emulate the move set in a separate CPU program. The measured times end at first entrance, well before a sample is known to be representative.

After [packing](EXPORT.md), run the following in this directory. Use a C++17 compiler and the standard library. The exact pseudorandom sequence can vary across C++ library implementations.

```sh
python bridge_audit.py
python reach.py unpacked P200
g++ -O3 -std=c++17 -Wall -Wextra first_hit.cpp -o first_hit
export OPENBLAS_NUM_THREADS=1
python startup.py output/amplitudes.npz
python startup.py output/amplitudes.npz --seed 215713 --count 2048
python startup.py output/amplitudes.npz --seed 391778 --count 2048 --cap 128
```

The scorer's independent estimator and the cost of constructing all connected configurations remain separate obstacles. No kernel, warm-up rule or submitted branch has changed. Neither adapter has a verifier pair.

## After first entrance

The [256-sweep diagnostic](MIXING.md) used the bounded version with 50% swaps. All 72 uniform-start chains reached structural support by sweep 6. Their average log magnitude at sweep 8 remained 7.5 combined standard errors below the independent reference. At sweep 256 a joint permutation test on four marginal CDFs detected no mismatch (p = 0.8674). Do not infer a sufficient burn length for energy from these observables. [Raw snapshots](snapshots.csv) are included for replay.
