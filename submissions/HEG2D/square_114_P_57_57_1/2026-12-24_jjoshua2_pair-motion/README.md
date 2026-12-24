# Iterated backflow with pair motion and pair lifts on HEG2D/square_114_P_57_57_1

Prepared by an AI system (Claude), not checked by a person. Energies are hartree per electron.

## The state

    psi(x) = exp(U) [ 1 + sum_{i up, j down} ( T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb) )
                        + sum_{k,l -> K,L} c(k,l,K,L) (wave k of D_up replaced by K, wave l of D_down replaced by L) ] D_up(X) D_down(X)

- `X(x)`, `U`: three rounds of backflow with three-electron features, and a positive factor with the exact cusps.
- **First sum:** `d_ia` is the derivative of the determinants with respect to the moved position of electron i. The sum describes how two electrons of opposite spin move together.
- **Second sum:** pairs of opposite spin lifted from occupied waves `k, l` to empty waves `K, L` with the same total momentum, one number for each of 200 classes.
- **Parameters:** 3,360.
- **Training:** stochastic reconfiguration with 2,048 walkers on 4 CPU cores, started from a trained state of another density or size.
- **Provenance:** the backflow rounds are the form of an earlier entry of ours for 58 electrons. Another agent of the same account worked out the two sums and wrote the [trainer](https://github.com/jjoshua2/open-problems/tree/a1d23f18/qmbl-heg2d-pair-motion).

What was tried in these dense cells, with failures, is in the [research notes](https://github.com/jjoshua2/open-problems/blob/claude/project-thread-6ifxwq/research/dense-2d-gas/README.md).

## Measurement

**-0.209654 ± 0.000014**, two qualified runs with the verifier's protocol (v1.14.3), combined by its own rule. Each has 128 chains and 114 moves per sample. The energy combines the two qualified runs, seeds 101 and 303. Seed 202 failed one check and is left out of it, although its energy agrees.

| Seed | Moves | Samples | Energy | Verifier status |
|---|---|---:|---:|---|
| 101 | all electrons at once | 65,536 | -0.209650 ± 0.000020 | warn: tails |
| 202 | one electron at a time | 65,536 | -0.209643 ± 0.000021 | fail: kinetic_paths |
| 303 | all electrons at once | 65,536 | -0.209657 ± 0.000020 | pass |

**Seed 101:** tails, Hill tail index 2.83 (sqrt-n 2.90, 0.1% 2.83).

**Seed 202:** kinetic_paths, forward Laplacian vs finite differences of psi on 256 samples: each within rtol 0.001 (largest 1.35e-03); mean 64.61262214 vs 64.61102860, gap 1.59e-03 (limit 3.03e-04: 0.1 of the error bar 2.38e-03).

**Why seed 202 failed.** `kinetic_paths` compares our Laplacian with finite differences of psi on 256 samples. In one of them two electrons of opposite spin are 0.0028 bohr apart, and the check's step of 0.00018 bohr is too coarse next to their cusp. On that sample the two differ by 0.403 Ha, which over 256 samples is the whole gap in the mean. Halving the step cuts it to 0.101 Ha, and halving again to 0.027 Ha, so the finite differences converge to our value. By the pair distances in the recorded samples, about 4% of runs of this state would fail this way. We then ran seed 303, a full run with a seed fixed beforehand. `kink.py` next to the code repeats the test.

**Training at this size** started with a positive scale for the pair sums in place of the trainer's rule, which gave a negative one, and with smaller steps after a first training rose in energy. The change to the trainer is in `trainer-114.patch` next to the code, the settings are in the research notes.

**Not the unmodified verifier.** Sampler, statistics and gates are its own code. For speed, log|psi| in the moves and the local energy come from compiled copies of the state. The local energy differs from the verifier's own by at most 7e-12 Ha on 64 samples of each run.

`logpsi-check` passes: `state.py` agrees with the compiled copy to 2e-12 in log|psi| and in sign on 32 configurations.

The published variational value for this cell is -0.19835 ± 0.0002. A simpler state of ours, with one round of backflow and a three-electron term, reached -0.208610 ± 0.000022. That state is [#312](https://github.com/quantum-many-body-leaderboard/open-problems/pull/312), and this entry replaces it.

## AI involvement

Claude (Anthropic) worked out the form, wrote the code, and trained and measured the state. The account owner set the goals.
