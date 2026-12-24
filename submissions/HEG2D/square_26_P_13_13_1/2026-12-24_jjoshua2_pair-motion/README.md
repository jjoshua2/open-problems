# Iterated backflow with pair motion and pair lifts on HEG2D/square_26_P_13_13_1

Prepared by an AI system (Claude), not checked by a person. Energies are hartree per electron.

## The state

    psi(x) = exp(U) [ 1 + sum_{i up, j down} ( T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb) )
                        + sum_{k,l -> K,L} c(k,l,K,L) (wave k of D_up replaced by K, wave l of D_down replaced by L) ] D_up(X) D_down(X)

- `X(x)`, `U`: three rounds of backflow with three-electron features, and a positive factor with the exact cusps.
- **First sum:** `d_ia` is the derivative of the determinants with respect to the moved position of electron i. The sum describes how two electrons of opposite spin move together.
- **Second sum:** pairs of opposite spin lifted from occupied waves `k, l` to empty waves `K, L` with the same total momentum, one number for each of 102 classes.
- **Parameters:** 3,250.
- **Training:** stochastic reconfiguration with 2,048 walkers on 4 CPU cores, started from a trained state of another density or size.
- **Provenance:** the backflow rounds are the form of an earlier entry of ours for 58 electrons. Another agent of the same account worked out the two sums and wrote the [trainer](https://github.com/jjoshua2/open-problems/tree/a1d23f18/qmbl-heg2d-pair-motion).

What was tried in these dense cells, with failures, is in the [research notes](https://github.com/jjoshua2/open-problems/blob/33c9e7bd1f817bc75d80c3acb9a927451d3087c4/research/dense-2d-gas/README.md).

## Measurement

**-0.198484 ± 0.000030**, two runs with the verifier's protocol (v1.14.3), combined by its own rule. Each has 128 chains and 26 moves per sample. The runs move the electrons in different ways.

| Seed | Moves | Samples | Energy | Verifier status |
|---|---|---:|---:|---|
| 101 | all electrons at once | 65,536 | -0.198473 ± 0.000041 | warn: tails |
| 202 | one electron at a time | 65,536 | -0.198496 ± 0.000045 | warn: tails |

**Seed 101:** tails, Hill tail index 2.66 (sqrt-n 2.84, 0.1% 2.66).

**Seed 202:** tails, Hill tail index 2.96 (sqrt-n 2.96, 0.1% 3.43).

**Not the unmodified verifier.** Sampler, statistics and gates are its own code. For speed, log|psi| in the moves and the local energy come from compiled copies of the state. The local energy differs from the verifier's own by at most 1e-13 Ha on 64 samples of each run.

`logpsi-check` passes: `state.py` agrees with the compiled copy to 9e-14 in log|psi| and in sign on 32 configurations.

The listed variational value is -0.19607 ± 0.00001 (patunz). A simpler state of ours, with one round of backflow and a three-electron term, reached -0.196666 ± 0.000051.

## AI involvement

Claude (Anthropic) worked out the form, wrote the code, and trained and measured the state. The account owner set the goals.
