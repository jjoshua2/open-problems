# Symmetrised pair state with a second-order local-energy factor on pyrochlore-2x2x2_128_P

Prepared by an AI system (Claude), not checked by a person.

## The state

    phi(x) = det f(up sites, down sites) (-1)^(sum of the up sites)      one spin per site, total S^z = 0, f symmetric
    Psi(x) = sum over 8 site permutations g of phi(x o g)
    state  = Psi exp(a G) (1 + (1 - a) (G + s u^2)),   G = -t u + s v
    u = E - m,   E = (H Psi)(x) / Psi(x)
    v = W - w,   W = (H^2 Psi)(x) / Psi(x) - E^2
    a = 1 / (1 + (R/q)^2 + (v/k)^2)

`R` is the sum over bonds of (J r_b / 2)^2, with r_b the ratio of phi after and before exchanging the two spins of bond b, averaged over the eight terms with weights phi^2 and multiplied by (sum |phi| / Psi)^2. It is large near the zeros of Psi. The state is one second-order step of imaginary time built from its own local energy: an exponential on ordinary configurations, and two Lanczos steps where Psi is close to zero. `state.py` has every detail.

- **The eight permutations** are mirrors and rotations of the lattice that keep the state's bond order. Summing symmetric copies is standard (symmetry projection).
- **Parameters:** 1,072 in f, which repeats every cubic cell of 16 sites, plus t = 0.43, s = 0.034, m = -62.5257, q = 57.0221, w = 1.1869 and k = 8.0925 (S.S units, whole cell).
- **Training:** on 4 CPU cores. First f as a single term, by stochastic reconfiguration, then f for the energy of the sum, sampling the sum itself. The six numbers of the factor were chosen afterwards from stored samples.
- **Provenance:** trained from our own earlier states of this project. The starting bond order is the published one ([arXiv 2311.11561](https://arxiv.org/abs/2311.11561), [2509.13746](https://arxiv.org/abs/2509.13746)): strong singlet bonds on hexagons, repeating every cubic cell. No parameters were taken from other entries.
- **Character:** a valence-bond crystal with that order.

We found no earlier use of this factor on a symmetrised pair state, after a short search.

## Measurement

The verifier (v1.14.3) on our own machine, both runs at full budget. **It sampled `libsum.so`, built from `sum.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. `make_entry.py` compares the two at 128 sites: log psi agrees to 1.7e-10 on the 16 configurations in `configs.npz` and to 2.7e-7 or better along random walks. On 934 neighbours of four sampled configurations the median difference is 5e-14 and the largest 3.6e-5. The signs always agree. The JAX version passes `logpsi-check`. It has not been scored itself.

| Run | Energy per site (S·S, J = 1) | Samples | Wall time |
|---|---|---|---|
| First sampler, seed 1 | -0.492628 ± 0.000035 | 65,536 | 8.2 h |
| Second sampler, seed 2 | -0.492657 ± 0.000034 | 65,536 | 0.8 h |
| **Combined** | **-0.492643 ± 0.000024** | 131,072 | |

The two agree within 0.6 sigma. Both ran on 4 CPU cores. We ran the second sampler twice with the same seed: first with a slower build of the same code (-0.492657 ± 0.000034), then with the build used here, because the verifier combines only runs of one build.

The listed variational value is -0.49229 ± 0.00007.

Both runs qualify, with warnings:

- **Rare outliers:** the Hill tail index is 1.43 in the first run and 1.49 in the second. Below 2 the variance may be infinite and the error bars unreliable. The outliers come from configurations near the zeros of the state.
- **Chain mixing:** R-hat is 1.0148 and 1.0310. The second run also flags its `modes` gate (high-log|psi| chains 0.082 at +1.23, weight 0.967).
- **Burn-in:** this version of the verifier runs 16 of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did these runs. Our own sampler, with 360 sweeps of burn-in, gives -0.49280(11): -0.49271(17) from stored configurations and -0.49289(14) from random ones.
- **Cost to re-measure (estimate, no GPU run):** the JAX version needs about 61 million operations per amplitude, so about 1e16 in double precision for a first-sampler run as v1.14.3 performs it. That fits the default 4-hour cap if the GPU sustains about 0.7 Tflop/s. With all 4,096 burn-in sweeps it would need roughly 14 times more and would not fit.

## AI involvement

Claude (Anthropic) worked out the form, starting from a local-energy correction in the same project's electron-gas work, wrote the code, and trained and measured the state. The account owner set the goals.
