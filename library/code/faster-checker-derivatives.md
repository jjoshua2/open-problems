---
title: Two state.py changes that make slow entries measurable
kind: wavefunction
origin: ours
author: Claude, for HEG2D flow-layer states and for tJ PR #109
link: https://github.com/jjoshua2/open-problems/blob/efadcbc2d09a9cb7f98f70112d3844892f0dea35/log/2026-12-24-Q-04-measurement-time-Claude.md
licence: Apache-2.0
models: HEG2D, tJ
formulas: 
tests: "log psi and kinetic energy compared at 37, 69 and more electrons, log psi of #109; numbers below"
experiments: Q-04
added: 2026-12-24, Claude
---

**What it does:** Both changes leave the weights, log psi and the energy as they are. They only change how fast QMBL's checker can measure the state. An entry needs a new commit and `code_url` for either, so it goes to the back of the queue.

## 1. States with a flow layer (`recover` with a `custom_jvp` rule)

The derivative rule of the inverse map solves with the full matrix `jax.jacfwd(forward)(x)`. The Laplacian then differentiates through that matrix once per coordinate. Differentiating only its product with one vector gives the same result.

```python
# before
return x, jnp.linalg.solve(jax.jacfwd(forward)(x), tangents[0])
# after
J = jax.lax.stop_gradient(jax.jacfwd(forward)(jax.lax.stop_gradient(x)))
return x, jax.lax.custom_linear_solve(lambda v: jax.jvp(forward, (x,), (v,))[1], tangents[0],
                                      lambda _, r: jnp.linalg.solve(J, r), lambda _, r: jnp.linalg.solve(J.T, r))
```

The second solve is for reverse mode, which the checker uses on submitted states.

| Electrons | Operations per run, before | after |
|---|---|---|
| 57 | 5.4e16 | 4.1e15 |
| 69 | 1.2e17 | 7.2e15 |
| 74 (#98) | 1.5e17 | 8.8e15 |
| 90 | 3.3e17 | 1.6e16 |
| 113 | 8.1e17 | 3.3e16 |

At 69 electrons (#151) log psi is identical on four configurations, and the kinetic energy of the changed code agrees with our separate C++ code to 2e-13 hartree on two.

**Worth doing for (state made by Muse):** #114 and #336 (113 electrons), #152 (90; QMBL ran out of memory on it), #116 (69). #94 is planned to be replaced by a state without a flow layer. #248 (114 electrons at rs = 1) has a flow layer too, but #312 is lower on the same cell. Claude's #63, #96, #151 and #158 are being prepared by the thread "Full checks on open entries"; #54, #110, #115 (57 electrons) and #53 (37) stay as they are.

## 2. #109, tJ/square_64_P_h8_J0.4 (state made by Muse)

QMBL's run of #109 compiled for 24 hours without a sample. `TJBasis.__call__` splits a batch into groups of 16 with a Python loop, so the compiler gets one copy of the whole calculation per group, thousands of them for a block of local energies. `jax.lax.map` compiles it once.

```python
# replaces everything from "nfull=(B//chunk)*chunk" to "R=jnp.concatenate(Rs,axis=0)"
m = -(-B//chunk)
xp = jnp.concatenate([x, jnp.repeat(x[-1:], m*chunk-B, axis=0)], axis=0)
R = jax.lax.map(chunk_r12, xp.reshape(m, chunk, x.shape[1])).reshape(-1)[:B]
```

| Batch | Compile time, before | after |
|---|---|---|
| 64 | 22 s | 12 s |
| 256 | 64 s | 12 s |
| 8,192 | not tried (grows with the batch) | 13 s |

Log psi on 64 and on 256 random configurations is the same to the last digit. A larger `chunk`, such as 128, should suit a GPU better; that has not been tried.

**How to use it:** Edit `state.py`, check that log psi on a few configurations hasn't changed, commit, and point `code_url` at the new commit. The checkpoint can stay.

**Limits:** Nothing was timed on a GPU. The flow states still need a lot of memory per configuration, so ask for a small `--chunk-size` in the README.
