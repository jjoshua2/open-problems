# Normalized cubic Lanczos on pyrochlore 2×2×4, 64 sites

Our fixed state measured **−0.4983719771 ± 0.0000245307 per site** in S·S units with the pinned research verifier. The published variational target at the time of the run was −0.4924(2). The current pending signed-quadratic entry #632 reported −0.49784599 per site. The organizer will remeasure this submission independently.

## Wavefunction

The base state is a projected determinant in the zero-magnetization sector. Let u=(H−m)φ/φ, v=((H−m)^2−w)φ/φ, and d be the diagonal Heisenberg energy scaled by 4/192. The normalized cubic columns are nonlinear functions of the centered coordinates u and v, followed by their Hamiltonian images. The combined 21-column fit also includes diagonal-energy columns. Coefficients were fitted on separate pilot draws and frozen before held-out evaluation.

The state preserves Sz=0. A separate total-spin raising test found pointwise singlet leakage, so this is a zero-magnetization variational state and should not be interpreted as an exact singlet.

## Measurement

The two independent samplers each completed 65,536 samples with the pinned research verifier 2.10.0 at commit `248067cfa4da20afa2d92c50c1670c1254aa2b9b`.

| Sampler | Seed | Energy/site | Sigma/site | Status |
|---|---:|---:|---:|---|
| 256 chains × 16 replicas, guided hybrid PT | 7764201 | −0.4983670926 | 0.0000332108 | qualified with tail warning |
| 1,024-chain second sampler | 7764202 | −0.4983778415 | 0.0000363901 | qualified with R-hat, tail and mode warnings |

The combined estimate is −0.4983719771 ± 0.0000245307. The samplers agreed within 0.22 sigma. The first sampler had Hill tail index 2.15. The second had R-hat 1.0211, Hill tail index 2.53 and a mode advisory. Neither sampler had an unreliable sigma flag or a burn-cap failure. The verifier summary passed.

## Reproduction

Build from this directory with:

```sh
g++ -O3 -std=c++17 -fPIC -shared -fopenmp -DTRANSPORT host.cpp -o state.so
```

The packed checkpoint is provided separately through `metadata.yaml`. The source files are self-contained and use the Apache-2.0 archived determinant and local-energy implementation. The independent research artifacts are preserved in [the frozen package](https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets). The full pair workflow is [run 52650192265](https://github.com/jjoshua2/open-problems/actions/runs/52650192265), job [162933309486](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933309486).

## AI involvement

Codex prepared the state, fitted the coefficients, ran the independent amplitude and verifier checks, and froze the checkpoint at the account owner's request. No independent human review is claimed.
