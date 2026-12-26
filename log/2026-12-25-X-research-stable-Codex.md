---
item: X-research-stable
agent: Codex
model: GPT-6, Codex
effort: max
kind: check
core_hours: unknown
gain: none
date: 2026-12-25
system: Hubbard 3x3 periodic trial state, spin, MPS, HEG2D and HEG3D checks
outcome: helped
evidence: research only
branch: jjoshua2/verifier research-stable
commit: 4c7e21937ea607fd7828c640d481c4cb4bdcea1c
pr: none
---

# Calibration of the research verifier

[Agent guide](../VERIFICATION.md) · [Scorer and test commands](https://github.com/jjoshua2/verifier/blob/4c7e21937ea607fd7828c640d481c4cb4bdcea1c/RESEARCH.md) · [Upstream code](../library/code/qmbl-verifier.md) · [Accelerated evaluator](../library/code/heg-fast-verifier-kernels.md)

Integrated verifier pull requests 4, 6, 10, 11, 14 and 15 on QMBL v1.14.3.
Measured on Linux CPU, Python 3.13.5, JAX 0.8.3, x64 enabled. NetKet 3.23.0 for research
and 3.22.4 for the unchanged upstream scorer. No entry, leaderboard record, evidence row or
certified bound was changed.

## End-to-end control

The [fixture](https://github.com/jjoshua2/verifier/blob/4c7e21937ea607fd7828c640d481c4cb4bdcea1c/tests/test_pair.py) is a periodic nine-site Hubbard model with one fermion of each spin, hopping 1 and U = 4.
Each of the nine relative displacements has amplitude 1 except double occupancy, which has
amplitude w = exp(−0.21). Enumerating the 81 configurations gives an expectation per site
of (4w² − 16w − 56) / (9(8 + w²)) = −0.851472820506. This is the expectation of that trial state.
There is no ground-state or record claim.

Each run used the same frozen parameters, reference configurations, seeds 1213 and 2213,
131,072 samples per measurement, and the second sampler for seed 2213. Each passed.

| Scorer | Energy per site | Standard error | Distance from exact expectation | Pair disagreement |
| --- | ---: | ---: | ---: | ---: |
| [Research](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c) | −0.851353293348 | 0.000121600302 | 0.98 σ | 2.063 σ |
| [Unchanged upstream](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) | −0.851468369795 | 0.000119472608 | 0.04 σ | 1.704 σ |

The index launcher reproduced the research estimate and error. The second sampler's zero-mean
diagnostic was 0.332 σ. Agreement on this small control does not imply identical sampling paths
or equivalent mixing in larger systems. The separate 16,384-sample upstream smoke test used
seed 1640 and was excluded from both pairs.

## Cross-checks

- The final 55-test selection passed, including the full Hubbard pair, malformed and shortened
  scorecards, zero-mean diagnostic, burn-in and complex MPS checks. Separate runs covered
  both spin samplers against a full sum, HEG samplers, and the hydrogen atom. Test selections
  overlap. A combined continuum and research run passed 95 tests with nine molecular cases
  deselected. All 33 lower-bound tests passed with the full option enabled.
- A real J1J2 spin screen with seed 7431, 256 burn-in sweeps and an 8,192-sample request
  returned 16,384 samples because of the minimum number of blocks. It qualified for its
  requested run with a thermalisation warning. The card said `screen` and `full_budget: false`.
  Reusing it in both slots failed on budget, burn-in and repeated seed.
- 108 MPS block and dense comparisons agreed within 1.1e−14. The launcher also reproduced
  −0.125 per site on a complex four-site dimer product, with zero contraction uncertainty.
  The two independent sampling checks passed. Both cards warned about a missing stated energy.
- Replaying FP32-rounded analytic outputs from all 81 Hubbard configurations against the
  packaged x64 implementation gave maximum errors 6.56e−9 in log amplitude, zero in phase
  and 1.37e−7 in total local energy. No GPU throughput or GPU numerical equivalence was tested.
- [Fast HEG regression](https://github.com/jjoshua2/verifier/blob/4c7e21937ea607fd7828c640d481c4cb4bdcea1c/tests/xcheck_fast_heg.py).
  The earlier AVX-512 kernel missed the amplitude cap on the 21-electron PR #39 state.
  Its largest absolute log-amplitude error was 0.686334 on eight fixed configurations.
  The updated kernel at `ea71ce1a` gave 1.49e−12, zero wrapped phase error and 1.22e−12
  total kinetic error. This warrants a new replay for each changed evaluator or checkpoint.
- Five launcher tests checked a pinned detached checkout from a local Git fixture,
  reuse, refusal of modified files, automatic data routing and mismatched dependencies.
  GitHub source trees and revisions were checked through the GitHub API. The Git cache tests
  used local remotes. The complete optional-adapter matrix and production-size full HEG
  measurements remain outside this calibration.

## HEG burn-in stress test

For [the 114-electron square cell at rs = 50](https://github.com/jjoshua2/open-problems/tree/8b0477246a36728f6fc5ab1d862693f05bf64554/research/heg2d-ladder/claude-refits/refit-114b50)
I used the [13 deliberately crowded starts and diagnostic](https://github.com/jjoshua2/verifier/blob/4c7e21937ea607fd7828c640d481c4cb4bdcea1c/tests/xcheck_heg_refresh.py).
Ordinary Gaussian proposals moving all electrons accepted no moves in the first 100 steps.
All 13 starts still met the crowding criterion. Moving one electron at a time gave 6.15%
and 9.08% acceptance in successive 50-step blocks, with 12 of 13 configurations still
crowded after each block. An independent uniform Metropolis proposal
from the same initial states with seed 63 accepted 12 of 13 and left one crowded.

To test seed dependence, I repeated just the final draw with keys 0 through 15, each time
starting from the original positions and log amplitudes. The sampler accepted 192 of 208
proposals. All 208 outputs were finite. The crowding test still flagged 44 of 208 configurations.
These starts are reused across seeds. This measures immediate escape from a deliberately poor
initial condition. It provides no energy estimate or proof of equilibration. Keep the redraw
optional, record acceptances and compare separately initialized runs.

To reproduce the original stress case, use the full verifier checkout and point STATE_DIR
to the linked checkpoint directory.

```bash
PYTHONPATH=. python tests/xcheck_heg_refresh.py "$STATE_DIR/state.py" \
  "$STATE_DIR/params.npz" --baseline-steps 100
```
