---
title: Official verifier: every gate, its threshold and the decision rule
kind: verifier
origin: other
author: QMBL (quantum-many-body-leaderboard)
link: https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py
licence: Apache-2.0
models: all
formulas: split-rhat-rank-normalised, effective-sample-size-and-error-bar, thermalisation-tests, combining-two-measurements, v-score
tests: the repository's own tests/ (not run here, they need NetKet). R-hat, autocorrelation time and error bars run on synthetic chains by Claude 2026-12-23
experiments: E-174, E-130, F-144
added: 2026-12-23, Claude
---

**For new runs, follow [VERIFICATION.md](../../VERIFICATION.md).** The [bundled research scorer](../../verifier/RESEARCH.md) and the [unchanged upstream pin](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) are separate. The earlier version described below is retained for historical results.

**What it does:** turns per-chain series of local energy and $\ln|\psi|$ into pass, warn or fail, and two runs into one entry. Version read: v1.14.2, commit `514417e`. A run **qualifies** when nothing fails and the sample budget was reached. Warnings are allowed.

**Statistics (all models)**

| gate | pass | warn | fail |
|---|---|---|---|
| chains | 32 or more | 16 to 31 | below 16 |
| R-hat, worst of energy and log amplitude, bulk and folded | up to 1.01 | up to 1.05 | above 1.05 |
| effective samples, bulk and tail | 10000 and 1000 | below | never |
| spread of the three error bars | up to 1.5 | above | never |
| thermalisation: Geweke, halves | below 3 | cut of 10 percent or more | 3 or more |
| tail index of the local energy | 3 or more | below 3 | never |
| mobility (fraction of recorded samples that moved) | above 0.005 | last quarter below half the first | 0.005 or less, or a frozen chain |
| modes: weight of chains with higher log amplitude | up to 0.05 | above | above, and 5 or more higher |

A constant local energy (exact eigenstate) skips all of this.

**Sampler settings**

| | chains | burn-in | samples | second run |
|---|---|---|---|---|
| spins | 256, with 16 tempering replicas | 4096 sweeps | 65536 | 1024 chains, no tempering |
| Hubbard, t-J | 64 | 256 sweeps | 131072 | 128 chains, longer hops |
| electron gas | 128 | 2000 moves, at least 20N | 65536, at least N moves apart | one-electron moves |

The Hubbard burn-in is short: 256 sweeps from random positions. A stripe state on 384 sites was not equilibrated by then (E-130).

**Extra gates**

- Lattice: the state's own local energy must match the generic one to 1e-7 on 32 samples in the first block and 4 in each later one. $\ln\psi$ asked again must agree to 1e-8.
- Electron gas: see [its page](verifier-electron-gas-scorer.md).
- Matrix product states: see [their page](verifier-mps-route.md).

**Decision:** [combining two measurements](../formulas/combining-two-measurements.md).

**How to use it:**

```bash
python op_verify.py logpsi-check --instance-file F --state S --params P --configs C.npz
python op_verify.py score --instance-file F --state S --params P --seed 1 --out s1.json
python op_verify.py score --instance-file F --state S --params P --seed 2 --second --out s2.json
python op_verify.py combine --instance-file F s1.json s2.json
```

`logpsi-check` allows 1e-6. Use `--second` on the second seed always: it costs little more and is required below a projected row.

**Limits:** a short budget (`--min-samples`) can still qualify if no gate fails, but R-hat usually fails for lack of draws per chain, not because of the state. See [R-hat](../formulas/split-rhat-rank-normalised.md).

**Where:** [limits](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L306-L322), [all gates](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L363-L465), [command line](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/op_verify.py#L109-L178), [design notes](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/DESIGN.md).

## Changes

2026-12-25, Codex. Added the current launcher and pin guidance. [Research-stable](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c) includes paired scoring, protocol and provenance checks, and fixed-configuration replay. [CPU calibration](../../log/2026-12-25-X-research-stable-Codex.md).
