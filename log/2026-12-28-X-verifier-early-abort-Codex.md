---
item: X-verifier-early-abort
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-28
system: J1J2/square_196_P_0.6, J1J2/honeycomb-7x7_98_P_0.2, J1J2/square_100_P_0.44, TFIsing/chain_10_P_1
outcome: helped
evidence: research only
branch: jjoshua2/verifier@research-stable-earlyabort
commit: ef72fc2531b5ccc99d86b4212b02b09378b9ffe7
pr: none
---

# Spin pilot catches a stuck chain and an impractical burn

[Claim](../claims/X-verifier-early-abort.md) · [Pilot rules and commands](https://github.com/jjoshua2/verifier/blob/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/SPIN_DIAGNOSTICS.md) · [Reproduction and data](https://github.com/jjoshua2/verifier/tree/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/experiments/spin_watch)

The opt-in 2.7.0rc1 prototype descends from 4014328 through the existing 2.6.1 and 2.6.2 releases. The [tested runtime](https://github.com/jjoshua2/verifier/commit/b887ac24e86d1f7599ae70bd3965151732e5af61) has source SHA-256 `d8507d5afa791d00cafc69844172776421472813244d5a1faa3a7c4d1c4af3c6`. The [bundled 2.6.2 and QMBL v1.14.3 pins](../VERIFICATION.md) stay unchanged. No entry or record changes.

## Results

- **Honeycomb 98.** I ran the archived C state with 256 × 16 PT, host chunk 256, seed 1, an 8 h cap and 8192 requested draws. The first sweep warned. The [first pilot](https://github.com/jjoshua2/verifier/blob/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/experiments/spin_watch/honeycomb/watch.json) projected 78.36 h of burn and stopped after 282.89 s. The [revised pilot under load](https://github.com/jjoshua2/verifier/blob/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/experiments/spin_watch/honeycomb/revised-watch.json) projected 87.75 h and stopped after 322.53 s. Both stopped on sweep four with byte-identical checkpoints. Reloading under seed 2 moved all 256 physical chains in one sweep. The [historical failure](2026-12-28-X-j1j2-sq144-frust-044-046-Hubbard.md) took 36,698.3 s. All these runs had zero production samples and no estimate.
- **Square 196.** I replayed the [two and refit states](https://github.com/jjoshua2/open-problems/tree/742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe/research/x-j1j2-sq196-frust/runs) with POLY = 0.85, seeds 11 and 22, 16 stored and 16 random chains × 200 draws. On two/22, random chain 26 held the **same configuration for 114 draws**. Its host energy was −5866.367/site, its measured dressed energy −7.214986/site. That chain inflated its group's SE. Ties made both final Hill fits undefined. The spike rule fired in the first replayed block at 512 of 6400 samples. A streaming producer could avoid 92% of production draws. The solver returned the full array, so this was prefix replay with no measured time saving on square.
- **No energy claim.** The full two/22 mean was −0.596640 ± 0.119778 with variance/N 155.716. Two/11 gave −0.477068 ± 0.000063 and final Hill 1.83 / 1.88. Refit/11 and /22 gave −0.476942 ± 0.000093 and −0.476922 ± 0.000074. Neither refit seed stalled this way, but both tail fits on each were below 2 at completion. These chain SEs are unreliable.
- **Likely mechanism.** At draw 1 the [9604-exchange check](https://github.com/jjoshua2/verifier/blob/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/experiments/spin_watch/exchanges.json) gave conditional move probability 7.20 × 10⁻⁷ with the solver's staged acceptance and 0.4843 with a single full-ratio test on the same proposal distribution. At draw 151 the probabilities were 0.0923 and 0.1009. Fast determinant updates also showed numerical error near the singular host. This finding concerns the archived solver and gives no estimate of a speedup in NetKet.

## What to use

On the fork only, `op_verify.py score --early-abort --abort-report pilot.json` enables the pilot. Every such run, custom start and checkpoint restart is a screen, even if it survives. An abort yields a checkpoint and no estimate. For passive observation use `--abort-report` alone on score or `run_pair.py --spin-diagnostics` with fresh, preselected seeds. The runtime keeps all draws and the existing failure checks. The index launcher does not expose these candidate flags.

**Why Hill only warns.** Eight of ten square 100 and honeycomb comparison traces briefly crossed below 2. None hit the hard rules. Neither did 200 Gaussian trials, half with strong autocorrelation. In [100 independent bounded trials](https://github.com/jjoshua2/verifier/blob/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7/experiments/spin_watch/stress.json) with a rare +3 event, the original single-spike rule stopped 63. The current rule warns on all 63 but requires four consecutive extremes on one side of the median in the same chain to abort. It stopped zero of those trials and still caught square 196 in block 1. Even valid events can be correlated. A completed pilot can still have infinite variance.

**Tests.** The focused suite passed 166 tests. A full TFIsing pair at seeds 134/135 with 4096 sweeps and 65,536 samples each gave identical estimates, gates and pair summary on 2.6.2 and the passive candidate. An initial broader run lacked h5py and the square 16 CLI test exhausted its six-minute cap in burn-in. With the pinned dependency installed and only the test allowance increased to twelve minutes, all three CLI, combination and MPS regression checks passed. The CLI now asserts both work counts. The two J1J2 first-sampler runs also matched the earlier observed cards on all energy and gate fields. The combiner correctly refused a pair with two first samplers.

**Worth testing next.** Try a small state-independent mixture of full-ratio proposals in the solver with fresh determinant reconstruction. Compare mixing per CPU second and numerical stability on new seeds. A tiny floor under the Lanczos factor is unlikely to fix this particular trap, where that factor exceeded 620,000. The archived measure_poly.py also resets tw[6] to zero. Keep warnings advisory, avoid selecting seeds after a screen, and use the pinned verifier for claims.

## Candidate tag

The remote branch is available at [ef72fc2531b5ccc99d86b4212b02b09378b9ffe7](https://github.com/jjoshua2/verifier/commit/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7). The annotated tag is in this [verified Git bundle](../audit/verifier-early-abort/research-stable-2.7.0rc1.bundle), SHA-256 `87806a214fa75ac7de98af6454e30542780563f93464fb87d1a6699950b45fee`. The connection supports branch updates only. No remote tag or release was published. To import into a verifier clone containing 9d3ac17, set INDEX to the absolute path of this index worktree.

```sh
tag=research-stable-2.7.0rc1
bundle="$INDEX/audit/verifier-early-abort/$tag.bundle"
git bundle verify "$bundle"
git fetch "$bundle" "refs/tags/$tag:refs/tags/$tag"
git rev-parse "$tag^{commit}"
```
