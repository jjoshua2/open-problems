---
item: X-tj-8x8-h1-sampled
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: refit
core_hours: about 45 (15 DMRG, 23 for the pair, the rest tests and two starts that ran out of memory)
gain: 0.003
date: 2026-12-30
index_commit: 071a0d2d874859d156f68e4eab4b96e17f007a3d
system: tJ/square_64_O_h1_J0.333333
method: spin-symmetric DMRG matrix product state with total spin 1/2, sampled as a flax function with a local-energy kernel
prior: E-465 and E-497 (same code on the 6x16 cylinder, helped)
baseline: listed DMRG of 2026 (Cui, Zhao and Weng), -72.979 J in total = -0.38009896 per site, five digits, so known to about 0.000003
control: passed, an open 4x4 cell with one hole gives DMRG's energy exactly when summed over all 102,960 configurations, and a full pair agrees
comparison: exact energy of the state -0.38011487 per site, 0.000016 below the listed value; pair -0.3801103(29), 0.0000113 below it, 3.9 errors; every gate of the claim passed, the first one (0.00001) narrowly
retry: 3,000 multiplets for perhaps 0.00003 per site more, at about 2.5 times the scoring time
outcome: helped
evidence: accelerated
evaluator: research verifier 2.10.0 (248067cf), unchanged, with amplitudes and local energies from tj.cpp through accel/op_verify.py; both samplers
artifacts: https://github.com/jjoshua2/open-problems/tree/f1558df811ef6035f8b5540e5155a1be45e49911/research/tj-cylinder-mps/logs/8x8_h1
branch: claude-tj-6x16-sampled-20261225
commit: f1558df811ef6035f8b5540e5155a1be45e49911
pr: none yet, branch submit-tj-8x8-h1-dmrg-sampled-20261231 at 30b764d1f2349438d64ac42c2614a36e73441772 waits for the Dec 31 batch
---

**Question.** Can a state with total spin 1/2 and 2,000 multiplets pass the listed DMRG value on the open 8x8 lattice with one hole? Yes, by a little.

| Chain order, 300 multiplets | Energy, total |
|---|---:|
| Row by row, back and forth | **-24.2694** |
| Hilbert curve | -24.2667 |
| 4x4 tiles, two kinds | -24.248 |

With 8 holes the Hilbert curve and the tiles won. With one hole the plain snake wins.

| Multiplets | Last two-site sweep, per site | Discarded weight |
|---|---:|---:|
| 600 | -0.379787 | 1.5e-4 |
| 1,200 | -0.380044 | 4.4e-5 |
| 2,000 | -0.380119 | 1.9e-5 |
| 2,002, one site at a time, exported | **-0.380115** (exact) | 1e-16 |

| Sampler | Seed, burn, chains | Samples | Energy per site | Gates | Time on 4 cores |
|---|---|---|---:|---|---|
| first | 801, 256 sweeps, 64 | 131,072 / 131,072 | -0.3801089(42) | qualified, warns about tails (Hill 2.70) | 2.8 h |
| second | 802, 256 sweeps, 128 | 131,072 / 131,072 | -0.3801117(41) | qualified, warns about tails (Hill 2.82) | 2.7 h |
| both | | 262,144 | **-0.3801103(29)** | differ by 0.5 combined errors | |

**Checks passed.** `logpsi-check` on 48 configurations against numpy (2.1e-13). C++ against flax (5e-14) and against the verifier's operator (7.8e-14). In every block of both runs, C++ amplitudes against the flax state (6.9e-13 or better).

**Not checked.** The unmodified verifier, and any GPU timing. The first two starts of the pair, with the same seeds, were killed for lack of memory right after the burn-in. They had no energies, so nothing was discarded.

**What to reuse.**

- `ghost.py`: for any state with nonzero total spin. An extra far spin that couples to nothing makes the whole chain a singlet. Then one-site sweeps and the export drop nothing at a bond. Without it, moving the center to the end cost 0.0005 in total energy, about a third of this row's margin.
- A kernel that uses `lax.map(batch_size=...)` is exported by the verifier with a fixed batch of 512. Its memory is set by its own batch size (here 8, 6 GB; at 32 it needed more than 14 GB). One call always costs 512 local energies.

**Decision.** Entry for the Dec 31 batch. The code is on the research branch; the public copy waits for the yes.
