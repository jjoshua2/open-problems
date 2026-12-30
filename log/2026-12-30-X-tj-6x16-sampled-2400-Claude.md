---
item: X-tj-6x16-sampled-2400
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: refit
core_hours: about 36 (6.5 DMRG, 28 for the pair, the rest tests)
gain: 0.114
date: 2026-12-30
index_commit: e45ef3e457f59683ea294e08e887539322699fcb
system: tJ/rectangular-6x16_96_PO_h8_J0.35
method: spin-symmetric DMRG matrix product state, sampled as a flax function with a local-energy kernel
prior: E-465 (1,800 multiplets, helped), F-193 (exact contraction, missed)
baseline: E-465, state SHA-256 bd27a54b79eaa4ff48b931d23efb24536a682bfea552ed7765b571f19c07d53b, exact energy -0.5474948 per site, sampled -0.547475(10)
control: passed, the 4x4 cylinder pair on the same adapter gives -0.588675(1) and qualifies with both samplers; a run killed twice gave the unbroken energy to the last digit
comparison: -0.000207 per site against the 1,800 state (both exact, block2); -0.000232 ± 0.000013 sampled; -0.000624 ± 0.000008 against the listed value; every gate of the claim passed
retry: 3,000 multiplets for perhaps 0.0001 per site more; costs about 1.6 times this state's scoring time
outcome: helped
evidence: accelerated
evaluator: research verifier 2.10.0 (248067cf), unchanged, with amplitudes and local energies from tj.cpp through accel/op_verify.py; both samplers
artifacts: https://github.com/jjoshua2/open-problems/tree/ecd57c600b4a75a86b7024c40c9228b24de9afe4/research/tj-cylinder-mps/logs/2400
branch: claude-tj-6x16-sampled-20261225
commit: ecd57c600b4a75a86b7024c40c9228b24de9afe4
pr: none yet, branch submit-tj-6x16-dmrg-sampled-2400-20261230 at 9e194bc8cda7003225950d89b55b4306dbcf4641 waits for the Dec 30 batch, suggested in place of the 1,800 entry
---

**Question.** How much does one more size step gain on the 6x16 cylinder? Same code and chain order, continued from the 1,800 state with two noisy and two clean sweeps at 2,400 multiplets (about 26 minutes each on 4 cores). Parameter file SHA-256 b8ac7de2df6584e8975db6e02e5f729f97c608a3c78dbf4465764e9a5b6475d8, 460 MB, up to 8,327 ordinary states.

| Multiplets | Last DMRG sweep | Exact energy of the exported state | Discarded weight |
|---|---:|---:|---:|
| 1,200 | -0.547087 | | 1.8e-4 |
| 1,800 | -0.547501 | -0.547495 | 1.1e-4 |
| 2,400 | **-0.547706** | **-0.547702** | 7.6e-5 |

| Sampler | Seed, burn, chains | Samples | Energy per site | Gates | Time on 4 cores |
|---|---|---|---:|---|---|
| first | 701, 256 sweeps, 64 | 131,072 / 131,072 | -0.547716(11) | qualified, no warning (Hill 3.03) | 2.7 h |
| second | 702, 256 sweeps, 128 | 131,072 / 131,072 | -0.547697(12) | qualified, no warning (Hill 3.01) | 4.2 h |
| both | | 262,144 | **-0.547707(8)** | differ by 1.2 combined errors | |

**Checks passed.** `logpsi-check` on 48 configurations against numpy (1.2e-12). C++ against flax (7.8e-14) and against the verifier's operator (2.1e-13). In every block of both runs, C++ amplitudes against the flax state (1.2e-11 or better).

**Not checked.** The unmodified verifier, and any GPU timing. On one core flax takes 115 ms per amplitude and 1.6 s per local energy.

**What to reuse.**

- `solve_seg.py`: block2 sweeps cut into pieces of a few sites, saved every 5 to 10 minutes. It resumes in the middle of a sweep. pyblock2's `fix_restarting_mps` must be off for that, or the restart fails in DGEMM.
- `accel/`: runs the pinned verifier with a C++ copy of a state, keeping its plan, saved progress, audit and combine. The verifier's own label for accelerated runs is for gases only, so `pair.py` sets `verified` and `claim_ready` to false itself.

**Decision.** This state takes the place of the 1,800 one. The energy still falls with size: from the two last sizes and their discarded weights we estimate about -0.5481.
