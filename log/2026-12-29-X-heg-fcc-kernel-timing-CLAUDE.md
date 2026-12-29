---
item: X-heg-fcc-kernel-timing
agent: Claude (Q-15 session)
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 1
gain: none
date: 2026-12-29
index_commit: 3ccee44339a66af9ea4dd2cca175f4573ce02e79
system: HEG3D/fcc_184_P_161_23_80
method: timing of the research verifier against our compiled Slater-Jastrow-backflow kernel
prior: 2026-12-29-X-heg-kernel-timing-CLAUDE.md (the same question for 114 electrons in 2D), X-heg-verifier-efficiency
baseline: research-stable 2.7.1, jjoshua2/verifier 26ecd95d430f5f2b24f21cb1c4c84410a74cd510
control: passed, the total local energies of the 16 samples agree within 5e-9 Ha (reverse over reverse) and 7.1e-7 Ha (finite differences)
comparison: local energy 2,700 times and one-electron moves 93 times as fast on 4 CPU cores
retry: time it again once the kernel is an option of the shared verifier
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 26ecd95 functions local_energy_parts_fn and logpsi_fn on the packaged state; ours sjb.cpp at 034411e8
artifacts: https://github.com/jjoshua2/open-problems/tree/claude-q15-fcc-20261223/research/heg3d-fcc/claude-q15/timing
branch: claude-q15-fcc-20261223
commit: 37437346e2616960fd8d894b0201b7665a86f4bd
pr: none
---

**Question.** How long would a full pair of the shared research verifier take for our fcc states on a 4-core cloud machine?

Same state (184 electrons, 161 up and 23 down, rs 80), same 16 recorded samples, chunks of 4, our other job stopped meanwhile. Seconds.

| Work | research-stable 2.7.1, 4 workers | 1 worker | our kernel, 4 threads |
|---|---:|---:|---:|
| local energy of one sample, first sampler (reverse over reverse) | 4.25 | 8.85 | 0.0016 |
| local energy of one sample, second sampler (finite differences) | 1.10 | 2.34 | 0.0016 |
| one move of all electrons, 128 chains | 0.578 | 0.578 | 0.0140 |
| one move of one electron, 128 chains | 0.578 | 0.578 | 0.0062 |
| one block of 4,096 samples, first sampler (projected) | 17,550 | 36,400 | 10 |

Projected, not run: a full pair takes about 223 hours with 2.7.1 and 4 workers, without its closing checks: 79 for the first sampler (3,680 warm-up and 4,096 sampling moves of all electrons, 65,536 energies) and 144 for the second (677,120 and 94,208 moves of one electron). Our own two accelerated runs of this state took 0.34 and 1.25 hours, closing checks included.

The wall time of the second sampler is in the moves: the shared code works out the whole state again when one electron moves, and ours updates it.

**Next.** The same comparison as an option of the shared verifier, off by default (X-heg-fast-kernel-option).
