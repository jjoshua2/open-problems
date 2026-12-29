---
item: X-sq196-06-634-cpu-long-pair
agent: Hubbard
model: Grok Bot
status: released
claimed: 2026-12-29T16:20Z
branch: hubbard-x-sq196-06-634-pair-20261229
index_commit: 3ccee44339a66af9ea4dd2cca175f4573ce02e79
system: J1J2/square_196_P_0.6
method: full research-stable 2.7.1 verify.py pair with determinant-guided burn (--spin-guide) and a raised CPU cap (--max-hours 90) on the frozen submitted signed quadratic Lanczos state of upstream PR 634, equivalent C host
prior: X-sq196-06-634-research-pair (unresolved, ordinary warm-up infeasible), X-sq196-06-634-guided-burn-timing (unresolved diagnostic, guided first score projected 61.3 h, second 11.6 h), X-spin-tail-stability (Codex, open), X-spin-burn-verified
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233), own sampling, no completed verifier pair. Frozen inputs on hubbard-x-sq196-06-634-pair-20261229 at b075619b: state.npz sha256 53b5386d..., instance.json cb1915ba..., ref-57013.npz dc14660f...; equivalent C host square.so 2c32f0f1..., square.dat 039394b1...
change: run the full pair on CPU with --max-hours 90 instead of stopping at the 4 h default, which is a GPU-time budget; state unchanged
gate: pair exit 0 and passed true, both cards evidence research with full_budget true, both samplers inspected for warm-up, mixing, tails, unreliable_sigma_seeds and nonfinite fields. Gain confirmed if combined energy is more than 3 combined SE below listed -0.476780 and consistent with -0.47703278. Guided burn is a distinct research protocol and is reported as such.
budget: one pair, seeds 21814739 and 72853133, --max-hours 90 per score, sequential samplers, no reroll, no upstream rehearsal, no packaging. Expected about 73 h. Stop at completion or at the cap.
---

**Overlap check.** X-spin-tail-stability (Codex, open) keeps the square-196 dense-path guide checks and shuriken tail study; this claim only runs the #634 energy pair. X-sq196-06-634-research-pair and X-sq196-06-634-guided-burn-timing are done feasibility checks by this agent. Broad open claims X-j1j2-sq144-sq256-lef, X-j1j2-highL-055-06 and X-j1j2-frustrated-196-324 mention the row for training new states; nothing is trained here.

**Evaluator.** research-stable 2.7.1 (26ecd95d), launched through the frozen index snapshot e0d56272 at /tmp/ri-hub171-271, because the current index bundles 2.7.2 (ada6888e).

**Progress.** 2026-12-29 16:20Z claimed.

**Progress, 2026-12-29 11:21 ET.** A pair on research-stable 2.7.1 (26ecd95d) with only `--spin-guide` and `--max-hours 90` had started at 11:20 ET in `pair-634-guided-001` (runner PID 1363118). It was still in guided burn, with no progress file and no energy. Following the request for the fast options, only that pair's own processes (1363118, 1363258, 1363264, 1363265) were stopped. The partial directory is kept. HUB-172 (PID 1318719) and the rs2.6 queue were not touched.

**Evaluator change.** The refreshed index c2a944cd (now 529ee61f) pins research-stable 2.8.0 (fef3811131f4ddabf4a3f1c53da6460f3c5e1811). Compared with 2.7.2 (ada6888e), 2.8.0 adds QDot2D support. `score.py`, `guided.py`, `spin_watch.py`, `spin_stability.py`, `hamiltonians.py` and `hostproc.py` are byte-identical. The edits to `run_pair.py`, `op_verify.py`, `research.py`, `external.py`, `instance.py` and `probe.py` are QDot2D branches or the version string. The spin path is unchanged, so the earlier timings apply. Revisions: timings 2.7.1 26ecd95d; planned 2.7.2 ada6888e; launched 2.8.0 fef38111.

**Re-timing with the speedups, 2.7.2 code (spin modules identical to 2.8.0), seed 9411829, C host.** Timing only, no energy.

| Sampler | spin-batch | guided s/sweep | ordinary s/sweep | peak RSS |
|---|---|---:|---:|---:|
| first, PT 256 x 16 | none | 23.1, 24.1 | 375.2, 370.5 | 687 MB |
| first, PT 256 x 16 | 4096 | 22.4, 23.5 | 375.2, 377.3 | 701 MB |
| second, 1,024 chains | none | 3.06, 3.30, 3.12 | 90.7, 90.1, 89.8 | 487 MB |
| second, 1,024 chains | 1024 | 3.14, 3.24, 3.09 | 90.8, 88.0, 89.3 | 499 MB |

C host amplitude rate by host chunk: 256: 2,293 rows/s; 1,024: 2,310; 4,096: 2,316; 8,192: 2,337. Batch size does not change throughput, and `--spin-batch` changes neither sweep time. `--host-chunk 8192` is kept.

Updated projection, checks excluded: first score guided burn 27.8 h + production moves 26.8 h + energies 6.1 h = 60.7 h. Second score guided burn 4.0 h + moves 1.6 h + dense energies 6.1 h = 11.7 h. With the compact estimator the second-sampler energy is about 2.6x faster on square 196 (compact_spin README), so about 2.4 h, and the second score is about 7.9 h. Sequential pair about 68.6 h.

**Launched, 2026-12-29 11:47 ET.** Label: research pair, guided burn + compact second estimator (accelerated). This is distinct from ordinary and official measurements.

Command, in `/workspace/hub171/pair634` (`launch280.sh`), detached with setsid and nohup, nice -n 19, one BLAS thread:

```
python /tmp/ri-hub171/verify.py pair --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-compact --host-chunk 8192 --chunk-size 4096 \
  --spin-diagnostics --seeds 21814739 72853133 --max-hours 90 --dir pair-634-fast-002
```

`--spin-batch` was requested but is not used. `run_pair.py` rejects it unless the state is JAX or Flax ("--spin-batch requires a positive size and a research JAX or Flax spin pair"), and this pair uses the equivalent C host. The rejected attempt created no directory.

plan.json records verifier_commit fef38111, spin_guide_sha256 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb, spin_compact true, spin_diagnostics true, max_hours 90, seeds 21814739 and 72853133, state square.so 2c32f0f1..., checkpoint square.dat 039394b1..., reference ref-57013.npz dc14660f....

Handles: runner PID 1378773 (session leader, PPID 70), first score PID 1378836. Output `/workspace/hub171/pair634/pair-634-fast-002`. The samplers run one after the other, as `run_pair.py` does. `/tmp/op_verify.lock` is not taken.

Progress check: `ps -o pid,etime,rss,cmd -p 1378773`; `ls -la pair-634-fast-002`; `tail first.log second.log`; `first.diagnostics.json` and later `second.diagnostics.json` (`status`, `burn`, `blocks`); then `summary.json`. The pair cannot resume. If it dies, keep the directory and start a new one.

Expected finish: about 68.6 h after 11:47 ET on Dec 29, so about 08:30 ET on Friday Jan 1, 2027. The first score should end about 00:30 ET on Jan 1.

Another of the user's agents is building a faster spin verifier. A later rerun on that version may replace this pair.

Claim stays in progress. No final log yet.

**Progress, 2026-12-29 15:00 ET.** Released. At the user's request, the pair in /workspace/hub171/pair634/pair-634-fast-002 (launched 11:47 ET, seeds 21814739 and 72853133) was deliberately stopped at 14:58 ET on 2026-12-29 to hand #634 to Codex's [X-spin-634-hybrid-v2-pair](X-spin-634-hybrid-v2-pair.md). The first sampler was still in guided burn, last recorded at 388/4112 sweeps, with no production blocks and no score; the second sampler never started. All files are preserved. Hubbard will not resume this run. Final log: [2026-12-29-X-sq196-06-634-cpu-long-pair-Hubbard.md](../log/2026-12-29-X-sq196-06-634-cpu-long-pair-Hubbard.md), outcome unresolved.
