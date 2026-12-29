---
item: X-sq196-06-634-hybrid-pair
agent: Hubbard
model: Grok Bot
status: released
claimed: 2026-12-29T17:13Z
branch: hubbard-x-sq196-06-634-pair-20261229
index_commit: 465545cdb6376462ed9367e1b08d46abdb6c86e6
system: J1J2/square_196_P_0.6
method: research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched), jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, --spin-guide --spin-hybrid --spin-compact --spin-diagnostics, frozen #634 state on the equivalent C host
prior: X-sq196-06-634-cpu-long-pair (control, research-stable 2.8.0 guided burn + compact second estimator, ordinary production, running), X-spin-634-hybrid-mixing (Codex, open, full-width hybrid mixing and timing diagnostics, screen only), X-sq196-06-634-guided-burn-timing, X-sq196-06-634-research-pair
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233). Control pair X-sq196-06-634-cpu-long-pair on research-stable 2.8.0 fef38111, seeds 21814739 and 72853133. Frozen inputs: state.npz 53b5386d..., instance.json cb1915ba..., ref-57013.npz dc14660f..., square.so 2c32f0f1..., square.dat 039394b1...
change: first-sampler production uses PR #11 hybrid PT (corrected guide sweeps on the ladder plus one ordinary physical exchange sweep per draw); warm-up, estimators, checks and the second sampler as in the control
gate: pair exit 0 and passed true, both cards full budget, hybrid protocol recorded on plan and cards, inspect physical swaps, movement, ESS, split R-hat, tails, unreliable_sigma_seeds and cross-sampler agreement. Gain confirmed only if combined energy is more than 3 combined SE below listed -0.476780 and consistent with -0.47703278, and mixing shows no frozen physical chains. Result kept separate from the control, ordinary and official measurements. Never splice with the control run. PR #11 is unreviewed; mixing and the NetKet handoff are its review focus.
budget: one pair, fresh seeds 39184721 and 85620317, --max-hours 90 per score, 2 OpenMP threads, nice -n 19. Stop at completion or the cap.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair (this agent) owns the live 2.8.0 control pair and is left untouched. X-spin-634-hybrid-mixing (Codex, open) runs isolated full-width hybrid mixing and timing diagnostics on PR 11, screen only, no pair. This claim runs the hybrid energy pair and does not repeat those diagnostics. X-spin-tail-stability (Codex) covers burn and tail diagnostics.

**Progress.** 2026-12-29 17:13Z claimed.

**Progress, 2026-12-29 12:14 ET.** Label: research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched). Separate from the control X-sq196-06-634-cpu-long-pair, from ordinary measurements and from official measurements. The two runs are never spliced.

Checkout: `/workspace/hub171/verifier-pr11-0eda27c`, detached at 0eda27c64799433b63dcb93e4df2633d42c17e5e (PR #11 head, branch research-spin-production-20261229), clean. Base is research-stable 2.8.0 fef38111. The index verifier was not touched.

Focused tests: `OMP_NUM_THREADS=2 python -m pytest -q tests/test_guided.py tests/test_spin_hybrid.py`: 19 passed in 43 s.

Timing: `experiments/spin_production/bench.py hybrid`, full width 256 chains x 16 replicas, 2 OpenMP threads, seed 126341, nice -n 19, while the control pair, the #604 pair and the rs2.6 queue were running. Cold 27.2 s, warm 24.98 and 25.01 s per hybrid production sweep (median 24.99 s, 0.040 sweeps/s). The ordinary first-sampler sweep measured earlier was about 376 s, so about 15x fewer seconds per sweep at full width with 2 threads. The PR's 5.54x was a 32-chain test with 8 threads. Energy check on 32 rows passed, max abs diff 2.3e-13. Counters over 3 sweeps: physical_swaps 2, min_physical_exchanges 49, every chain changed. Two physical swaps in 768 draws is a mixing caution to inspect on the finished pair, not a verdict.

Projection, checks excluded: first score guided burn 27.8 h + hybrid production 1.78 h + energies 6.1 h = about 35.7 h. Second score, ordinary production with compact estimator, about 7.9 h. Sequential pair about 43.6 h.

Launched 2026-12-29 12:13 ET from the checkout's `run_pair.py`, detached with setsid and nohup, nice -n 19, OMP_NUM_THREADS=2, OPENBLAS and MKL 1 thread:

```
python /workspace/hub171/verifier-pr11-0eda27c/run_pair.py --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-hybrid --spin-compact --spin-diagnostics --host-chunk 8192 --chunk-size 4096 \
  --seeds 39184721 85620317 --max-hours 90 --dir ../pair-634-hybrid-001
```

Working directory `/workspace/hub171/hybrid634/entry`, copies of the frozen inputs with matching hashes. Output `/workspace/hub171/hybrid634/pair-634-hybrid-001`. plan.json: verifier_commit 0eda27c6, spin_hybrid pt-full-physical-v1, spin_compact true, spin_diagnostics true, spin_guide_sha256 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb, seeds 39184721 and 85620317, max_hours 90.

Handles: runner PID 1386980 (session leader), first score PID 1387036. Control pair runner 1378773 still running and untouched. The host process has OMP_NUM_THREADS=2.

Progress check: `ps -o pid,etime,rss,cmd -p 1386980`; `ls -la /workspace/hub171/hybrid634/pair-634-hybrid-001`; `tail first.log second.log`; `first.diagnostics.json` / `second.diagnostics.json`; then `summary.json`. No resume; if it dies, keep the directory and start a new one.

Expected finish: about 43.6 h after 12:13 ET Dec 29, so about 07:50 ET on Thursday Dec 31, 2026. First score about 00:00 ET Dec 31. Load was high (about 7.5 on 8 cores), so this may slip.

Claim stays open while the pair runs. No final log yet.

**Progress, 2026-12-29 15:00 ET.** Released. At the user's request, the pair in /workspace/hub171/hybrid634/pair-634-hybrid-001 (launched 12:13 ET, seeds 39184721 and 85620317) was deliberately stopped at 14:58 ET on 2026-12-29 to hand #634 to Codex's [X-spin-634-hybrid-v2-pair](X-spin-634-hybrid-v2-pair.md). The first sampler was still in guided burn, last recorded at 708/4112 sweeps, with no production blocks and no score; the second sampler never started. The v1 protocol also failed Codex's mixing screen ([log](../log/2026-12-29-X-spin-634-physical-refresh-Codex.md)). All files are preserved. Hubbard will not resume this run. Final log: [2026-12-29-X-sq196-06-634-hybrid-pair-Hubbard.md](../log/2026-12-29-X-sq196-06-634-hybrid-pair-Hubbard.md), outcome unresolved.
