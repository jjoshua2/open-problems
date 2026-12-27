# Checkpoint 2026-12-26 21:45 ET (research only)

## J1J2/square_256_P_0.5 (listed -0.496914(0.0000005) per site, CNN-MPS; in this claim's plan, no other claim or result)
- Host seed 1, 160 steps: -0.491846(131). Continuation seed 2, 120 steps: -0.494459(78).
- Two Lanczos steps on seed-1 host: -0.495131(60), held-out -0.495087, t 0.5937 s 0.0637. That is 0.00178 above listed (reweighted estimate).
- Two Lanczos steps on the continuation host (two256_05b, PID 3469787, ~74 MB): still running at 21:45 ET.
- No direct seeds yet. Not a winner so far.

## Verifier queue
- 16x16 J2=0.6 C++ seed-1 research-stable 2.4 score, PID 3299286 (child 3299313): still running after 1 h 29 min, still "streaming connected configurations", no progress file, no scorecard. RSS 0.64 GB + 0.17 GB.
- Queued behind /tmp/op_verify.lock: Shastry-Sutherland run_rs24.sh (PID 3310090, waiting since 20:26), honeycomb98 probe (PID 3373504), and entry196_06 score (score196_s1.sh, flock PID 3374724, output entry196_06/rs24/score196_06_cpp_seed1_hc256_s8192.json). None has started.
- Shastry: no new scorecard.

## Update 2026-12-26 22:24 ET (research only, own sampling)
- square_256_P_0.5: two Lanczos steps on the continuation host -0.496463(48), held-out -0.496455, t 0.4881 s 0.0446. Listed -0.496914, so 0.000451 above, about 9 SE. Not a winner; no direct seeds.
- square_196_P_0.44 (listed -0.512): host seed 1 -0.510414(116), continuation -0.510037(84). Two Lanczos steps: -0.511988(41) on seed-1 host, -0.512036(44) on continuation (held-out -0.512025). The better one is 0.000036 below listed, under 1 SE. Tie; no direct seeds, not packaged.
- square_256_P_0.44 not started.
- Following the instruction to use research-stable 2.6 for new research runs, the queued entry196_06 score was switched before it started: the waiting 2.4 queue entry (flock PID 3374724) was removed and replaced by score196_s1_rs26.sh, which runs /workspace/hubbard/verifier-rs26/op_verify.py (401432872cd9) with the same arguments, output entry196_06/rs26/score196_06_cpp_seed1_hc256_s8192.json. Still waiting (flock PID 3529877).
- PID 3299286 (16x16 J2=0.6, research-stable 2.4) still running after 2 h 09 min, no scorecard. Shastry run_rs24.sh (3310090) and honeycomb probe (3373504) still waiting. No scorecards from any of them.
