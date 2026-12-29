# sc_27 rs 2 timing before the full pair (screen / timing only)

- First sampler, research 2.9.1 (0cc96966), seed 27212001, 1024-sample budget, 128 chains:
  burn-in 2000 moves in 540.6 s; 4096 samples at 906.7 s; process 1068 s (15:48:32-16:06:20 ET).
  0.09841495(26e-6) Ha/e, status fail (short budget, log|psi| R-hat 1.094). Screen only.
  Projection to 65,536 samples: 540.6 + 16 x (906.7 - 540.6) = 6398 s, plus ~160 s setup/checks
  and residuals -> about 1.85 h.
- Second sampler, seed 27212003, 1024-sample budget, cap 2 h, started 16:09:05 ET.
  Still in burn-in. The second sampler needs at least 54,000 one-electron burn moves (20 N x N).
  py-spy stack samples showed the RNG key changing once per 50-move burn window:
  13.48 s per window (sd 0.59 s, 29 windows, low-overhead scan) = 0.270 s per move.
  Projected burn 54,000 x 0.270 s = 14,555 s = 4.04 h, so the 2 h cap would have ended it in burn-in.
  Stopped at 16:53:48 ET to free cores for the pair. No energy produced.
  Production projection: 13,824 moves x 0.270 s = 3,726 s, plus local energies.
  First-sampler energies cost ~0.032 s/sample (revrev); second uses fdpsi, ~2.5x slower on sc_7,
  ~5,300 s. Production ~2.5 h. Total second sampler ~6.6 h, allow up to ~8 h.
- Pair launched with --max-hours 12 per sampler.
