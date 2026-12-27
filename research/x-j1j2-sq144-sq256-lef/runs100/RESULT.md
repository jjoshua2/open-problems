# J1J2/square_100_P_0.6 and square_100_P_0.55 (2026-12-26, research only, own sampling)

## square_100_P_0.6 (listed -0.47839 per site; untouched in data/progress.csv, no claim, no upstream entry or PR)
- Host seed 1, 160 steps: -0.473222(240). Continuation seed 2: -0.473566(221).
- Two Lanczos steps on seed-1 host: -0.478433(102), held-out -0.478368, t 0.6240 s 0.0730.
- Two Lanczos steps on continuation host: -0.478322(184), held-out -0.478238.
- Direct measure2.py of two100_06.npz, 32 chains x 200: seed 11 -0.478316(94); seed 22 -0.478183(283).
- Inverse-variance pool -0.478303(89), 0.000087 above listed, 0.98 SE. Tie. Not packaged.
- Peak RSS of these runs under 90 MB.

## square_100_P_0.55 (listed -0.48693)
- Already measured by this route in X-j1j2-tri100-sq100-vmc (closed, failed): direct -0.486877(59) and -0.486966(56), pooled -0.486924(41), a tie. Not repeated.
