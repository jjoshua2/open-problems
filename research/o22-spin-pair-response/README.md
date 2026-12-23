# O-22 spin-resolved conditional pair response (research only)

Screened oscillator (vertex closure, continuum) reproduced: 45P/22 and 50B/22
match WAVES.md screened M/A/I to 0.1 µHa/e. Its absolute M/A miss is split by
pair channel, w_like=(1+ζ²)/2, w_unlike=(1-ζ²)/2:

  ΔM = I · w_unlike · 1.25 · (rs/22)²
  ΔA = I · (w_like·1.75 + w_unlike·0.25) · (rs/22)²

Motion correction lives only in the unlike channel (pairs that can approach,
cusp channel); amplitude correction is mostly like-spin (exchange hole
g_uu(0)=0: oscillator pair term acts where no like pairs are). Coefficients are
eighths at rs=22, fixed there; quadratic density scaling fixed by 37P/10 ΔA.
Constant coefficients are falsified at rs=10 (ΔA/I 0.34 vs 1.79 at rs=22).

Results (µHa/e): 45P22 pred M -42.0 A 5.2 (meas -43.44±2.89, 9.09±4.58);
50B22 pred -6.1, -37.7 (meas -5.94±2.21, -35.01±2.78); 37P10 pred A -50.7
(meas -50.23±6.13), M -130.0 vs -104.20±12.67 (finite-cell S0 not in continuum).
Spin-sweep tension: predicted ΔM -28.8, ΔA +34.5 for ζ0→24/26 at rs22 vs
measured -35.11±3.85, +20.90±4.26 (different base state; ΔA off ~3σ).

Locked predictions (spectral corners, continuum): rs15 ζ0 M-40.6 A-62.7 I86.3;
ζ1 M-72.3 A-26.7 I87.2; rs30 ζ0 M15.0 A-15.1 I35.3; ζ1 M-27.2 A35.9 I35.5.
Kill: fresh spectral-corner M/A outside ±2 SE of these, or ΔA/I not ∝rs².

Run: python3 response.py (needs osc.py, scipy).
