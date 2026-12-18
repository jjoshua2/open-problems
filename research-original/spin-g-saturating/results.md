# Result: saturating g(zeta) PASSES at 29+21

Lock: 88b97f0 (before sampling). Target 29+21 N=50 rs=22 zeta=0.16,
seed 1791200, 24 chains. Deviation disclosed: 80 retained rows instead
of locked 320 (shared-CPU contention made 160/320-row runs time out;
80-row archive protocol used, same seed/construction).
ESS>=0.373, peak<=0.064. Base energy -42349.17 microHa/e.

Measured: M=-7.07+-2.74, A=-33.24+-4.09, I=51.73+-1.45, G=11.42+-6.62.
dA vs 25+25 (A=-35.01): +1.77 (SE ~4.9 incl control).
Predictions: saturating g=81.1/(1+1.5zeta^2): dA=+2.00;
linear-zeta: +5.12; zeta^4*N: +0.04.
Verdict: primary inside falsification band [0,+4.5] and closest point
estimate; not rejected. I spin-insensitive again (51.73 vs 52.12).
Caveat: A sampling SE large, so discrimination vs alternatives is
point-estimate level, not statistical exclusion. N=50 spin-amplitude
response now fit by dA=81.1 zeta^2/(1+1.5 zeta^2) at zeta=0.16,0.48,0.80.
N=26 form differs (g growing), so coefficients are size-dependent;
next theory must derive g0(N), beta(N) from S0/exchange.
