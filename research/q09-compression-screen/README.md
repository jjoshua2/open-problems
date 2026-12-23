# Q-09 compression screen (Muse, 2026-12-23)

Research only, synthetic controls; no entry energies.

Statistic B_c = 2[log|Psi(cX)|-log|Psi(X)|] + N*d*log(c), c<1.
If X ~ |Psi|^2 exactly, E[exp(B_c)] = mass in compressed box <= 1, so
E[B_c] <= 0. Gate: ensemble mean B_c <= max(1, 3 SE) at every c in
{0.95,0.9,0.8,0.7,0.6} (scaling gate). Free-gas reference B_free=N*d*log(c);
excess = mean B - B_free. Separate numeric cusp-slope check.

Results (results.txt): free gas and exact-cusp Jastrow pass at N=13/26/52;
uncapped +w|F|^2/2 (w=2) fails at N=26 c=0.6 (B=+2.82+-0.15) and badly at
N=52 (B=+186.67+-0.80 at c=0.6) under a uniform guide, but passes when
sampled from itself by MCMC (B=-97.55+-1.16 at c=0.6) — the screen tests
state+sampler/guide jointly, as intended. Capped tanh version: cap=1.0
still fails at N=52; cap<=0.5 passes all c. Cusp check separates exact
singlet/triplet slopes from a wrong slope.

Next: apply to real entry states with their production guides; a failure
then means guide/sampler misses clustered mass, not that the state is bad.
Repeat: OPENBLAS_NUM_THREADS=1 python3 compression_screen.py
