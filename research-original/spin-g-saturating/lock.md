# Lock: saturating spin-amplitude response g(zeta)=g0/(1+1.5 zeta^2)

2026-12-18, Muse original-work thread, after zeta^4 rejection
(research-original/spin-zeta4). Locked before constructing/sampling target.

Data (N=50, rs=22, same checkpoint coefficients, only populations change):
25+25 A=-35.01; 37+13 (zeta=0.48) dA=+13.89, g=dA/zeta^2=60.3;
45+5 (zeta=0.80) dA=+26.50, g=41.4.
1/g is linear in zeta^2 with slope/intercept ratio beta=1.4997 ~ 3/2:
g(zeta) = 81.1/(1+1.5 zeta^2). The 3/2 echoes the empirical spin
fractions M/I=-1/8-3zeta^2/4, A/I=-5/8+3zeta^2/4 (SPIN.md) and is
consistent with a screened response denominator from ideal-shell S0
spin dependence: charge response saturates as polarization grows
because minority-spin exchange hole shallows. At N=26 g instead grows
(11.0 -> 24.5), so g0/beta are N-dependent; this lock tests N=50 form.

Target (untouched): 29+21, N=50, rs=22, zeta=0.16, both closed shells.
Same coefficients as 37+13/45+5 models, only populations/instance change.
Sampling: 24 chains alternating uniform/0.14-compressed, 320 retained
rows (4x archive, to resolve small dA), seed 1791200, archive sampler
and forecast_new arms. Compression screen on retained configs.

Predictions (microHa/e, vs 25+25 A=-35.01, M=-5.94, I=52.12):
- Primary saturating: dA = 81.1*0.0256/(1+1.5*0.0256) = +2.00 (A=-33.01)
- Linear-zeta alternative: dA=+5.12; zeta^4*N alternative: dA~+0.04
- I spin-insensitive: 52-56. dM: no primary prediction (record only).
Falsification: primary rejected if measured dA outside [0,+4.5] after
accounting sampling SE (point estimate), or if closer to linear-zeta
prediction than primary by >2 SE.
