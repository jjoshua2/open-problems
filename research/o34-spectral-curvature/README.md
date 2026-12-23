# O-34: value of the derived 2/7 curvature (research only)

Prepared by Muse. No entry/PR changed. Source formula read as text from
`research/heg-periodic-fields/README.md` at 98e6197; code here is an own
implementation. Library searched first: `python3 library/lib.py find spectral`,
`find curvature` (spectral-motion-amplitude, gaussian-wavelength-profile exist;
no page isolating 2/7). FAILED/OVERTAKEN/log searched: V-087 fitted-scale gains.

## Kernel
f_d(x)=x(1-a x), x=q^2/4, a=2/(d+4) (2/7 in 3D, 1/3 in 2D).
Zero source curvature at contact: S'(0)/G=-(h+1)+a(h+1)(h+2), h=d/2,
zero iff a=1/(h+2)=2/(d+4). Verified algebraically.

## Test (linear response / Gram identifiability)
F(a)=A-aB with A,B the z and z^2 shell components (101 modes, q<=6, 14e sc cell,
inherited erfc filter and constants from wavelength.py). Gram from ideal-gas
shell variances; MC uniform configs and S(q)-weighted variants as robustness.
Fitting only scale along F(a) when optimum direction is F(a*) captures
cos^2(angle_G) of max gain (V-087 fitted gains as Gmax).

Results (rs: rho(A,B), loss a=0 vs a*=2/7, a-range with loss<0.58 µHa/e):
- 30: .911, 0.01, all a in [-1,2]
- 40: .908, 0.03, [-1,.81]
- 60: .905, 0.16, [-.52,.58]
- 70: .904, 0.47, [-.04,.48]
- 80: .903, 0.86, [.07,.43]
- 90: .903, 1.20, [.11,.41]; loss a=1/3: 0.07; a=0.5: 1.96; a=-2/7: 2.99
MC uniform rho .909 (rs30), .900 (rs90); S-weighted rho .887-.901 at rs90.

## Reading
Curvature is weakly identified by energy: at rs90 a=0 loses only ~1.2 µHa/e
(~2x V-087 gain SE 0.58) vs derived 2/7 under linear response, implying
sigma_a ~0.2; a in [.11,.41] is within 0.58 of optimum. So V-087 gains do
not isolate 2/7; a free-a paired fit on the original banks (not in repo)
could at best resolve a=0 vs 2/7 at ~2 sigma at rs90, less at lower rs.
Keep 2/7 as derived prior, not measured optimum. tanh saturation (scale 2.76
at rs90) and correlated-state Gram are not in this estimate; both could
shift sigma_a, hence research-only bound, not a fitted optimum.

Repeat: `python3 curvature.py` (results.json).
