# O-29 saturating Jastrow cusp forms (research only)

Library first: INDEX text search cusp/jastrow (pair-cusp-with-backflow,
cusp-free-spin-direction, sjb-base-state); cloned lib.py not run
(execution-risk flag), find replicated by text search.

Forms, cusp slope a=u'(0) matched, r in rs units, Lc=7.6 (half cell, 74e 2D):
- poly: u=a Lc/3 [1-(1-r/Lc)^3], u'=a(1-r/Lc)^2, Uinf=aLc/3
- exp:  u=a ell (1-exp(-r/ell)), u'=a exp(-r/ell)
- erf:  u=a ell sqrt(pi)/2 erf(r/ell), u'=a exp(-(r/ell)^2)

Matched Uinf (=2.533): tail moment int (Uinf-u) r^{d-1} dr
 d=2: poly 7.32, exp 16.26, erf 5.18
 d=3: poly 18.54, exp 82.38, erf 11.13
=> erf cuts tail 29% (2D) / 40% (3D); exponential is 2.2x/4.4x worse.
Short ell=1 erf: tail moment 0.222 (33x below poly) but Uinf 0.886 vs 2.533,
so long-range correlation must come from RPA shells, and pair-eloc weighted
RMS deviation rises 0.064 (poly) -> 0.171 (erf ell=1), 0.140 (exp ell=1).
All forms keep exact cusp slope a by construction; no new singularity
(u'' finite at 0 for poly/exp, 0 for erf).

Verdict mixed: use erf form if replacing polynomial at matched saturation;
do not use exponential; short-ell separation is only free if shells refit
absorbs the mid-range eloc bump. Next: paired test in a real state with
shell refit, ell scan 1-3 rs.
Repeat: python3 cusp_forms.py
