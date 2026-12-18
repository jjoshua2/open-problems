# Amendment before sampling: 17+9 is not closed-shell; test 37+13 at N=50

17 electrons do not fill a closed shell (shells 1,5,9,13,21,25,29,37,45),
so the locked 17+9 cell cannot be sampled. Replacement untouched cell:
37+13 at rs=22 (zeta=0.48), same checkpoint family as archived 25+25
control (M=-5.94, A=-35.01) and 45+5 (zeta=0.8, dM=-23.36, dA=+26.50).
Note dA/zeta^4 at N=50 from 45+5 is 64.7, not 28.8 as at N=26:
coefficient is size-dependent; the zeta^4 form is what is tested.

LOCKED: dA = 64.7*zeta^4 = +3.44; dM = -36.5*zeta^2 = -8.41
(linear-zeta^2 motion from the single N=50 point).
Absolute: M=-14.35, A=-31.57. Falsification: dA outside [0,+7] or
dM outside [-13,-4] rejects the scaling form at N=50.
