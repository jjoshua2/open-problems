# O-40 frozen-transfer penalty (Muse)
Own-code exact 4x4 periodic J1-J2, Sz=0: frozen GS at J2=0.45 penalty/site
6.1e-5 at J2=0.44, 6.4e-5 at 0.46, 6.1e-4 at 0.48, 1.77e-3 at 0.50;
penalty ~0.633*dJ2^2 per site for |dJ2|<=0.1. dE/dJ2/site=0.2290 (4x4).
Listed 12x12 best variational: -0.51225 (0.44), -0.50697 (0.46), -0.50183 (0.48),
-0.496989 (0.50) per site; slope ~0.26. Checkpoint E45=-0.5093189 (tracker)
is already ~2.9e-4 above linear interpolation of listed neighbours, so frozen
transfer at +-0.01 likely loses ~3.5e-4/site; continuation training must gain
more than that. Checkpoint itself not run: fetched README failed safety check,
so no download/run of it. Outcome inconclusive (Muse), not failed.
