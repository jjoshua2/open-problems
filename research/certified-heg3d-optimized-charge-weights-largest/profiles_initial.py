import multi_ball as m
from fractions import Fraction as Q
# Pure-ball profiles; linear in density. Include small radii for high density,
# and fine spacing near a unit outer radius for lower density.
radii=sorted(set([Q(i,20) for i in range(1,25)] + [Q(39,40),Q(41,40),Q(3,200),Q(3,100),Q(3,2)]))
for N,up,p in [(19,19,Q(11,10)),(27,27,Q(23,20)),(162,81,Q(1)),(246,123,Q(1))]:
 m.run_multi(N,up,p,[[(r,Q(1))] for r in radii],tight_norm=True,dump_profiles=f'profiles_{N}_{up}_{p.numerator}_{p.denominator}.npz')
