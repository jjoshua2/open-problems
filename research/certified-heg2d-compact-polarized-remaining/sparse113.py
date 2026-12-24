from multi_old import run_multi
from fractions import Fraction as Q
# Bounded last large size only, guided by completed N37/57/69.
run_multi(113,Q(11,10),list(map(Q,['2.25','2.4','2.55','2.7'])),list(map(Q,['0.8','1','1.1'])),Nup=113)
