import numpy as np, pair
from rot import c3_perm
# reuse functions by exec
src=open('c3samp.py').read().split('rng=np.random.default_rng')[0]
import sys
sys.argv=['x','2','1','1','1']
exec(src)
x=pair.dirac(2,2).start(4,3)
for k in range(4):
    E,lp=local_energy_sum(x[k])
    print(x[k], 'E', E, 'log', lp)
# compare with direct
print('N', N)
