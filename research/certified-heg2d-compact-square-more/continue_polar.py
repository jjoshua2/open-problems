from multi_old import run_multi
from fractions import Fraction as Q
for p in map(Q,['1.1','1.15']):
 run_multi(21,p,list(map(Q,['1.8','2.1','2.25','2.4','2.55','2.7','2.85'])),list(map(Q,['0.7','0.8','0.9','1','1.1','1.2'])),Nup=21)
