from multi_old import run_multi
from fractions import Fraction as Q
# Remaining actual equal-spin square geometries: 13 cells, prioritized first.
for N in (74,114):
 for p in map(Q,['0.75','0.85','0.95']):
  run_multi(N,p,list(map(Q,['1.8','1.95','2.1','2.25','2.4','2.55','2.7','2.85'])),list(map(Q,['0.55','0.65','0.75','0.85','0.95','1.05','1.2'])))
for p in map(Q,['0.9','0.95']):
 run_multi(90,p,list(map(Q,['2.55','2.7','2.85'])),list(map(Q,['0.9','1','1.1','1.2'])))
# First fully polarized actual N21 sector, six official low-density rows.
for p in map(Q,['1','1.05','1.1','1.15']):
 run_multi(21,p,list(map(Q,['1.8','2.1','2.25','2.4','2.55','2.7','2.85'])),list(map(Q,['0.7','0.8','0.9','1','1.1','1.2'])),Nup=21)
