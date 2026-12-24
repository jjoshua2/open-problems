from multi_old import run_multi
from fractions import Fraction as Q
# N37/N57 first. Prior N21 pilot finds p=1/.1.15 with broad λ ~2.25-2.7.
# Keep exact p=1.1 appearing in historical controls and same p/norm for each kernel.
for N in (37,57,69,113):
 for p in map(Q,['1','1.1','1.15']):
  run_multi(N,p,list(map(Q,['2.1','2.25','2.4','2.55','2.7','2.85'])),list(map(Q,['0.75','0.8','0.9','1','1.1','1.2'])),Nup=N)
