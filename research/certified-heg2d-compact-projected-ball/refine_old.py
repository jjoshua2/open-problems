from old_car import run
from fractions import Fraction as Q
# Additional rational p and λ around actual finite optimum; same four N18 rows.
for p in map(Q,['0.70','0.80','0.825']):
 for sp in map(Q,['0.45','0.5','0.55','0.6','0.65','0.7','0.75','0.8','0.85']):
  run(18,Q(1),Q(0),p,sp,9,9,tight=True,gaussian=True)
 for lam in map(Q,['1.25','1.35','1.45','1.55','1.65','1.75','1.85','1.95','2.05','2.15','2.25']):
  run(18,Q(1),Q(0),p,lam,9,9,tight=True)
