from multi_mixed import run_mixed
from fractions import Fraction as Q
# Low density: uniform ball costs tiny classical difference; compare mixture at rs30 only,
# same finite grid and norm. Fine low b around earlier BCC64 optimum.
kernels=[('uniform',Q(s)) for s in ['0.925','0.95','0.975','1','1.025','1.05']]+[('mixture',Q(s)) for s in ['2.25','2.4','2.55','2.7']]
bs=sorted(set(Q(i,1000) for i in range(0,151,2))|set(Q(i,200) for i in range(31,51)))
for N,U,p in [(130,65,Q(1)),(178,89,Q(1)),(137,137,Q(11,10))]:
 print('SCREEN',N,U,str(p),flush=True)
 run_mixed(N,U,p,kernels,bs)
