import multi_ball as m
from fractions import Fraction as Q
# Shapes learned only on N=7/14/19/27; test transfer on held out sizes.
kernels=[(Q(1),Q(0),Q(x)) for x in ('19/20','39/40','1')]
kernels += [(Q(a),Q(b),Q(c)) for a,b,c in [('1/3','1/4','9/10'),('1/3','1/4','1'),('1/3','1/2','1'),('2/5','1/5','19/20'),('2/5','1/5','39/40'),('2/5','1/5','41/40'),('2/5','1/10','39/40'),('2/5','1/10','1'),('2/5','1/10','41/40')]]
bgrid=sorted(set(Q(x,200) for x in range(10,161,2)) | {Q(x,50) for x in range(41,76)})
for N,up,p in [(54,27,Q(1)),(66,33,Q(1)),(114,57,Q(1))]:
    ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==up and x['params']['rs']>=4}
    if ids:m.run_multi(N,up,p,kernels,target_ids=ids,tight_norm=True,bgrid=bgrid)
