import multi_ball as m
from fractions import Fraction as Q
from itertools import product
kernels=[(Q(1),Q(0),Q(x)) for x in ('19/20','39/40','1')]
kernels+=list(product([Q(1,2),Q(7,10),Q(17,20)],[Q(1,8),Q(1,4),Q(1,2)],[Q(39,40),Q(1),Q(21,20)]))
bgrid=sorted(set(Q(x,500) for x in range(25,126,3)) | {Q(x,100) for x in range(5,26)})
for N,up,p in [(14,7,Q(1)),(7,7,Q(11,10)),(27,27,Q(23,20)),(14,7,Q(11,10))]:
    ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==up and x['params']['rs']>=10}
    m.run_multi(N,up,p,kernels,target_ids=ids,tight_norm=True,bgrid=bgrid)
