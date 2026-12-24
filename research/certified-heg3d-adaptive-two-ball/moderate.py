import multi_ball as m
from fractions import Fraction as Q
from itertools import product
kernels=[(Q(1),Q(0),Q(x)) for x in ('4/5','9/10','1')]
kernels+=list(product([Q(1,3),Q(1,2),Q(2,3)],[Q(1,4),Q(1,2),Q(3,4)],[Q(4,5),Q(9,10),Q(1),Q(11,10)]))
bgrid=sorted(set(Q(x,200) for x in range(20,161,2)) | {Q(x,50) for x in range(41,76)})
for N,up,p in [(14,7,Q(1)),(7,7,Q(11,10)),(19,19,Q(11,10)),(27,27,Q(23,20))]:
    ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==up and 4<=x['params']['rs']<=10}
    m.run_multi(N,up,p,kernels,target_ids=ids,tight_norm=True,bgrid=bgrid)
