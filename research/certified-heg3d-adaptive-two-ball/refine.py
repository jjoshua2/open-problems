import multi_ball as m
from fractions import Fraction as Q
from itertools import product
# Full b baseline; outer/weight/radius refined around two-ball winners.
kernels=[(Q(1),Q(0),Q(x)) for x in ('19/20','39/40','1','41/40','21/20')]
kernels+=list(product([Q(2,5),Q(1,2),Q(3,5)],[Q(1,20),Q(1,10),Q(1,5),Q(3,10)],[Q(19,20),Q(39,40),Q(1),Q(41,40)]))
bgrid=sorted(set(Q(x,500) for x in range(25,201,4)) | {Q(x,100) for x in range(5,51)} | {Q(x,25) for x in range(13,26)})
for N,up,p in [(14,7,Q(1)),(7,7,Q(11,10)),(14,7,Q(11,10)),(27,27,Q(5,4))]:
    ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==up and x['params']['rs']>=10}
    m.run_multi(N,up,p,kernels,target_ids=ids,tight_norm=True,bgrid=bgrid)
