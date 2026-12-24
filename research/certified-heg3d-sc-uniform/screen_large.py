import multi_ball as m
from fractions import Fraction as Q
m.active_base=[(Q(1),Q(1))];m.Cself=Q(3,5);m.Cback=Q(3,10)
for N in (66,114,162,246):
 ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==N//2 and x['params']['rs'] in (10,20)}
 if ids:m.run_multi(N,N//2,Q(1),[Q(19,20),Q(39,40),Q(1),Q(41,40)],target_ids=ids,tight_norm=True)
