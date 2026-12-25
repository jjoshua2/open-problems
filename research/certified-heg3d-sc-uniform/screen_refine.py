import multi_ball as m
from fractions import Fraction as Q
m.active_base=[(Q(1),Q(1))];m.Cself=Q(3,5);m.Cback=Q(3,10)
for N,up,p,rs in [(27,27,Q(6,5),(30,50)),(27,27,Q(5,4),(30,50)),(19,19,Q(6,5),(20,)),(7,7,Q(5,4),(50,))]:
 ids={x['instance_id'] for x in m.META['instances'] if x['n_sites']==N and x['params']['N_up']==up and x['params']['rs'] in rs}
 if ids:m.run_multi(N,up,p,[Q(19,20),Q(39,40),Q(1),Q(41,40)],target_ids=ids,tight_norm=True)
