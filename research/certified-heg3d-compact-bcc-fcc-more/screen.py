from fractions import Fraction as Q
import multi_ball as m
# Exact fixed compact positive mixture from root predecessor and uniform-ball low-density witness.
orig=(m.active_base,m.Cself,m.Cback)
for N in (102,178,226):
 print('SCREEN mixture',N,flush=True)
 m.active_base,m.Cself,m.Cback=orig
 m.run_multi(N,N//2,Q(1),list(map(Q,['1.25','1.35','1.45','1.5','1.6'])),tight_norm=True,shape='fcc',bgrid=[Q(i,200) for i in range(85,171)])
# Lower density: exact positive single uniform 3D ball, Cself=3/5 and Cback=3/10.
m.active_base,m.Cself,m.Cback=([(Q(1),Q(1))],Q(3,5),Q(3,10))
for U,p in [(32,Q(1)),(64,Q(11,10))]:
 print('SCREEN uniform',64,U,flush=True)
 m.run_multi(64,U,p,list(map(Q,['0.95','0.975','1','1.025','1.05'])),tight_norm=True,shape='bcc',bgrid=[Q(i,1000) for i in range(0,101,2)])
