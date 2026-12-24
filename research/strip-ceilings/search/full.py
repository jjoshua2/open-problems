import sys; sys.path.insert(0,'/home/user/kag'); FN,CN,MM,LIM,OUT=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),sys.argv[5]; sys.argv=['x','4','96','1','o']
from su2k import *; import cert
lat=Kagome(4); n=lat.n; net=Net(lat,circuit(CN,4)); net.compile(); _,F,th=pickle.load(open(FN,'rb')); cones=[([(a if isinstance(a,str) else tuple(a),i) for a,i in c['terms']],[tuple(p) for p in c['path']]) for c in net.cones]; t=time.time(); G=[g.numpy() for g in net.gates(th)]
def ev(S,tag):
    t1=time.time()-t; e=cert.certified_upper(S.AL,G,net.plain,cones,log=lambda *a:0); print(tag,S.size(),'%.6f'%(S.energy()/n),'proved %.7f'%(e[0]+e[1]),f'{t1:.0f} {time.time()-t:.0f}s',flush=True)
S=su2.Strip(n,su2.Mpo(n,terms(strip_model(lat))),seed_dims(n,0),seed=1); grow(S,20,8,2); S.setH(su2.Mpo(n,terms(F)))
for m,k in ((40,8),(80,8),(160,8),(320,1)):
    if m>=MM: break
    S.expand(m); S.expand(m); [S.sweep() for _ in range(k)]; ev(S,m)
S.expand(MM); r=0
while time.time()-t<LIM: S.sweep(); S.sweep(); r+=2; ev(S,f'{MM} sweep {r}'); pickle.dump((S,F,th),open(OUT,'wb'))
