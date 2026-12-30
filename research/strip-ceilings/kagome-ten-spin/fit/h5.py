"""h5.py rows half out m seconds [warm]: strips of another width with the gates found for four rows"""
import sys; from kg import *; from squeeze import squeeze; from mfloop import setfield
H,half,out,m,LIM=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),float(sys.argv[5]); torch.set_num_threads(2); L=Seam(H,0); R=[torch.tensor(r) for r in pickle.load(open('l0c.pkl','rb'))[1]]; t0=time.time(); say=lambda *a: print(f'{time.time()-t0:.0f}s',*a,flush=True)
S=su2.Strip(L.n,su2.Mpo(L.n,terms(strip_model(L.lat))),seed_dims(L.n,half),seed=1); grow(S,20,6,2); grow(S,60,0); [S.sweep() for _ in range(6)]; say('strip alone',S.size(),S.energy()/L.n); best=0; k=0
while True:
    E=L.values(S.AL); savecache() if half==0 else None; O={q:v.detach() for q,v in L.dens(E).items()}
    R=fit(L,O,R,12,ev=10,say=lambda *a:0,rounds=1) if k>1 else R
    E={q:{h:x.clone().requires_grad_(True) for h,x in v.items()} for q,v in E.items()}; e=L.energy(L.dens(E),gate(R)); e.backward(); en=(float(e.detach())+L.pl)/L.n; say(k,S.size(),S.D[-1],'%.7f'%en)
    if en<best: best=en; pickle.dump((S,[r.numpy() for r in R],0),open(out,'wb'))
    if time.time()-t0>LIM: break
    F=mf.Field(L.n,L.plain,[(L.sorted[q],{h:x.grad.numpy() for h,x in E[q].items()},L.ops[q][2],L.ops[q][3]) for q in L.keys],1e-3)
    M=copy.deepcopy(S); M.truncate(min(60,M.size()[0])); setfield(M,F); G=squeeze(M,F,1e-3); S=M; setfield(S,G); S.truncate(30); [S.sweep() for _ in range(3)]
    for a in (60,120,m):
        for _ in range(4):
            if S.size()[0]<a: S.expand(a)
        [S.sweep() for _ in range(6)]
    k+=1
