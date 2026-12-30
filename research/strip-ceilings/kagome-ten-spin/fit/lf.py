"""lf.py state out m seconds threads fit_seconds: plain iteration, and the strip is grown anew from a small seed in every step (a state that is only swept keeps a poor choice of multiplets and stays 0.00003 to 0.00006 higher)"""
import sys; from kg import *; from squeeze import squeeze; from mfloop import setfield
st,out,m,LIM,th,fs=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]); torch.set_num_threads(th); L=Seam(4,0); S,R,o=pickle.load(open(st,'rb')); R=[torch.tensor(r) for r in R]; t0=time.time(); best=0; k=0; M=None
while True:
    E=L.values(S.AL); O={q:v.detach() for q,v in L.dens(E).items()}; R=fit(L,O,R,fs,ev=max(8,int(1.3*fs)),say=lambda *a:0,rounds=1)
    E={q:{h:x.clone().requires_grad_(True) for h,x in v.items()} for q,v in E.items()}; e=L.energy(L.dens(E),gate(R)); e.backward(); en=(float(e.detach())+L.pl)/L.n; print(k,f'{time.time()-t0:.0f}s',S.size(),'%.7f'%en,flush=True)
    if en<best: best=en; pickle.dump((S,[r.numpy() for r in R],0),open(out+'.t','wb')); os.replace(out+'.t',out)
    if time.time()-t0>LIM: break
    F=mf.Field(L.n,L.plain,[(L.sorted[q],{h:x.grad.numpy() for h,x in E[q].items()},L.ops[q][2],L.ops[q][3]) for q in L.keys],7e-4)
    if M is None: M=copy.deepcopy(S); M.truncate(160)
    setfield(M,F); G=squeeze(M,F,7e-4); S=copy.deepcopy(M); setfield(S,G); S.truncate(30); [S.sweep() for _ in range(3)]; print(f'   field ready {time.time()-t0:.0f}s',max(sum(q.values()) for q in G.count),flush=True)
    for a,b in ((60,6),(120,6),(160,2),(240,6),(m,5)):
        for _ in range(4):
            if S.size()[0]<a: S.expand(a)
        [S.sweep() for _ in range(b)]
        if a==160: M=copy.deepcopy(S)
    print(f'   grown {time.time()-t0:.0f}s, {S.energy()/L.n:.7f}',flush=True); k+=1
