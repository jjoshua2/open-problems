import sys; from kg12 import *; torch.set_num_threads(3); LIM=float(sys.argv[2]); S,R,o=pickle.load(open(sys.argv[1],'rb')); t0=time.time(); say=lambda *a: print(f'{time.time()-t0:.0f}s',*a,flush=True); L=Seam12(4); say(len(L.inb),L.cross,L.inner)
if len(sys.argv)>4: S.truncate(int(sys.argv[4]))
E=L.values(S.AL); say('values'); O={k:v.detach() for k,v in L.dens(E).items()}; G0=L.start(gate([torch.tensor(r) for r in R])); f=torch.float32
say('sector check',max(float(abs(g.T@g-torch.eye(len(g),dtype=T64)).max()) for g in G0)); G0=[g.to(f) for g in G0]; e=L.energy(O,G0); say('ten-spin gate %.7f'%((float(e)+L.pl)/L.n))
idx=[torch.triu_indices(m,m,1) for m in ND12]; best=0
for rnd in range(9):
    r=torch.einsum('a,b->ab',O['l1'],O['u1']); X=torch.zeros(4096*4096); X[IDX.reshape(-1)]=r.reshape(-1); X=X.reshape(4096,4096).to(T64); W=[];sc=[]
    rho=[0]*len(ND12)
    for l,s,g in zip(VK,SEC,G0):
        x=g.to(T64)@X[s][:,s]@g.to(T64).T
        for j,v in l: rho[j]=rho[j]+v.T@x@v
    for m,z,t in zip(ND12,rho,idx): p,u=torch.linalg.eigh((z+z.T)/2); p=p.clamp_min(0); W.append(u); sc.append(1/torch.sqrt(p[t[0]]+p[t[1]]+1e-3))
    x=torch.zeros(sum(map(len,sc)),dtype=f,requires_grad=True)
    def build(x):
        out=[]; i=0
        for m,s,w,t in zip(ND12,sc,W,idx): A=torch.zeros(m,m,dtype=f).index_put((t[0],t[1]),x[i:i+len(s)]*s.to(f)); i+=len(s); out.append(w@torch.linalg.matrix_exp(A-A.T).to(T64)@w.T)
        return [(a.to(f)@g) for a,g in zip(sectors(out),G0)]
    opt=torch.optim.LBFGS([x],lr=1,max_iter=25,max_eval=30,history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12); h=[]
    class Stop(Exception): pass
    def fn():
        opt.zero_grad(); e=L.energy(O,build(x)); e.backward(); h.append(float(e.detach()))
        if len(h)%5==1: say(rnd,len(h),'%.7f'%((min(h)+L.pl)/L.n))
        if time.time()-t0>LIM: raise Stop
        return e
    try: opt.step(fn)
    except Stop: break
    G0=[g.detach() for g in build(x)]; torch.save(G0,sys.argv[3])
    u=[torch.linalg.svd(g.to(T64)) for g in G0]; G0=[(a@c).to(f) for a,_,c in u]
