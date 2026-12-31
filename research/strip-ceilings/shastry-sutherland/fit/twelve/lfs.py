"""lf12.py state gates out m seconds threads evals: the loop of lf.py with twelve-spin gates"""
import sys; from ss12 import *; from squeeze import squeeze; from mfloop import setfield
st,g_,out,m,LIM,th,ev=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]); torch.set_num_threads(th); t0=time.time(); say=lambda *a: print(f'{time.time()-t0:.0f}s',*a,flush=True); f=torch.float32; L=Seam12S(int(sys.argv[8]),float(sys.argv[9]),0)
S=pickle.load(open(st,'rb'))[0]; clean=lambda G: [(lambda u,_,v: (u@v).to(f))(*torch.linalg.svd(g.to(T64),full_matrices=False)) for g in G]; G0=clean(torch.load(g_)); idx=[torch.triu_indices(q,q,1) for q in ND12]; k=0
def fit12(O,G0,ev):
    r=torch.outer(O['l1'],O['u1']); X=torch.zeros(4096*4096); X[IDX.reshape(-1)]=r.reshape(-1); X=X.reshape(4096,4096).to(T64); W=[];sc=[]; rho=[0]*len(ND12)
    for l,s,g in zip(VK,SEC,G0):
        x=g.to(T64)@X[s][:,s]@g.to(T64).T
        for j,v in l: rho[j]=rho[j]+v.T@x@v
    for q,z,t in zip(ND12,rho,idx): p,u=torch.linalg.eigh((z+z.T)/2); p=p.clamp_min(0); W.append(u); sc.append(1/torch.sqrt(p[t[0]]+p[t[1]]+1e-3))
    x=torch.zeros(sum(map(len,sc)),dtype=f,requires_grad=True); best=[9,None]
    def build(x):
        out=[]; i=0
        for q,s,w,t in zip(ND12,sc,W,idx): A=torch.zeros(q,q,dtype=f).index_put((t[0],t[1]),x[i:i+len(s)]*s.to(f)); i+=len(s); out.append(w@torch.linalg.matrix_exp(A-A.T).to(T64)@w.T)
        return [(a.to(f)@g) for a,g in zip(sectors(out),G0)]
    opt=torch.optim.LBFGS([x],lr=1,max_iter=ev,max_eval=ev,history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12)
    def fn():
        opt.zero_grad(); e=L.energy(O,build(x)); e.backward()
        if float(e.detach())<best[0]: best[:]=[float(e.detach()),x.detach().clone()]
        return e
    opt.step(fn); return clean([g.detach() for g in build(best[1])])
while True:
    E=L.values(S.AL); O={q:v.detach() for q,v in L.dens(E).items()}; say(k,S.size(),'densities; energy %.7f'%((float(L.energy(O,G0))+L.pl)/L.n))
    G0=fit12(O,G0,ev); E={q:{h:x.clone().requires_grad_(True) for h,x in v.items()} for q,v in E.items()}; e=L.energy(L.dens(E),G0); e.backward(); en=(float(e.detach())+L.pl)/L.n; say(k,'fitted %.7f'%en); pickle.dump((S,[g.numpy() for g in G0],12),open(out+'.t','wb')); os.replace(out+'.t',out)
    F=mf.Field(L.n,L.plain,[(L.sorted[q],{h:x.grad.numpy() for h,x in E[q].items()},L.ops[q][2],L.ops[q][3]) for q in L.keys],1e-3); M=copy.deepcopy(S); M.truncate(100); setfield(M,F); G=squeeze(M,F,1e-3); S=M; setfield(S,G); S.truncate(30); [S.sweep() for _ in range(3)]; say('   field',max(sum(q.values()) for q in F.count),max(sum(q.values()) for q in G.count)); pickle.dump((S,G),open(out+'.field','wb'))
    if time.time()-t0>LIM: break
    for a,b in ((60,5),(120,5),(m,5)):
        for _ in range(4):
            if S.size()[0]<a: S.expand(a)
        [S.sweep() for _ in range(b)]
    k+=1
