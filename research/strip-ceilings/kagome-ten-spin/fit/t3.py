import sys; from kg2 import *; torch.set_num_threads(2); O,G0,pl=pickle.load(open('t2.O.pkl','rb')); L=Seam2(4); SEED=int(sys.argv[1]); amp=float(sys.argv[2]); LIM=float(sys.argv[3])
P=L.compress(O,tol=1e-3); g=torch.Generator().manual_seed(SEED); q0=amp*torch.randn(4,dtype=T64,generator=g); t0=time.time()
# basis for G in kg2 order: V is for ten spins in any order; left multiplication by exp of invariant antisymmetric matrices
x=torch.zeros(4+sum(m*(m-1)//2 for m in ND),dtype=T64,requires_grad=True)
idx=[torch.triu_indices(m,m,1) for m in ND]; r=G0@G0.T
r=torch.einsum('a,b->ab',*[z.reshape(4,1024,4) .permute(1,0,2).reshape(1024,16)@torch.outer(TR_,TR_).reshape(-1) for z in (L.small(O)['L'],L.small(O)['U'])]).reshape([4]*10).reshape([2]*20).permute(*range(0,20,2),*range(1,20,2)).reshape(1024,1024); r=G0@r@G0.T
rho=[sum(v[m].T@r@v[m] for m in range(len(v))) for _,v in TS]; W=[];sc=[]
for m,z,t in zip(ND,rho,idx): p,u=torch.linalg.eigh((z+z.T)/2); p=p.clamp_min(0); W.append(u); sc.append(1/torch.sqrt(p[t[0]]+p[t[1]]+1e-3))
def build(x):
    out=[]; i=4
    for m,s,w,t in zip(ND,sc,W,idx): A=torch.zeros(m,m,dtype=T64).index_put((t[0],t[1]),x[i:i+len(s)]*s); i+=len(s); out.append(w@torch.linalg.matrix_exp(A-A.T)@w.T)
    return gate(out)@G0,gate4(q0+x[:4])
opt=torch.optim.LBFGS([x],lr=1,max_iter=1000,max_eval=2000,history_size=40,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12); n=0
class Stop(Exception): pass
def f():
    global n; opt.zero_grad(); G,Q=build(x); e=L.energy(O,G,Q,P); e.backward(); n+=1
    if n%6==1: print(n,'%.7f'%((float(e.detach())+pl)/L.n),(q0+x[:4]).detach().numpy().round(3),f'{time.time()-t0:.0f}s',flush=True)
    if time.time()-t0>LIM: raise Stop
    return e
try: opt.step(f)
except Stop: pass
