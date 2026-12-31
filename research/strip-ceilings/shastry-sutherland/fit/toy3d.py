"""ring of three blocks (24 spins): share of the link energy recovered by gate layers on two one-plaquette-high strips in their own ground states.  toy3.py layers seconds threads [start]"""
import sys,time,math,numpy as np,torch; ARG=sys.argv[1:]; sys.path.insert(0,'/home/user/kag'); from link import total_spin,dot,INTRA,RIGHT,UP
torch.set_num_threads(int(ARG[2])); L=3; N=8*L; g=.68; dt=torch.float64; T64=torch.float64
s=lambda x,k: 8*(x%L)+k
def ap(v,M,q):
    k=len(q); t=v.reshape([2]*N); r=[i for i in range(N) if i not in q]; p=list(q)+r; t=t.permute(p).reshape(2**k,-1); t=(M@t).reshape([2]*N); inv=[p.index(i) for i in range(N)]; return t.permute(inv).reshape(-1)
W=lambda w: g if w=='g' else 1.
HB_=torch.tensor(sum(g*dot(8,o+i,o+j) for o in (0,4) for i,j in INTRA)+sum(W(w)*dot(8,i,4+j) for i,j,w in UP)).to(dt)      # block a b c d a' b' c' d'
HS=torch.tensor(sum(W(w)*dot(8,{1:0,3:1}[i]+o,{0:2,2:3}[j]+o) for o in (0,4) for i,j,w in RIGHT)).to(dt)           # b d (x) a c (x+1) lower, then upper
BL=[[s(x,k) for k in range(8)] for x in range(L)]; SB=[[s(x,1),s(x,3),s(x+1,0),s(x+1,2),s(x,5),s(x,7),s(x+1,4),s(x+1,6)] for x in range(L)]
def H(v): return sum(ap(v,HB_,q) for q in BL)+sum(ap(v,HS,q) for q in SB)
TT={n:total_spin(n) for n in (4,8)}
def npar(n): return sum(v.shape[2]*(v.shape[2]-1)//2 for _,v in TT[n])
def gate(p,n):
    out=0; i=0
    for _,v in TT[n]:
        m=v.shape[2]; k=m*(m-1)//2; A=torch.zeros(m,m,dtype=T64)
        if k: t=torch.triu_indices(m,m,1); A=A.index_put((t[0],t[1]),p[i:i+k]); A=A-A.T
        out=out+torch.einsum('Mxa,ab,Myb->xy',v,torch.linalg.matrix_exp(A),v); i+=k
    return out.to(dt)
X=range(L)
KIND={'G':(8,BL),'B':(4,[[s(x,3),s(x,5),s(x+1,2),s(x+1,4)] for x in X]),
      'D':(8,[[s(x+1,k) for k in range(4)]+[s(x,4+k) for k in range(4)] for x in X]),       # lower plaquette x+1 with upper plaquette x (the strong diagonal)
      'E':(8,[[s(x,k) for k in range(4)]+[s(x+1,4+k) for k in range(4)] for x in X]),       # the weak diagonal
      'Q':(8,[[s(x,1),s(x,3),s(x,5),s(x,7),s(x+1,0),s(x+1,2),s(x+1,4),s(x+1,6)] for x in X])}
def lanczos(f,v,k):
    v=v/v.norm(); V=[v]; a=[]; b=[]; w=f(v)
    for i in range(k):
        a.append(float(w@V[-1])); w=w-a[-1]*V[-1]-(b[-1]*V[-2] if b else 0)
        for u in V: w=w-(w@u)*u
        n=float(w.norm())
        if i==k-1 or n<1e-5: break
        b.append(n); V.append(w/n); w=f(V[-1])
    e,u=np.linalg.eigh(np.diag(a)+np.diag(b[:len(a)-1],1)+np.diag(b[:len(a)-1],-1)); return e[0],sum(float(c)*x for c,x in zip(u[:,0],V))
t0=time.time(); lay=ARG[0]; T=float(ARG[1]); low=[s(x,k) for x in X for k in range(4)]; up=[s(x,4+k) for x in X for k in range(4)]; perm=low+up; inv=[perm.index(i) for i in range(N)]
sb=[(x*4+i,x*4+j,g) for x in X for i,j in INTRA]+[(x*4+i,((x+1)%L)*4+j,W(w)) for x in X for i,j,w in RIGHT]
def Hs(v):
    t=v.reshape([2]*12); o=0
    for i,j,w in sb: o=o+w*(.5*t.transpose(i,j)-.25*t)
    return o.reshape(-1)
torch.manual_seed(1); v=torch.randn(4096,dtype=T64)
for _ in range(4): es,v=lanczos(Hs,v,25)
psi0=torch.outer(v,v).reshape([2]*N).permute(inv).reshape(-1).to(dt); e0=2*es/N; ex=-.365725
ps=[(.02*torch.randn(npar(KIND[c][0]),dtype=T64)).requires_grad_(True) for c in lay]
if len(ARG)>3:
    old=torch.load(ARG[3]); 
    for p,q in zip(ps[::-1],old[::-1]): p.data=q.clone()
def energy():
    f=psi0
    for c,p in zip(lay,ps):
        n,Q=KIND[c]; M=gate(p,n)
        for q in Q: f=torch.utils.checkpoint.checkpoint(ap,f,M,q,use_reentrant=False)
    return L*(f@ap(f,HB_,BL[0])+f@ap(f,HS,SB[0]))/N
import torch.utils.checkpoint
opt=torch.optim.LBFGS(ps,lr=1,max_iter=1,history_size=30,line_search_fn='strong_wolfe'); k=0
def fn():
    global k; opt.zero_grad(); e=energy(); e.backward(); k+=1; return e
print(lay,'product %.6f'%e0,flush=True); nxt=0
while time.time()-t0<T:
    e=float(opt.step(fn))
    if time.time()-t0>nxt: print(lay,k,'%.6f recovered %.4f'%(e,(e-e0)/(ex-e0)),f'{time.time()-t0:.0f}s',flush=True); nxt+=30; torch.save([p.detach() for p in ps],f'toy3d_{lay}.pt')
e=float(energy()); print(lay,k,'final %.6f recovered %.4f'%(e,(e-e0)/(ex-e0)),flush=True); torch.save([p.detach() for p in ps],f'toy3d_{lay}.pt')
