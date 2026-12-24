from gates import *; import sys,time,pickle
W,m,n,git=map(int,sys.argv[1:5]); out,init=sys.argv[5:7]; TMAX=float(sys.argv[7]) if len(sys.argv)>7 else 1e9
Ms=dict(h=rot(1),v=rot(-1),d=rot(-1)); t0=time.time(); mod,th=pickle.load(open(init,'rb')); iu=torch.triu_indices(16,16,1)
def widen(mod,W):
    if mod.W==W: return mod
    q=Model(W); V=mod.W
    for y in range(3):
        q.h[y]=mod.h[y];q.v[y]=mod.v[y];q.d[y]=mod.d[y];q.f[y]=mod.f[y]
        q.h[W-1-y]=mod.h[V-1-y];q.f[W-1-y]=mod.f[V-1-y];q.v[W-1-y]=mod.v[V-1-y];q.d[W-1-y]=mod.d[V-1-y]
    q.v[2]=mod.v[2]; q.d[W-1]=None; q.v[0]=None; 
    for k,(y,a,b,T) in enumerate(mod.tri):  # rebuild distances for the new width
        side='B' if k<6 else 'T'; p=[x*W+((W-2 if l=='b' else W-1) if side=='B' else (1 if l=='b' else 0)) for x,l in TRI[side][k%6]]; q.tri.append([p[1]%W,p[1]-p[0],p[2]-p[1],T])
    return q
mod=widen(mod,W); SHAPES=[t[:3] for t in mod.tri]
def slots(q): return [(L,y) for L,ys in ((q.h,(0,1,W-2,W-1)),(q.v,(1,2,W-2,W-1)),(q.d,(0,1,W-3,W-2)),(q.f,(0,1,2,W-3,W-2,W-1))) for y in ys]
def pack(q,th): return np.concatenate([np.concatenate([np.ravel(L[y]) for L,y in slots(q)]+[t[3].ravel() for t in q.tri]),np.concatenate([t.double().numpy() for t in th])])
def unpack(x):
    q=Model(W); k=0
    for L,y in slots(q): s=np.shape(L[y]); z=int(np.prod(s)); L[y]=x[k:k+z].reshape(s).copy(); k+=z
    for (a,b,c) in SHAPES: q.tri.append([a,b,c,x[k:k+27].reshape(3,3,3).copy()]); k+=27
    return q,[torch.tensor(x[k+120*i:k+120*(i+1)],dtype=torch.float32) for i in range(4)]
def gat(th):
    G=[]
    for t in th: K=torch.zeros(16,16,dtype=T64).index_put((iu[0],iu[1]),t.double()); G.append(torch.linalg.matrix_exp(K-K.T))
    return G
S=None; X=[];R=[]; x=pack(mod,th); best=0; bx=x
for it in range(n):
    mod,th=unpack(x); S=optimise(mod,[(m,12 if S is None else 6)],log=lambda *a,**k:0,S=S); st=State(S.AL,S.C[-1]); O=rdms(st,Ms)
    b,s=total(st,gat(th),Ms,O); e=(2*b+s)/2/W; G,t2=optimise_gates(O,Ms,th,iters=git); b,s=total(st,G,Ms,O); e2=(2*b+s)/2/W
    flag=''
    if e2<best: best=e2; pickle.dump((mod,t2),open(out,'wb'))
    elif e2>best+3e-5 and X: flag='reset'; X,R=[],[]; mod,t2=pickle.load(open(out,'rb')); x=pack(mod,t2); print(it,f'{e:.6f} {e2:.6f}',flag,flush=True); continue
    fx=pack(feedback(O,G,Ms,W),t2); X.append(x);R.append(fx-x); X,R=X[-7:],R[-7:]
    print(it,f'{e:.6f} {e2:.6f} res {np.linalg.norm(R[-1]):.4f} t={time.time()-t0:.0f}',flush=True)
    if time.time()-t0>TMAX: break
    if len(X)>2:
        dR=np.array([R[i+1]-R[i] for i in range(len(R)-1)]).T; dX=np.array([X[i+1]-X[i] for i in range(len(X)-1)]).T
        w=np.r_[np.ones(len(x)-480),.5*np.ones(480)]
        c=np.linalg.lstsq(np.vstack([dR*w[:,None],1e-3*np.linalg.norm(dR)*np.eye(dR.shape[1])]),np.r_[R[-1]*w,np.zeros(dR.shape[1])],rcond=None)[0]
        x=X[-1]+R[-1]-(dX+dR)@c
    else: x=fx
