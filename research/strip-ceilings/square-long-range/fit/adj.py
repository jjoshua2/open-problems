"""joint fit of the long-range couplings and the gates of one edge (both edges alike). Tables of strings and their derivatives with the block kernels, energy and gates with torch.
adj.py state.pkl R r out.pkl minutes [start.pkl]"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import sys,time,pickle,itertools,math; from multiprocessing import Pool; import numpy as np; sys.path.insert(0,'/home/user/lr'); sys.path.insert(0,'/home/user/sq')
from sq import State,orth,sgn,codes
mm=np.matmul
class Th:
    def __init__(S,R,r): S.R,S.r=R,r; S.keys=[(d,a,b) for d in range(R+1) for a in range(r) for b in range(a,r) if (a!=b or d%2==0)]; S.ix={k:i for i,k in enumerate(S.keys)}
    def J(S,i,j):
        d=abs(j[0]-i[0]); a,b=i[1],j[1]; k=(d,min(a,b),max(a,b))
        return None if k not in S.ix else (S.ix[k],sgn(*i)*(-1 if a>b and (d+a+b)%2 else 1))
class Tab:
    def __init__(S,st,th,edge): S.st,S.th,S.edge=st,th,edge; S.dt=st.dt
    def row(S,a): return a if S.edge=='b' else S.st.H-1-a
    def mul(S,E,y,right,s):
        n=S.st.D[y-1] if right else S.st.D[y]; X=np.zeros(E.shape[:-1]+(n,),E.dtype)
        for o,i,m,mt in S.st.B[y,right][s]: mm(E[...,i],mt,out=X[...,o])
        return X
    def lmul(S,X,y,right,s,Y):
        for o,i,m,mt in S.st.B[y,right][s]: Y[...,o,:]+=mm(m,X[...,i,:])
    def tmul(S,Y,y,right,s,X):      # X += B_s^T Y
        for o,i,m,mt in S.st.B[y,right][s]: X[...,i,:]+=mm(mt,Y[...,o,:])
    def rmul(S,X,y,right,s,E):      # E += X B_s
        for o,i,m,mt in S.st.B[y,right][s]: E[...,i]+=mm(X[...,o],m)
    def walk(S,env,sites,opens,flips,pats,right,v,tape=None):
        E,which,k=env; n=len(flips); st=S.st
        for x,y in sites:
            site=(x,S.row(y)); U,Q,a,_=E.shape; m=st.D[y-1] if right else st.D[y]
            if site in opens:
                Y=np.zeros((U,Q,4,m,m),S.dt)
                for s in (0,1):
                    X=S.mul(E,y,right,s)
                    for t in (0,1): S.lmul(X,y,right,t,Y[:,:,2*s+t])
                if tape is not None: tape.append(('o',y,None,None,None,E.shape,None))
                E=Y.reshape(U,4*Q,m,m); continue
            use=[(q,)+z for q,f in enumerate(flips) if (z:=S.th.J(f,site)) is not None]
            if not use:
                Y=np.zeros((U,Q,m,m),S.dt)
                for s in (0,1): S.lmul(S.mul(E,y,right,s),y,right,s,Y)
                if tape is not None: tape.append(('p',y,None,None,None,E.shape,None))
                E=Y; continue
            qs=[q for q,_,_ in use]; k=max(k,n-min(qs) if right else max(qs)+1); _,first,inv=np.unique(codes(pats[:,n-k:] if right else pats[:,:k]),return_index=True,return_inverse=True); par=which[first]; al=np.zeros(len(first))
            for q,i,s in use: al+=-2*s*v[i]*pats[first,q]
            c,s=np.cos(al).astype(S.dt),np.sin(al).astype(S.dt); X0,X1=S.mul(E,y,right,0),S.mul(E,y,right,1); Y=np.zeros((len(first),Q,m,m),S.dt)
            for u,p in enumerate(par): S.lmul(c[u]*X0[p]+s[u]*X1[p],y,right,0,Y[u]); S.lmul(c[u]*X1[p]-s[u]*X0[p],y,right,1,Y[u])
            if tape is not None: tape.append(('r',y,par,(c,s),(use,first),E.shape,E))
            E=Y; which=inv.reshape(-1)
        return E,which,k
    def back(S,tape,G,right,pats,dv):
        """adjoint of walk: derivative with respect to the last environments -> the first ones; adds to dv"""
        for kind,y,par,cs,ang,shape,E in reversed(tape):
            U,Q,a,_=shape; m=G.shape[-1]; H=np.zeros(shape,S.dt)
            if kind=='o':
                G=G.reshape(U,Q,4,m,m)
                for s in (0,1):
                    X=np.zeros((U,Q,a,m),S.dt)
                    for t in (0,1): S.tmul(G[:,:,2*s+t],y,right,t,X)
                    S.rmul(X,y,right,s,H)
            elif kind=='p':
                for s in (0,1): X=np.zeros((U,Q,a,m),S.dt); S.tmul(G,y,right,s,X); S.rmul(X,y,right,s,H)
            else:
                c,s=cs; use,first=ang; da=np.zeros(len(par)); X0,X1=S.mul(E,y,right,0),S.mul(E,y,right,1); Y0,Y1=np.zeros((U,Q,a,m),S.dt),np.zeros((U,Q,a,m),S.dt)
                for u,p in enumerate(par):
                    Z0,Z1=np.zeros((Q,a,m),S.dt),np.zeros((Q,a,m),S.dt); S.tmul(G[u],y,right,0,Z0); S.tmul(G[u],y,right,1,Z1); A=c[u]*Z0-s[u]*Z1; B=s[u]*Z0+c[u]*Z1; Y0[p]+=A; Y1[p]+=B; da[u]=np.vdot(A,X1[p])-np.vdot(B,X0[p])
                S.rmul(Y0,y,right,0,H); S.rmul(Y1,y,right,1,H)
                for q,i,z in use: dv[i]+=-2*z*(da@pats[first,q])
            G=H
        return G
    def run(S,opens,flips,pats,v,G=None,chunk=9):
        """F for the patterns (flips sorted by column); with G = derivative of the energy in F also the derivative in v"""
        st=S.st; H=st.H; R=S.th.R; xs=[x for x,_ in flips]; xo=[x for x,_ in opens] or xs; lo=min(xs+xo)-R if xs else min(xo); hi=max(xs+xo)+R if xs else max(xo); a,b=min(xo),max(xo); m=(a+b+1)//2; P=len(pats); op=set(opens); no=len(opens); z=np.zeros(P,int); D=st.D[-1]
        col=lambda r:[(x,y) for x in r for y in range(H)]; rev=lambda r:[(x,y) for x in reversed(r) for y in reversed(range(H))]; tl,tr=([],[]) if G is not None else (None,None); dv=np.zeros(len(v))
        L0=S.walk((np.eye(D,dtype=S.dt)[None,None],z,0),col(range(lo,min(a+1,m))),op,flips,pats,0,v,tl); R0=S.walk((st.R[None,None],z,0),rev(range(max(b,m),hi+1)),op,flips,pats,1,v,tr)
        nl=sum(x<m for x,_ in opens); order=sorted(opens,key=lambda q:(q[0],S.row(q[1]))); pos=order[:nl]+order[nl:][::-1]; ax=[1+2*pos.index(o) for o in opens]; perm=[0]+ax+[q+1 for q in ax]; F=np.empty((P,4**nl,4**(no-nl)))
        if G is not None: G=G.reshape([P]+[2]*(2*no)).transpose(np.argsort(perm)).reshape(P,4**nl,4**(no-nl)).astype(S.dt); GL,GR=np.zeros_like(L0[0]),np.zeros_like(R0[0])
        def part(e,q): u,i=np.unique(e[1][q],return_inverse=True); return (e[0][u],i.reshape(-1),e[2]),u
        for c in range(0,P,chunk):
            q=np.arange(c,min(P,c+chunk)); (l,ul),(r,ur)=part(L0,q),part(R0,q); t1,t2=([],[]) if G is not None else (None,None); L=S.walk(l,col(range(min(a+1,m),m)),op,flips,pats[q],0,v,t1); W=S.walk(r,rev(range(m,max(b,m))),op,flips,pats[q],1,v,t2)
            Lf,Wf=L[0].reshape(len(L[0]),4**nl,-1),W[0].reshape(len(W[0]),4**(no-nl),-1)
            if G is None:
                for i in range(len(q)): F[c+i]=Lf[L[1][i]]@Wf[W[1][i]].T
                continue
            gl,gw=np.zeros_like(Lf),np.zeros_like(Wf)
            for i in range(len(q)): gl[L[1][i]]+=G[c+i]@Wf[W[1][i]]; gw[W[1][i]]+=G[c+i].T@Lf[L[1][i]]
            GL[ul]+=S.back(t1,gl.reshape(L[0].shape),0,pats[q],dv); GR[ur]+=S.back(t2,gw.reshape(W[0].shape),1,pats[q],dv)
        if G is None: return F.reshape([P]+[2,2]*no).transpose(perm).reshape(P,2**no,2**no)
        S.back(tl,GL,0,pats,dv); S.back(tr,GR,1,pats,dv); return dv
def half(flips):
    """sorted flips, half of the patterns in a good order, and the places of these and of the opposite patterns in the full table (order of `flips`)"""
    n=len(flips); fl=sorted(flips); perm=[fl.index(f) for f in flips]; P=np.array(list(itertools.product((-1,0,1),repeat=n))); mid=list(range(1,n-1))+[0,n-1]; h=P[np.argsort(codes(P[:,mid]))][:(3**n+1)//2]; return fl,h,codes(h[:,perm]),codes(-h[:,perm])
C4=[(x,0) for x in range(4)]; C6=[(x,0) for x in range(6)]
JOBS={'66':(C6,C6),**{f'54{x}':(C4+[(x,1)],C4) for x in (1,2)},**{f'45{x}':(C4,C4+[(x,1)]) for x in (1,2)}}
def init(path,R,r,edge,dt):
    global T
    S,cps,gs,lay=pickle.load(open(path,'rb')); H=S.W; st=State([sorted(S.dims(y).items()) for y in range(H)],orth([[{c:(q,np.asarray(m,np.float64)) for c,(q,m) in S.AL[y][s].items()} for s in (0,1)] for y in range(H)]),dt); th=Th(R,r); T={e:Tab(st,th,e) for e in 'tb'}; T['e']=edge
def task(a):
    name,q,v,G=a
    if isinstance(name,tuple): edge,o,f,p=name; return T[edge].run(o,f,p if q is None else p[q],v,G)      # strings without open sites
    o,f=JOBS[name]; fl,h,_,_=half(f); return T[T['e']].run(o,fl,h[q],v,G)
def farflips(C,H,r): return [i for i,(x,a) in enumerate(C) if H-1-a<r]
class Fit:
    def __init__(S,path,R,r,procs=4,dt=np.float32,edge='b'):
        import torch,jointq,e2; S.t,S.jo,S.e2=torch,jointq,e2; S.pool=Pool(procs,init,(path,R,r,edge,dt)); torch.set_num_threads(4); St,cps,gs,lay=pickle.load(open(path,'rb')); D=e2.Dense(St,torch.float64); J=e2.Joined(D); S.loc,S.bonds,S.H=J.loc,J.bonds,D.H; S.th=Th(R,r); c=cps[edge]; old={k:float(x) for k,x in zip(c.keys,c.v)}
        S.v0=np.array([old.get(k,0.) for k in S.th.keys]); S.g0=torch.stack([torch.as_tensor(np.asarray(q)) for q in gs[edge]]); S.parts=[('66',q) for q in np.array_split(np.arange(365),13)]+[(k,q) for k in JOBS if k!='66' for q in np.array_split(np.arange((3**len(JOBS[k][1])+1)//2),2 if k[0]=='5' else 3)]
        S.inner=[]; S.r=r; S.far={}; o_='t' if edge=='b' else 'b'
        for nm,C in [('66',C6)]+[(f'45{x}',C4+[(x,1)]) for x in (1,2)]:
            i=farflips(C,S.H,r)
            if i: fl,h,ia,ib=half([(C[q][0],S.H-1-C[q][1]) for q in i]); S.far[nm]=(i,(o_,[],fl,h),ia,ib)
        S.farparts=[(nm,q) for nm in S.far for q in np.array_split(np.arange(len(S.far[nm][1][3])),max(1,len(S.far[nm][1][3])//60))]
        for (i,j) in S.bonds:
            if 0 in (i[1],j[1]) or S.H-1 in (i[1],j[1]): continue
            fs=[]
            for e in 'tb':
                k=[(x,y if e=='b' else S.H-1-y) for x,y in (i,j)]
                if min(k[0][1],k[1][1])<r: f=sorted(k); fs.append((e,[],f,np.array([[1,-1]]) if f==k else np.array([[-1,1]])))
            S.inner.append(((i,j),fs))
    def rest(S,v,grad=False):
        jobs=[f for _,fs in S.inner for f in fs]; val=[float(x[0,0,0]) for x in S.pool.map(task,[(f,None,v,None) for f in jobs])]; i=0; E=0.; w=[]
        for b,fs in S.inner:
            x,y,z=S.loc[b]; p=val[i:i+len(fs)]; i+=len(fs); E+=(-(x+z)*math.prod(p)+y)/4; w+=[-(x+z)/4*math.prod(p[:k]+p[k+1:]) for k in range(len(p))]
        if not grad: return E,None
        return E,sum(S.pool.map(task,[(f,None,v,np.array([[[a]]])) for f,a in zip(jobs,w)]))
    def tables(S,v):
        r=S.pool.map(task,[(k,q,v,None) for k,q in S.parts],1); out={}
        for k in JOBS:
            F=np.concatenate([x for (n,q),x in zip(S.parts,r) if n==k]); _,h,ia,ib=half(JOBS[k][1]); A=np.empty((3**len(JOBS[k][1]),)+F.shape[1:]); A[ib]=F.transpose(0,2,1); A[ia]=F; out[k]=A
        r=S.pool.map(task,[(S.far[nm][1],q,v,None) for nm,q in S.farparts])
        for nm in S.far: F=np.concatenate([x for (n,q),x in zip(S.farparts,r) if n==nm]).ravel(); A=np.empty(3**len(S.far[nm][0])); A[S.far[nm][3]]=F; A[S.far[nm][2]]=F; out['far'+nm]=A
        return out
    def pull(S,G,v):
        jobs=[]
        for k,q in S.parts:
            _,h,ia,ib=half(JOBS[k][1]); g=G[k][ia]+G[k][ib].transpose(0,2,1); z=np.flatnonzero(ia==ib); g[z]/=2; jobs.append((k,q,v,g[q]))      # the pattern without flips stands for itself
        for nm,q in S.farparts: _,f,ia,ib=S.far[nm]; g=G['far'+nm][ia]+G['far'+nm][ib]; g[ia==ib]/=2; jobs.append((f,q,v,g[q][:,None,None]))
        return sum(S.pool.map(task,jobs,1))
    def rhos(S,T,v):
        t=S.t; th=S.th; de=S.jo.density
        def fac(nm,C):
            if nm not in S.far: return None
            i=S.far[nm][0]
            if len(C)==4 and not [k for k in i if k<4]: return None      # the edge row only: no flip on the site of the second row
            def f(a):
                d=((a[:,None]-a[None])//2)
                if a.shape[1]==4: d=np.concatenate([d,np.zeros(d.shape[:2]+(1,),int)],2)
                return T['far'+nm][t.as_tensor(codes(d[:,:,i].reshape(-1,len(i))).reshape(d.shape[:2]))]
            return f
        out=[de(T['66'],T['66'],th,C6,C6,v,(fac('66',C6),fac('66',C6)))]
        for x in (1,2): c5=C4+[(x,1)]; n=f'45{x}'; out+=[de(T[f'54{x}'],T[n],th,c5,C4,v,(fac(n,c5),fac(n,C4))),de(T[n],T[f'54{x}'],th,C4,c5,v,(fac(n,C4),fac(n,c5)))]
        return out
    def seam(S,rh,g): return S.jo.Model.seam(S,rh,g)
    def gates(S,rh,g,it):
        t=S.t; x=g.clone().requires_grad_(True); opt=t.optim.LBFGS([x],max_iter=it,max_eval=int(1.3*it)+2,history_size=20,line_search_fn='strong_wolfe',tolerance_grad=1e-8,tolerance_change=1e-11)
        def fn(): opt.zero_grad(); l=S.seam(rh,x); l.backward(); return l
        opt.step(fn); return x.detach()
    def value(S,v,g,it=8,grad=True):
        """energy per site, derivative in v at the best gates, gates"""
        t=S.t; t0=time.time(); F={k:t.tensor(x) for k,x in S.tables(v).items()}; t1=time.time()
        with t.no_grad(): rh=S.rhos(F,t.tensor(v))
        if it: g=S.gates(rh,g,it)
        t2=time.time(); del rh
        if not grad:
            with t.no_grad(): return (S.rest(v)[0]+float(S.seam(S.rhos(F,t.tensor(v)),g))/2)/S.H,None,g,(t1-t0,t2-t1,0)
        for x in F.values(): x.requires_grad_(True)
        vt=t.tensor(v,requires_grad=True); e=S.seam(S.rhos(F,vt),g)/2; G=t.autograd.grad(e,list(F.values())+[vt]); e=float(e.detach()); G=[x.numpy() for x in G]; Er,dr=S.rest(v,True); d=S.pull(dict(zip(F,G)),v)+G[-1]+dr; return (Er+e)/S.H,d/S.H,g,(t1-t0,t2-t1,time.time()-t2)
if __name__=='__main__':
    path,R,r,out,mins=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]); M=Fit(path,R,r); v,g=M.v0,M.g0; t0=time.time()
    if len(sys.argv)>6: d=pickle.load(open(sys.argv[6],'rb')); v=np.array([d[0].get(k,0.) for k in M.th.keys]); g=M.t.stack([M.t.as_tensor(np.asarray(q)) for q in d[1]])
    e,d,g,tt=M.value(v,g); print('start %.7f |gradient| %.5f'%(e,np.linalg.norm(d)),'times tables %.0f gates %.0f gradient %.0f'%tt,f'{time.time()-t0:.0f}s',flush=True); B=np.diag([1/(2*(1.3 if (k[0]==0)==(k[1]!=k[2]) else .6 if k[0]==0 else 2.5)) for k in M.th.keys])*.5; first=True
    while time.time()-t0<60*mins:
        s=-B@d; a=1.
        while True:
            e1,d1,g1,tt=M.value(v+a*s,g)
            if e1<e+1e-7 or a<.1: break
            a/=2; print('   step halved %.7f'%e1,flush=True)
        y=d1-d; st=a*s; q=float(st@y)
        if q>0:
            if first: B=B*q/float(y@B@y); first=False
            I=np.eye(len(v)); B=(I-np.outer(st,y)/q)@B@(I-np.outer(y,st)/q)+np.outer(st,st)/q
        v=v+st; e,d,g=e1,d1,g1; pickle.dump(({k:float(x) for k,x in zip(M.th.keys,v)},[z.numpy() for z in g]),open(out,'wb')); print('%.7f |gradient| %.5f'%(e,np.linalg.norm(d)),'step',a,'times %.0f %.0f %.0f'%tt,f'{time.time()-t0:.0f}s',flush=True)
