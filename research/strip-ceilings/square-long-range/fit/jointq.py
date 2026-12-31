"""gradient of the energy in all couplings and gates (torch, dense strips, one edge, both edges alike), and a joint fit.
joint.py state.pkl R r out.pkl minutes [start.pkl]"""
import sys,time,pickle,itertools,math,numpy as np; sys.path.insert(0,'/home/user/lr'); sys.path.insert(0,'/home/user/sq')
import torch; from torch.utils.checkpoint import checkpoint; import e2
from sq import sgn,codes
torch.set_default_dtype(torch.float64); C=torch.complex128
class Theta:
    def __init__(S,R,r): S.R,S.r=R,r; S.keys=[(d,a,b) for d in range(R+1) for a in range(r) for b in range(a,r) if (a!=b or d%2==0)]; S.ix={k:i for i,k in enumerate(S.keys)}
    def J(S,i,j):
        """index and sign, or None"""
        d=abs(j[0]-i[0]); a,b=i[1],j[1]; k=(d,min(a,b),max(a,b))
        if k not in S.ix: return None
        return S.ix[k],sgn(*i)*(-1 if a>b and (d+a+b)%2 else 1)
class Strings:
    def __init__(S,A,R0,th,edge,dt=torch.float32): S.A=[a.to(dt) for a in A]; S.H=len(A); S.R0=R0.to(dt); S.th=th; S.edge=edge; S.dt=dt
    def row(S,a): return a if S.edge=='b' else S.H-1-a
    def angle(S,site,flips,pats,v):
        """alpha per pattern, or None; and the flips that matter"""
        use=[(k,)+q for k,f in enumerate(flips) if (q:=S.th.J(f,site)) is not None]
        if not use: return None,[]
        W=torch.zeros(len(flips),len(v)); 
        for k,i,s in use: W[k,i]=-2.*s
        return pats@(W@v),[k for k,_,_ in use]
    def walk(S,E,which,k,sites,opens,flips,pats,right,v):
        n=len(flips)
        for x,y in sites:
            A=S.A[y]; B=A if right else A.transpose(1,2)      # E -> sum O[t,s] B[t] E B[s]^T
            X=torch.einsum('uqab,sdb->uqsad',E,B); site=(x,S.row(y)); U,Q=E.shape[:2]; m=B.shape[1]
            if site in opens: E=torch.einsum('tca,uqsad->uqstcd',B,X).reshape(U,4*Q,m,m); continue
            al,use=S.angle(site,flips,pats,v)
            if al is not None:
                k=max(k,(n-min(use)) if right else max(use)+1); _,first,inv=np.unique(codes((pats[:,n-k:] if right else pats[:,:k]).numpy().astype(int)),return_index=True,return_inverse=True); par=which[first]; al=al[torch.as_tensor(first)].to(S.dt); c,s=torch.cos(al)[:,None,None,None],torch.sin(al)[:,None,None,None]; X=X[torch.as_tensor(par)]; X=torch.stack([c*X[:,:,0]+s*X[:,:,1],c*X[:,:,1]-s*X[:,:,0]],2); which=inv.reshape(-1); U=len(first)
            E=torch.matmul(B.permute(1,0,2).reshape(m,-1),X.reshape(U,Q,-1,m))
        return E,which,k
    def __call__(S,opens,flips,v,chunk=27):
        """F for all patterns (3^n, 2^k, 2^k), differentiable in v"""
        fl=sorted(flips); perm=[fl.index(f) for f in flips]; n=len(fl); P0=np.array(list(itertools.product((-1,0,1),repeat=n))); mid=list(range(1,n-1))+[0,n-1]; half=P0[np.argsort(codes(P0[:,mid]))][:(3**n+1)//2]; pats=torch.tensor(half,dtype=torch.float64); P=len(half); R,H=S.th.R,S.H; xs=[x for x,_ in fl]; xo=[x for x,_ in opens]; lo,hi=min(xs+xo)-R,max(xs+xo)+R; m=(min(xo)+max(xo)+1)//2; op=set(opens)
        col=lambda r:[(x,y) for x in r for y in range(H)]; rev=lambda r:[(x,y) for x in reversed(r) for y in reversed(range(H))]; D=S.R0.shape[0]; z=np.zeros(P,int)
        def ends(v,right,sites): 
            E=(S.R0 if right else torch.eye(D,dtype=S.dt))[None,None]; S.meta=None; E,w,k=S.walk(E,z,0,sites,op,fl,pats,right,v); S.meta=(w,k); return E
        a,b=min(xo),max(xo); L0=ends(v,0,col(range(lo,min(a+1,m)))); wl,kl=S.meta; R0=ends(v,1,rev(range(max(b,m),hi+1))); wr,kr=S.meta; no=len(opens); nl=sum(x<m for x in xo); order=sorted(opens,key=lambda q:(q[0],S.row(q[1]))); out=[]
        def piece(v,L0,R0,q):
            def part(E,w): u,i=np.unique(w[q],return_inverse=True); return E[torch.as_tensor(u)],i.reshape(-1)
            Le,li=part(L0,wl); L,lw,_=S.walk(Le,li,kl,col(range(min(a+1,m),m)),op,fl,pats[q],0,v); Re,ri=part(R0,wr); Q_,rw,_=S.walk(Re,ri,kr,rev(range(m,max(b,m))),op,fl,pats[q],1,v)
            return torch.matmul(L[torch.as_tensor(lw)].reshape(len(q),4**nl,-1),Q_[torch.as_tensor(rw)].reshape(len(q),4**(no-nl),-1).transpose(1,2)).double()
        for c in range(0,P,chunk): q=np.arange(c,min(P,c+chunk)); out.append(checkpoint(piece,v,L0,R0,q,use_reentrant=False) if v.requires_grad else piece(v,L0,R0,q))
        F=torch.cat(out).reshape([P]+[2,2]*no); pos=order[:nl]+order[nl:][::-1]; ax=[1+2*pos.index(o) for o in opens]; F=F.permute([0]+ax+[q+1 for q in ax]).reshape(P,2**no,2**no)
        hp=half[:,perm]; ia,ib=codes(hp),codes(-hp); ix=np.zeros(3**n,int); neg=np.zeros(3**n,bool); ix[ib]=np.arange(P); neg[ib]=True; ix[ia]=np.arange(P); neg[ia]=False; Fa=F[torch.as_tensor(ix)]; return torch.where(torch.as_tensor(neg)[:,None,None],Fa.transpose(1,2),Fa)
def kron(l):
    r=torch.ones(1,1,dtype=C)
    for m in l: r=torch.kron(r,m)
    return r
def density(F1,F2,th,C1,C2,v,far=(None,None)):
    n1,n2=len(C1),len(C2); d1,d2=2**n1,2**n2; h=1/math.sqrt(2); Y=h*torch.tensor([[1,1],[1j,-1j]],dtype=C); B1,B2=kron([Y]*n1),kron([Y]*n2); f1=B1.conj().T@F1.to(C)@B1; f2=B2.conj().T@F2.to(C)@B2
    sg=lambda n: np.array(list(itertools.product((1,-1),repeat=n))).reshape(-1,n); a,b=sg(n1),sg(n2); W=torch.zeros(d1*d2,len(v))
    for i,u in enumerate(C1):
        for j,w in enumerate(C2):
            q=th.J(u,w)
            if q is not None: W[:,q[0]]+=q[1]*torch.tensor((a[:,None,i]*b[None,:,j]).reshape(-1),dtype=torch.float64)
    ph=torch.exp(-1j*(W@v)).reshape(d1,d2); ca=torch.as_tensor(codes(((a[:,None]-a[None])//2).reshape(-1,n1))); cb=torch.as_tensor(codes(((b[:,None]-b[None])//2).reshape(-1,n2)))
    M=f1[cb].reshape(d2,d2,d1,d1).permute(2,0,3,1)*f2[ca].reshape(d1,d1,d2,d2).permute(0,2,1,3)*ph[:,:,None,None]*ph.conj()[None,None]      # a b a' b'
    if far[0] is not None: M=M*far[0](a)[:,None,:,None]
    if far[1] is not None: M=M*far[1](b)[None,:,None,:]      # flips that also turn the strip beyond the other edge
    V1=kron([h*torch.tensor([[1,1],[sgn(*u),-sgn(*u)]],dtype=C) for u in C1]); M=torch.einsum('sa,abcd->sbcd',V1,M); M=torch.einsum('tb,sbcd->stcd',B2,M); M=torch.einsum('uc,stcd->stud',V1.conj(),M); M=torch.einsum('wd,stud->stuw',B2.conj(),M); return M.real.reshape(d1*d2,d1*d2)
HB=torch.tensor([[-1,0,0,-2],[0,1,0,0],[0,0,1,0],[-2,0,0,-1]],dtype=torch.float64)/4
bond=lambda r,n,i,j: (e2.reduce_(r,n,[i,j])*HB).sum()
C4=[(x,0) for x in range(4)]; C6=[(x,0) for x in range(6)]
class Model:
    def __init__(S,path,R,r,dt=torch.float32,edge='b'):
        St,cps,gs,lay=pickle.load(open(path,'rb')); D=e2.Dense(St,torch.float64); S.th=Theta(R,r); S.st=Strings(D.A,D.R,S.th,edge,dt); S.H=D.H; J=e2.Joined(D); S.loc=J.loc; S.bonds=J.bonds; S.edge=edge
        c=cps[edge]; old={k:float(x) for k,x in zip(c.keys,c.v)}; S.v0=torch.tensor([old.get(k,0.) for k in S.th.keys]); S.g0=torch.stack([torch.as_tensor(np.asarray(q)) for q in gs[edge]])
    def tables(S,v): t=S.st; return {'66':t(C6,C6,v),**{f'54{x}':t(C4+[(x,1)],C4,v) for x in (1,2)},**{f'45{x}':t(C4,C4+[(x,1)],v) for x in (1,2)}}
    def rhos(S,T,v):
        out=[density(T['66'],T['66'],S.th,C6,C6,v)]
        for x in (1,2): c5=C4+[(x,1)]; out+=[density(T[f'54{x}'],T[f'45{x}'],S.th,c5,C4,v),density(T[f'45{x}'],T[f'54{x}'],S.th,C4,c5,v)]
        return out
    def seam(S,rh,g):
        g0,g1=e2.gate(g[0]),e2.gate(g[1]); ap,re=e2.apply2,e2.reduce_; w=lambda x,n:[x,x+1,n+x,n+x+1]; r=rh[0]
        r=re(ap(g0,r,w(0,6),12),12,[1,2,3,4,5,7,8,9,10,11]).reshape(2**10,-1); r=re(ap(g0,r,[3,4,8,9],10),10,[0,1,2,3,5,6,7,8]); r=ap(g1,ap(g1,ap(g0,r,w(1,4),8),w(0,4),8),w(2,4),8); e=bond(r,8,1,2)+bond(r,8,5,6); i=1
        for x in (1,2):
            for low in (True,False):
                r=rh[i]; i+=1; u=[0,1,2,3]; q=[5,6,7,8] if low else [4,5,6,7]; z=lambda x:[u[x],u[x+1],q[x],q[x+1]]; r=ap(g1,ap(g0,ap(g0,r,z(0),9),z(2),9),z(1),9); e=e+bond(r,9,(u if low else q)[x],4 if low else 8)
                if x==1 and low: e=e+bond(r,9,u[1],q[1])+bond(r,9,u[2],q[2])+bond(r,9,u[1],u[2])+bond(r,9,q[1],q[2])
        return e
    def rest(S,v):
        """bonds off the edge rows; the other edge is taken to have the mirrored couplings, factors from both"""
        H=S.H; E=0.; r=S.th.r; f={}
        def factor(i,j,edge):
            k=[(x,y if edge=='b' else H-1-y) for x,y in (i,j)]
            if min(k[0][1],k[1][1])>=r: return 1.
            st=S.st if edge==S.edge else S.other(); return st_value(st,k,v)
        for (i,j) in S.bonds:
            if 0 in (i[1],j[1]) or H-1 in (i[1],j[1]): continue
            x,y,z=S.loc[i,j]; E=E+(-(x+z)*factor(i,j,'b')*factor(i,j,'t')+y)/4
        return E
    def other(S):
        if not hasattr(S,'o'): S.o=Strings(S.st.A,S.st.R0,S.th,'t' if S.edge=='b' else 'b',S.st.dt)
        return S.o
def st_value(st,k,v):
    """value of the string of two opposite flips"""
    pats=torch.tensor([[1.,-1.]]); xs=[x for x,_ in k]; R=st.th.R; E=torch.eye(st.R0.shape[0],dtype=st.dt)[None,None]; sites=[(x,y) for x in range(min(xs)-R,max(xs)+R+1) for y in range(st.H)]; fl=sorted(k); p=pats if fl==list(k) else -pats
    E,_,_=st.walk(E,np.zeros(1,int),0,sites,set(),fl,p,0,v); return (E[0,0]*st.R0).sum().double()
if __name__=='__main__':
    torch.set_num_threads(4); path,R,r,out,mins=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]); M=Model(path,R,r); t0=time.time(); v=M.v0.clone(); g=M.g0.clone()
    if len(sys.argv)>6:
        d=pickle.load(open(sys.argv[6],'rb')); v=torch.tensor([d[0].get(k,0.) for k in M.th.keys]); g=torch.stack([torch.as_tensor(np.asarray(q)) for q in d[1]])
    def gates(rh,g,it):
        x=g.clone().requires_grad_(True); opt=torch.optim.LBFGS([x],max_iter=it,max_eval=int(1.3*it)+2,history_size=20,line_search_fn='strong_wolfe',tolerance_grad=1e-8,tolerance_change=1e-11)
        def fn(): opt.zero_grad(); l=M.seam(rh,x); l.backward(); return l
        opt.step(fn); return x.detach()
    def value(v,g,grad=True,it=8):
        """gates optimised inside; derivative in v at fixed gates"""
        t=time.time(); v=v.clone().requires_grad_(grad); T=M.tables(v); 
        with torch.no_grad(): rh=[q.detach() for q in M.rhos(T,v)]
        t1=time.time(); g=gates(rh,g,it) if it else g; t2=time.time(); e=(M.rest(v)+M.seam(M.rhos(T,v),g)/2)/M.H; d=None
        if grad: d,=torch.autograd.grad(e,v)
        return float(e.detach()),d,g,(t1-t,t2-t1,time.time()-t2)
    e,d,g,tt=value(v,g); print('start %.7f |gradient| %.4f'%(e,float(d.norm())),'times tables %.0f gates %.0f gradient %.0f'%tt,f'{time.time()-t0:.0f}s',flush=True); B=torch.diag(torch.tensor([1/(1.3 if k[0]==0 and k[1]!=k[2] or k[0] and k[1]==k[2] else .6 if k[0]==0 else 2.5) for k in M.th.keys]))*.4; first=True
    while time.time()-t0<60*mins:
        s=-B@d; a=1.
        while True:
            e1,d1,g1,tt=value(v+a*s,g)
            if e1<e+1e-7 or a<.1: break
            a/=2; print('   step halved',e1,flush=True)
        y=d1-d; st=a*s; rho=1/float(st@y)
        if rho>0:
            if first: B=B*float(st@y)/float(y@B@y); first=False
            I=torch.eye(len(v)); B=(I-rho*torch.outer(st,y))@B@(I-rho*torch.outer(y,st))+rho*torch.outer(st,st)
        v=v+st; e,d,g=e1,d1,g1; pickle.dump(({k:float(x) for k,x in zip(M.th.keys,v)},[q.numpy() for q in g]),open(out,'wb')); print('%.7f |gradient| %.5f'%(e,float(d.norm())),'step',a,'times %.0f %.0f %.0f'%tt,f'{time.time()-t0:.0f}s',flush=True)
