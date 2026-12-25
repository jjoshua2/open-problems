"""python adapt_strip.py MODEL.pkl GATES.pkl W D OUT CHI STEP...: lets the strips adapt to the gates.  The derivative of the joint energy with respect to the strip state is written as couplings on
the three outer rows (words of one to three spins, least squares in the tangent space).  Then the energy is measured along the line from the old couplings (step 0) to the new ones (step 1), with the
gates fitted again; OUT.STEP holds (model, f, G, energy).  With KEEP=1 in the environment only couplings are changed that the model has already, which keeps the search in run.py fast."""
from layout import *; from fit_gates import fit as fitgates
from strip_couplings import Strip3,adopt,solve
import itertools
def diffs(E1,l0,r0):
    l0,r0=l0.detach(),r0.detach(); n=len(r0); I=torch.eye(n,dtype=D64); r=torch.linalg.solve(I-E1+torch.outer(r0,l0),r0); l=torch.linalg.solve(I-E1.T+torch.outer(l0,r0),l0); return l,r
def gammas(J,f,G):
    """d(energy per column)/dE for both edges, each in its own orientation"""
    a,b=J.EA,J.EB; k=(J.lA,J.rA,J.lB,J.rB); J.EA,J.EB=a.detach().clone().requires_grad_(True),b.detach().clone().requires_grad_(True); J.lA,J.rA=diffs(J.EA[0,0,0],k[0],k[1]); J.lB,J.rB=diffs(J.EB[0,0,0],k[2],k[3])
    e=J.energy(f,G)*J.W; e.backward(); g=J.EA.grad.clone(),J.EB.grad.clone(); J.EA,J.EB=a,b; J.lA,J.rA,J.lB,J.rB=k; return float(e.detach()),g[0],g[1].transpose(3,4)
class Pull:
    def __init__(S,cell,edge):
        S.e=edge; S.W=W=cell.W; rows=edge.rows; S.L=[edge.Lq]; S.R=edge.Rp
        for a in rows[:-3]: L=S.L[-1]; S.L.append(a[0].T@L@a[0]+a[1].T@L@a[1])       # to the left of rows 0..W-3
    def __call__(S,Gm):
        Gm=Gm.clone(); l=S.e.l; Gm[0,0,0]-=torch.outer(l,l@Gm[0,0,0])/(l@l)      # l x anything does not change the state; cut edges spoil this slightly, and it is multiplied by the whole energy
        rows=S.e.rows; W=S.W; n=S.e.n; D=S.R.shape[-1]; F=[None]*W; ij=lambda P:[(i,j,float(P[i,j])) for i in (0,1) for j in (0,1) if P[i,j]!=0]
        def opR(a,X): return sum(c*(a[i]@X[...,p,:,:]@a[j].T) for p in range(4) for i,j,c in ij(PS[p]))       # sums over the last word index
        def opL(a,L): return torch.stack([sum(c*(a[i].T@L@a[j]) for i,j,c in ij(P)) for P in PS],-3)
        def der(a,L,X): # L (...,D,D), X (...,4,D,D)
            o=[0,0]
            for p in range(4):
                for i,j,c in ij(PS[p]): o[i]=o[i]+c*torch.einsum('nab,bc,ndc->ad',L.reshape(-1,*L.shape[-2:]),a[j],X[...,p,:,:].reshape(-1,*X.shape[-2:]))
            return torch.stack(o)
        X=(Gm.permute(3,0,1,2,4).reshape(64*n,n)@S.R.reshape(n,-1)).reshape(n,4,4,4,D,D); r,b,e=rows[-3:]; Y=opR(e,X); Z=opR(b,Y); Q=opR(r,Z); L=S.L[W-3]; F[W-3]=der(r,L,Z); Lr=opL(r,L); F[W-2]=der(b,Lr,Y); F[W-1]=der(e,opL(b,Lr),X)
        for y in reversed(range(W-3)): a=rows[y]; L=S.L[y]; F[y]=torch.stack([torch.einsum('nab,bc,ndc->ad',L,a[i],Q) for i in (0,1)]); Q=a[0]@Q@a[0].T+a[1]@Q@a[1].T
        return F
def center(cell,edge,F):
    W=cell.W; out=[None]*W
    for k,f in enumerate(F):
        if edge.side=='top': y=k; x=torch.linalg.solve(cell.g[y],f.transpose(1,2)).transpose(1,2)
        else: y=W-1-k; x=torch.linalg.solve(cell.g[y-1],f.transpose(1,2))
        a=cell.a[y]; out[y]=x-a@(a[0].T@x[0]+a[1].T@x[1])
    return torch.cat([o.reshape(-1) for o in out])
R_,B_,E_=0,1,2
def words(level=1):
    """list of words: tuples of columns, each column (p_r,p_b,p_e), columns in increasing x"""
    def mk(*s):      # s: (column, row, p)
        n=max(x for x,_,_ in s)+1; c=[[0,0,0] for _ in range(n)]
        for x,r,p in s: c[x][r]=p
        return tuple(map(tuple,c))
    W=[]; ops=(1,2,3); ev=lambda *p: sum(q==3 for q in p)%2==0
    for p in (1,2): W+=[mk((0,E_,p)),mk((0,B_,p)),mk((0,R_,p))]
    P2=[((0,B_),(0,E_)),((0,R_),(0,B_)),((0,R_),(0,E_))]+[((0,E_),(d,E_)) for d in (1,2,3,4)]+[((0,B_),(d,B_)) for d in (1,2,3)]+[((0,B_),(d,E_)) for d in (1,2,3)]+[((0,E_),(d,B_)) for d in (1,2,3)]+[((0,R_),(1,B_)),((0,B_),(1,R_)),((0,E_),(1,R_)),((0,R_),(1,E_)),((0,R_),(1,R_))]
    P3=[((0,E_),(1,E_),(2,E_)),((0,E_),(1,E_),(3,E_)),((0,E_),(2,E_),(3,E_)),((0,B_),(0,E_),(1,E_)),((0,B_),(0,E_),(1,B_)),((0,E_),(1,B_),(1,E_)),((0,B_),(1,B_),(1,E_)),((0,E_),(1,E_),(2,B_)),((0,B_),(1,E_),(2,E_))]
    if level>1: P3+=[((0,B_),(1,E_),(2,B_)),((0,E_),(1,B_),(2,E_)),((0,B_),(1,B_),(2,E_)),((0,E_),(1,B_),(2,B_)),((0,B_),(0,E_),(2,E_)),((0,E_),(2,B_),(2,E_)),((0,E_),(1,E_),(3,B_)),((0,B_),(2,E_),(3,E_)),((0,R_),(0,B_),(0,E_))]
    for s in P2: W+=[mk(*[(x,r,p) for (x,r),p in zip(s,q)]) for q in itertools.product(ops,repeat=2) if ev(*q)]
    for s in P3: W+=[mk(*[(x,r,p) for (x,r),p in zip(s,q)]) for q in itertools.product(ops,repeat=3) if ev(*q)]
    return W
def gword(edge,w,top):
    E=edge.E; n=edge.n; cols=list(w) if top else list(w)[::-1]; G=torch.zeros(4,4,4,n,n,dtype=D64); s=.5**sum(p>0 for c in w for p in c); L=[edge.l]
    for c in cols: L.append(L[-1]@E[c])
    R=[edge.r]
    for c in reversed(cols): R.append(E[c]@R[-1])
    R=R[::-1]; val=float(L[-1]@edge.r)
    for k,c in enumerate(cols): G[c]+=torch.outer(L[k],R[k+1])
    v=L[-1]-val*edge.l; A=torch.eye(n,dtype=D64)-E[0,0,0]+torch.outer(edge.r,edge.l); G[0,0,0]+=torch.outer(torch.linalg.solve(A.T,v),edge.r); return s*G,s*val
def sites(w,top,W):
    rows=(W-3,W-2,W-1) if top else (2,1,0); return sorted((x*W+rows[r],p-1) for x,c in enumerate(w) for r,p in enumerate(c) if p)
def supported(w,top,W): p=sites(w,top,W); return len(p)<3 or p[1][0]-p[0][0]<=W
def bulk(W):
    q=Model(W); z=lambda:np.zeros((3,3))
    for y in (0,1,W-2,W-1): q.h[y]=z()
    for y in (1,2,W-2,W-1): q.v[y]=z(); q.d[y-1]=z()
    return q
def model(W,WT,WB,c):
    q=bulk(W); tri={}
    for top,ws,cs in ((True,WT,c[:len(WT)]),(False,WB,c[len(WT):])):
        for w,v in zip(ws,cs):
            if v==0: continue
            p=sites(w,top,W); a=[o for _,o in p]; y=p[0][0]%W
            if len(p)==1: q.f[y][a[0]]+=v
            elif len(p)==2:
                d=p[1][0]-p[0][0]
                if d==W: q.h[y][a[0],a[1]]+=v
                elif d==1 and y<W-1: q.v[y+1][a[0],a[1]]+=v
                elif d==W-1 and y>=1: q.d[y-1][a[0],a[1]]+=v
                else: tri.setdefault((y,0,d),np.zeros((1,3,3)))[0,a[0],a[1]]+=v
            else: tri.setdefault((p[1][0]%W,p[1][0]-p[0][0],p[2][0]-p[1][0]),np.zeros((3,3,3)))[a[0],a[1],a[2]]+=v
    q.tri=[[*k,v] for k,v in tri.items()]; return q
class Loop:
    def __init__(S,W,n,level=1): S.W=W; S.n=n; ws=words(level); S.WT=[w for w in ws if supported(w,True,W)]; S.WB=[w for w in ws if supported(w,False,W)]; print('couplings',len(S.WT),len(S.WB),flush=True)
    def look(S,st,N=250): c=Cell([a.astype(float) for a in st.AL],st.C[-1].astype(float)); et,eb=Edge3(c,'top',N=N),Edge3(c,'bot',N=N); return c,et,eb,FG(c,c,et.cut(S.n),eb.cut(S.n))
    def fit(S,c,et,eb,J,f,G,ridge=1e-5,names=None):
        n=S.n; e,ga,gb=gammas(J,f,G); et,eb=et.cut(n),eb.cut(n); PT,PB=Pull(c,et),Pull(c,eb); F=center(c,et,PT(ga))+center(c,eb,PB(gb)); M=torch.stack([center(c,et,PT(gword(et,w,True)[0])) for w in S.WT]+[center(c,eb,PB(gword(eb,w,False)[0])) for w in S.WB],1)
        s=M.norm(dim=0)+1e-12; A=(M/s).T@(M/s); b=(M/s).T@F; S.sys=(A.clone(),b.clone(),s,F.norm()); A+=ridge*torch.eye(len(A),dtype=D64); x=torch.linalg.solve(A,b); S.grad=(F,M); return e/S.W,(x/s).numpy(),float((F-(M/s)@x).norm()/F.norm()),float(F.norm())
import copy
def mixm(a,b,t):
    q=copy.deepcopy(a)
    for nm in ('h','v','d','f'):
        x,y=getattr(a,nm),getattr(b,nm); setattr(q,nm,[None if u is None else (1-t)*u+t*v for u,v in zip(x,y)])
    tri={tuple(k[:3]):(1-t)*np.asarray(k[3],float) for k in a.tri}
    for k in b.tri:
        key=tuple(k[:3]); tri[key]=tri.get(key,0)+t*np.asarray(k[3],float)
    q.tri=[[*k,v] for k,v in tri.items()]; return q
if __name__=='__main__':
    q=pickle.load(open(sys.argv[1],'rb')); mod=q[0] if isinstance(q,(tuple,list)) else q; f,G=pickle.load(open(sys.argv[2],'rb')); W,D,n=int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[6]); L=Loop(W,n); t0=time.time()
    if os.environ.get('KEEP'):       # only couplings that the model has already: fields, nearest pairs, its three-spin strings
        keys={tuple(int(x) for x in k[:3]) for k in mod.tri}
        def ok(w,top):
            p=sites(w,top,W); y=p[0][0]%W; d=p[-1][0]-p[0][0]; return len(p)==1 or (len(p)==2 and (d==W or (d==1 and y<W-1) or (d==W-1 and y>=1))) or (len(p)==3 and (p[1][0]%W,p[1][0]-p[0][0],p[2][0]-p[1][0]) in keys)
        L.WT=[w for w in L.WT if ok(w,True)]; L.WB=[w for w in L.WB if ok(w,False)]; print('kept',len(L.WT),len(L.WB))
    st=solve(mod,[(D,14)]); c,et,eb,J=L.look(st); e0=float(J.energy(f,G)); e1,f,G=fitgates(J,f,G,20,every=0); print('start %.6f, with fitted gates %.6f'%(e0,e1),'t=%.0f'%(time.time()-t0),flush=True)
    e,cf,res,nf_=L.fit(c,et,eb,J,f,G); new=model(W,L.WT,L.WB,cf); print('misfit %.3f of %.3f'%(res,nf_),'t=%.0f'%(time.time()-t0),flush=True); pickle.dump((mod,new,f,G,cf),open(sys.argv[5],'wb'))
    for lam in map(float,sys.argv[7:]):
        m2=mixm(mod,new,lam); s2=solve(m2,[(D,6)],S=copy.deepcopy(st)); c2,a,b,J2=L.look(s2); e0=float(J2.energy(f,G)); e1,f2,G2=fitgates(J2,f,G,15,every=0); pickle.dump((m2,f2,G2,e1),open(sys.argv[5]+'.%g'%lam,'wb')); print('lambda',lam,'same gates %.6f'%e0,'fitted gates %.6f'%e1,'t=%.0f'%(time.time()-t0),flush=True)
