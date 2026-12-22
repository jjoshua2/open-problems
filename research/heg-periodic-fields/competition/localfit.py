"""Matched amplitude fits and signed nodal step in a common coordinate system."""
from screen import *
def eigensolve(M,S,b):
    H=np.block([[np.zeros((1,1)),b[None]],[b[:,None],M]])
    Q=np.zeros_like(H);Q[0,0]=1;Q[1:,1:]=S
    v,g=eigh(H,Q);return g[1:,0]/g[0,0]
def calc(tag,project=False):
    h=prepare(tag);a=h.a;m=h.m;z=np.load(cache/('triBase'+tag+'.npz'))
    y=bank(tag)[:,::int(z['stride'])];F=z['f'];Q=bank('triGram'+tag)
    n=len(F)//2;L0=F@h.t+h.offset;X,H,J=gate2(L0,0)
    W=z['base'].ravel();E=z['E'].ravel()
    w=W[:n]/W[:n].sum();e=E[:n]-w@E[:n]
    c=w@F[:n];f=F-c;A=f[:n]*H[:n,None];A-=w@A
    q=Q@h.t;norm=q@h.t
    G=np.einsum('i,ijk->jk',w*H[:n]**2,Q[:n])
    C=f[:n].T@((w*H[:n]*J[:n])[:,None]*q[:n])
    G+=C+C.T+f[:n].T@((w*J[:n]**2*norm[:n])[:,None]*f[:n])
    R=A.T@((w*e)[:,None]*A)
    Full=2*R+f[:n].T@((w*e*J[:n])[:,None]*f[:n])
    b=A.T@(w*e);S=A.T@(w[:,None]*A)
    ridge=.012*np.diag(G.diagonal());M=G+ridge
    dim=len(b);base=np.arange(dim-4);old=base
    def mat(v):return np.ix_(v,v)
    def solve(B,cols):
        d=np.zeros_like(b);d[cols]=-np.linalg.solve(B[mat(cols)],b[cols]);return d
    def cap(d):return d*min(1.,.21/max(1e-9,np.sqrt(d@S@d)))
    def energy(d,node=None):
        sl=slice(n,None);e2=E[sl];wt=W[sl];sg=0.
        if node is not None:
            Y=y[8:];p=h.p.copy();p[h.i:h.i+3]=node
            log,sign,en=m.evalenergy(p,Y)
            e2=en.ravel();wt=wt*np.exp(2*(log.ravel()-Y[:,:,0].ravel()));sg=np.mean(sign*Y[:,:,1]<0)
        T=np.stack([h.t,d],1);g=gate2(L0[sl]+f[sl]@d,0)
        B=np.stack([g[1]-H[sl],g[1]],1)
        k=np.einsum('ni,nij,nj->n',B,T.T@(Q[sl]@T),B)
        w1=wt*np.exp(2*(g[0]-X[sl]));u=w1.reshape(8,-1)
        return leave((w1*(e2+k)).reshape(8,-1))/leave(u),u.mean()**2/(u*u).mean(),sg
    ref=energy(np.zeros_like(b))[0];out={};data={}
    def add(key,d,node=None,compare='base'):
        E1,ess,sg=energy(d,node);data[key]=E1
        ans=dict(gain=err(ref-E1),extra=err(data.get(compare,ref)-E1),ess=ess,sign=sg,
                 norm=np.sqrt(d@S@d),W=d[30:36],extraCoeff=d[-4:],step=d,offset=-c@d,node=node)
        out[key]=ans;print(tag,key,np.round([*ans['gain'],*ans['extra'],ess,sg],5),'' if node is None else np.round(node,5),flush=True)
    zero=np.zeros_like(b);d=zero if project else cap(solve(M,base));add('base',d)
    if project:
        ix=np.arange(dim-4,dim)
        P=np.eye(dim)[:,ix];P[base]=-np.linalg.solve(M[mat(base)],M[np.ix_(base,ix)])
        for k,cols in [('pairs',[0,1]),('cage',[0,1,2]),('q4',[0,1,3]),('both',[0,1,2,3])]:
            Y=P[:,cols];u=-Y@np.linalg.solve(Y.T@M@Y,Y.T@b)
            add(k,cap(u),compare='base' if k=='pairs' else 'pairs')
    else:
        dg=np.maximum(np.diag(Full),0.)
        add('diag',cap(solve(M+np.diag(dg),base)))
        # Center the six columns in the kinetic metric of all other fitted directions.
        rest=np.r_[:30,36:dim-4];Widx=np.arange(30,36)
        P=np.eye(dim)[:,Widx];P[rest]=-np.linalg.solve(M[mat(rest)],M[np.ix_(rest,Widx)])
        v=solve(M,rest)
        for k,A0 in [('metric',M),('ritz',M+R),('full',M+Full)]:
            B=P.T@A0@P;r=P.T@(b+A0@v)
            if np.linalg.eigvalsh(B)[0]<=0.:continue
            t=eigensolve(B,P.T@S@P,r) if k=='ritz' else -np.linalg.solve(B,r)
            add(k,cap(v+P@t))
        for k,cols in [('pairs',[-4,-3]),('cage',[-4,-3,-2]),('q4',[-4,-3,-1]),('both',[-4,-3,-2,-1])]:
            u=cap(solve(M,np.r_[base,cols]));add(k,u,compare='base' if k=='pairs' else 'pairs')
    # Signed tangent. The mixed element is <O_a (H-E) dPsi_n/Psi>.
    U,V=z['deriv'].reshape(-1,3,2)[:n].transpose(2,0,1)
    V=V+(E.mean()-w@E[:n])*U
    V-=e[:,None]*(w@U);U-=w@U
    B=U.T@(w[:,None]*V);B=(B+B.T)*.5
    r=U.T@(w*e);C=A.T@(w[:,None]*V)
    L=np.zeros_like(C);L[base]=np.linalg.solve(M[mat(base)],C[base])
    B0=B-C.T@L;r0=r+C.T@d
    scale=np.sqrt(abs(B.diagonal()));units=B0/np.outer(scale,scale)
    eig=np.linalg.eigvalsh(units);mu=max(.08,.04-eig[0])
    t=-np.linalg.solve(units+mu*np.eye(3),r0/scale)/scale
    t*=min(.85,.16/max(1.e-9,np.sqrt(w@(U@t)**2)),.15/max(1.e-9,np.sqrt((L@t)@S@(L@t))),.25/max(1.e-9,abs(t).max()))
    joint=d-L@t
    print('step',tag,eig,t,flush=True)
    add('joint',joint,t)
    # Isolate causal gain of nodal motion without an extra set of expensive native evaluations.
    add('counter',joint)
    save(('project' if project else 'fit')+tag,dict(assess=out,raw=B,schur=B0,eval=eig,force=r,profile=r0,ratio=max(abs(t)),ridge=mu,projection=L))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag!='--project':calc(tag,'--project' in sys.argv)
