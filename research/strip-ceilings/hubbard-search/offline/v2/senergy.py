"""Energy of one seam: value and error bound. Two independent copies A (above) and B (below) of the strip; gates on (a1,a2,b1,b2), a in row three of A,
b in row zero of B, columns (2p,2p+1). Jordan-Wigner order inside a plaquette: a1,a2,b1,b2."""
from seam import *
AN=[np.array([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]],float),np.array([[0,0,1,0],[0,0,0,-1],[0,0,0,0],[0,0,0,0]],float)]; PJ=np.diag([1.,-1,-1,1]); I4=np.eye(4)
def kron(*x):
    o=x[0]
    for y in x[1:]: o=np.kron(o,y)
    return o
def site_op(n,i,m,before=None,after=None): return kron(*[before if j<i and before is not None else after if j>i and after is not None else m if j==i else I4 for j in range(n)])
class V:
    """matrix with a bound on the Frobenius norm of its error"""
    def __init__(S,a,e=0.): S.a=a; S.e=e; S.n=nf(a)
    def __matmul__(S,o): return V(S.a@o.a,S.n*o.e+S.e*o.n+S.e*o.e+gam(S.a.shape[1])*S.n*o.n)
    def re(S,sh,perm=None): x=S.a.reshape(sh); return V(np.ascontiguousarray(x if perm is None else x.transpose(perm)),S.e)
    def mat(S,r): return V(S.a.reshape(r,-1),S.e)
    def had(S,s): return V(S.a*s,S.e)          # signs
    T=property(lambda S: V(S.a.T,S.e))
def dot(x,y): return float(np.vdot(x.a,y.a)),x.n*y.e+x.e*y.n+x.e*y.e+gam(x.a.size)*x.n*y.n
P2=np.array([(-1.)**(PAR[i]+PAR[j]) for i in range(4) for j in range(4)]); ODD=(1-P2)/2
SG=1-2*np.array([[(ODD[i]*ODD[k]+ODD[j]*ODD[l])%2 for k in range(16) for l in range(16)] for i in range(16) for j in range(16)])       # [(b b'),(a a')]: moving the pair a past the pair b, in bra and ket
def coefficients(O,n,last=None):
    """path coefficients of a matrix on n sites that conserves charge and spin: O = sum of g_p O_p"""
    X=O.reshape([4]*(2*n)).transpose([z for i in range(n) for z in (i,n+i)]).reshape([16]*n); cur={((),0,0,1.):X.reshape(1,-1)}
    for i in range(n):
        new={}
        for (p,q,K,w),x in cur.items():
            x=x.reshape(K+1,16,-1)
            for a in (range(10) if last is None or i<n-1 else [last]):
                k,q2=SOP[a][:2]; y=np.einsum('mxr,zx->mzr',x,COMP[a].reshape(k+1,16))
                if not y.any(): continue
                for K2 in range(abs(K-k),K+k+1,2): new[p+((a,K2),),q+q2,K2,w*(K2+1)/((K+1)*(k+1))*(1. if a!='D' else V6**2+V7**2)]=np.einsum('mzr,mzM->Mr',y,cgt(K,k,K2))
        cur=new
    return {p:float(x[0,0])/w for (p,q,K,w),x in cur.items() if K==0 and q==0 and x.size==1}
def seam_energy(G,P):
    """value, error, and {cluster: {path: derivative with respect to its expectation value, averaged over the mirror}}"""
    W=P.W; n=W//2; tot=[]; err=0.; gv=[]; cl=[(0,1,2,3)] if W==4 else [(2*p,2*p+1,2*p+2,2*p+3) for p in range(n-1)]+[(0,1,W-2,W-1)]; vals={c:P.cluster(c) for c in cl}; vals.update(P.vertical()); R={}; OA={}; OB={}
    rev=lambda c: tuple(sorted(4*W-1-x for x in c))
    for c,v in vals.items():
        x=density(v,len(c))[0]; x=x if len(c)==4 else x+x.T; R[c]=V(x); R[rev(c)]=V(mirror_density(x,len(c))); OA[rev(c)]=0.; OB[c]=0.
    pair={}
    for p in range(n):
        for D_,c0,lst in ((OB,(2*p,2*p+1),cl),(OA,(3*W+2*p,3*W+2*p+1),[rev(c) for c in cl])):
            c=next(c for c in lst if c0 in (c[:2],c[2:])); pair[c0]=(D_,c,c0==c[:2]); x=R[c].a.reshape(16,16,16,16); R[c0]=V(np.einsum('abcb->ac' if c0==c[:2] else 'abac->bc',x))
    def grow(c0,O): D_,c,first=pair[c0]; D_[c]=D_[c]+(np.kron(O,np.eye(16)) if first else np.kron(np.eye(16),O))
    for g in G:
        for _ in range(3): g=g@(1.5*np.eye(256)-.5*(g.T@g))
        d=nf(g.T@g-np.eye(256))+gam(256)*nf(g)**2; assert d<1e-9; gv.append((V(g),d))
    def dress(g,o): return g[0].T@V(o)@g[0]
    def put(f,v,g,size):
        nonlocal err
        tot.append(f*v[0]); err+=abs(f)*(v[1]+3*sum(x[1] for x in g)*size)         # exact orthogonal gates instead of the computed ones: at most three times the defect
    f4=[[site_op(4,i,AN[z],before=PJ) for z in (0,1)] for i in range(4)]; num=[AN[z].T@AN[z] for z in (0,1)]
    H=sum(-(f4[i][z].T@f4[j][z]+f4[j][z].T@f4[i][z]) for i,j in ((0,1),(2,3),(0,2),(1,3)) for z in (0,1))+8*sum(site_op(4,i,num[0]@num[1]) for i in range(4))
    for p in range(n):
        c=(2*p,2*p+1); a_=tuple(3*W+x for x in c); g=gv[p]; ra,rb=R[a_],R[c]; h=dress(g,H).re((16,16,16,16),(0,2,1,3)).mat(256); X=(h@rb.re((256,1))).re((16,16)); put(1.,dot(X,ra),[g],45.); grow(a_,X.a); grow(c,(h.T@ra.re((256,1))).a.reshape(16,16))
        for k in (0,1):
            for z in (0,1):
                # c+ on row two (first in the order) with its string, times the annihilator inside the plaquette
                h=dress(g,f4[k][z]).re((16,16,16,16),(0,2,1,3)).mat(256); X=(h@rb.re((256,1))).re((16,16)); c3=(2*W+c[k],*a_); m=AN[z].T@PJ; Y=R[c3].re((4,16,4,16),(1,3,0,2)).mat(256)@V(m.reshape(16,1)); put(-2.,dot(X,Y.re((16,16))),[g],1.)
                O=np.kron(m,X.a); OA[c3]=OA[c3]-(O+O.T); O=(h.T@Y).a.reshape(16,16); grow(c,-(O+O.T))
                # creator in row zero with its string to the right, times the annihilator on row one (last in the order)
                h=dress(g,site_op(4,2+k,AN[z].T@PJ,after=PJ)).re((16,16,16,16),(1,3,0,2)).mat(256); X=(h@ra.re((256,1))).re((16,16)); c3=(*c,W+c[k]); m=AN[z]; Y=R[c3].re((16,4,16,4),(0,2,1,3)).mat(256)@V(m.reshape(16,1)); put(-2.,dot(X,Y.re((16,16))),[g],1.)
                O=np.kron(X.a,m); OB[c3]=OB[c3]-(O+O.T); O=(h.T@Y).a.reshape(16,16); grow(a_,-(O+O.T))
        if n>1:
            q=(p+1)%n; lo,hi=min(p,q),max(p,q); i,j=(1,0) if p<q else (0,1); cb=(2*lo,2*lo+1,2*hi,2*hi+1); ca=tuple(3*W+x for x in cb); A=R[ca].re((16,16,16,16),(0,2,1,3)).mat(256); B=R[cb].re((16,16,16,16),(0,2,1,3)).mat(256)      # [(first first'),(second second')]
            for row in (0,2):
                for z in (0,1):
                    X=dress(gv[lo],site_op(4,row+i,AN[z].T@PJ,after=PJ)).re((16,16,16,16),(0,2,1,3)).mat(256); Y=dress(gv[hi],site_op(4,row+j,AN[z],before=PJ)).re((16,16,16,16),(0,2,1,3)).mat(256)      # [(a a'),(b b')]
                    T1=(X.T@A).had(SG); T2=B@Y.T; put(-2.,dot(T1,T2),[gv[lo],gv[hi]],1.)      # T1[(b b'),(second a a')], T2[(b b'),(second a a')]
                    for D_,c,O in ((OB,cb,T1@Y),(OA,ca,X@T2.had(SG))): O=O.a.reshape(16,16,16,16).transpose(0,2,1,3).reshape(256,256); D_[c]=D_[c]-(O+O.T)
    grad={}
    for c,v in vals.items():
        last='D' if len(c)==3 else None; a=coefficients(OB[c],len(c),last); b=coefficients(mirror_density(OA[rev(c)],len(c)),len(c),last); f=1. if last is None else 2.        # the conjugate of a string with an annihilator is not listed
        grad[c]={p:(a.get(p,0.)+b.get(p,0.))/2 for p in v}; err+=sum(f*(abs(a.get(p,0.))+abs(b.get(p,0.))+1e-9)*v[p][1] for p in v)*1.001
    return math.fsum(tot),err+1e-9,grad
def strings_from(grad):
    """effective Hamiltonian of row zero for the search"""
    out={}
    for c,g in grad.items():
        for p,x in g.items():
            if p[-1][0]=='D':
                for a,v in ((6,V6),(7,V7)): out[tuple((s,b,K) for s,(b,K) in zip(c,p[:-1]+((a,0),)))]=x*v
            else: out[tuple((s,a,K) for s,(a,K) in zip(c,p))]=x
    return out
