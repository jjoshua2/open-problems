"""Seam energy: reduced densities of row zero as matrices, gates on 2x2 plaquettes, every product with an error bound"""
from proof import *
IDX={0:[(0,0)],1:[(1,1),(2,-1)],2:[(3,0)]}; PAR=np.array([0,1,1,0])       # basis of a site: e, up, down, d; parity
def comp(a):
    if a=='D': return V6*comp(6)+V7*comp(7)
    s1,s2,k=OPS[a]; T=np.zeros((k+1,4,4))
    for i,m in IDX[s1]:
        for j,n in IDX[s2]:
            for z,mu in enumerate(ms(k)): T[z,i,j]=tau(k,mu,JS[s1],m,JS[s2],n)
    return T
COMP={a:comp(a) for a in [*range(10),'D']}
@lru_cache(None)
def cgt(k1,k2,K): return np.array([[[cg(k1,m1,k2,m2,K,M) for M in ms(K)] for m2 in ms(k2)] for m1 in ms(k1)])
def density(vals,n):
    """matrix R with <O> = sum of O*R for all operators O in the span of the paths, and a bound on its Frobenius error"""
    cur={}; e2=0.
    for p,(v,e) in vals.items():
        w=1.; K=0
        for a,K2 in p: k=SOP[a][0]; w*=(K2+1)/((K+1)*(k+1))*(1. if a!='D' else V6**2+V7**2); K=K2
        cur[p]=np.array([[v/w]]); e2+=(e+1e-13*abs(v))**2/w
    for i in range(n):
        new={}
        for p,x in cur.items():
            a,K2=p[-1]; q=p[:-1]; K=q[-1][1] if q else 0; k=SOP[a][0]; y=np.einsum('mzM,Mr,zx->mxr',cgt(K,k,K2),x,COMP[a].reshape(k+1,16)).reshape(K+1,-1)
            if q in new: new[q]+=y
            else: new[q]=y
        cur=new
    R=cur[()].reshape([4]*(2*n)).transpose([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(4**n,4**n); return R,math.sqrt(e2)+1e-13
def mirror_density(R,n):
    """the same sites in reversed order (Jordan-Wigner signs)"""
    p=np.zeros((4,)*n,int); s=np.zeros((4,)*n,int)
    for i in range(n): b=PAR.reshape([4 if j==i else 1 for j in range(n)]); s=s+p*b; p=p+b
    sg=(-1.)**s; X=(sg.reshape(-1)[:,None]*R*sg.reshape(-1)[None,:]).reshape([4]*(2*n)); return X.transpose([*range(n-1,-1,-1),*range(2*n-1,n-1,-1)]).reshape(4**n,4**n)
def densities(P):
    """all clusters the seam energy needs, keyed by sites of the 32-site strip as in ../fb.py"""
    out={}; W=P.W; rev=lambda c: tuple(sorted(4*W-1-x for x in c))
    for c in ((0,1,2,3),(2,3,4,5),(4,5,6,7),(0,1,6,7)):
        R,e=density(P.cluster(c),4); out[c]=(R,e); T=R.reshape(16,16,16,16)
        for pr,sub in ((c[:2],'abcb->ac'),(c[2:],'abac->bc')):
            if pr not in out: out[pr]=(np.einsum(sub,T),4*e)       # partial trace over sixteen states: at most a factor 4
    for c,v in P.vertical().items(): R,e=density(v,3); out[c]=(R+R.T,2*e)      # with the Hermitian conjugates
    for c in list(out): R,e=out[c]; out[rev(c)]=(mirror_density(R,len(c)),e)
    return out
