"""Separate code for the Shastry-Sutherland strips: ordinary spin states, no total-spin algebra, own geometry. Bit 1 = spin up.
The programs beside this file compare it with ../../proof/run.py. Results go to the folder given by OUT (default: the current one)."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ.setdefault(v,'1')
import numpy as np, types, math, json
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.environ.get('OUT','.')
def save(name,x): json.dump(x,open(os.path.join(OUT,name+'.json'),'w'))
def load(path=os.path.join(HERE,'..','..','proof','run.py')):
    m=types.ModuleType('prog'); src=open(path).read(); assert src.rstrip().endswith("if __name__=='__main__': main()"); exec(compile(src.replace("if __name__=='__main__': main()",''),path,'exec'),m.__dict__); return m
def cg_half(j,m,s,K,M):
    """<j m; 1/2 s|K M>, all doubled, closed form"""
    if m+s!=M or abs(m)>j or abs(M)>K or abs(K-j)!=1: return 0.
    p=(j+M+1)/2/(j+1); q=(j-M+1)/2/(j+1)          # (j+M+1/2)/(2j+1), (j-M+1/2)/(2j+1) with true j, M
    if K==j+1: return math.sqrt(p) if s==1 else math.sqrt(q)
    return -math.sqrt(q) if s==1 else math.sqrt(p)
def basis(dims):
    """states of a bond: (spin, multiplet, m)"""
    return [(k,a,m) for k in sorted(dims) for a in range(dims[k]) for m in range(-k,k+1,2)]
def dense(A,left,right):
    """[spin, left state, right state] of one site from its blocks"""
    L,R=basis(left),basis(right); B=np.zeros((2,len(L),len(R)))
    for i,(j,a,m) in enumerate(L):
        for r,(k,b,M) in enumerate(R):
            if (j,k) in A and abs(M-m)==1: B[(M-m+1)//2,i,r]=A[j,k][a,b]*cg_half(j,m,M-m,k,M)
    return B
class Mps:
    """periodic along the strip; spins are emitted from right to left out of the stationary density"""
    def __init__(S,blocks,dims,p=1e-8):
        n=len(blocks); S.n=n; S.B=[dense(blocks[y],dims[y-1],dims[y]) for y in range(n)]; D=S.B[-1].shape[2]; S.p=p; r=np.eye(D)/D
        for B in S.B: assert np.abs(sum(b.T@b for b in B)-np.eye(B.shape[2])).max()<1e-12
        for it in range(20000):
            q=(1-p)*S.period(r)+p*np.eye(D)/D; d=np.abs(q-r).max(); r=q
            if d<1e-17: break
        S.rho=r; S.rounds=it
    def period(S,r):
        for B in S.B[::-1]: r=sum(b@r@b.T for b in B)
        return r
    def density(S,key):
        """[bra bits ; ket bits] of the sites key, ascending"""
        n=len(key); nl=n//2; W=S.n; r=S.rho[None,None]; end=(key[-1]//W+1)*W-1       # [kept bra, kept ket, D, D]
        def emit(r,p,keep):
            B=S.B[p%W]
            if not keep: return sum(np.einsum('ij,abjk,lk->abil',b,r,b,optimize=True) for b in B)
            q=np.einsum('sij,abjk,tlk->satbil',B,r,B,optimize=True); return q.reshape(2*r.shape[0],2*r.shape[1],q.shape[-2],q.shape[-1])
        for p in range(end,key[nl]-1,-1): r=emit(r,p,p in key)
        l=np.eye(S.B[key[0]%W].shape[1])[None,None]
        def absorb(l,p,keep):
            B=S.B[p%W]
            if not keep: return sum(np.einsum('ij,abik,kl->abjl',b,l,b,optimize=True) for b in B)
            q=np.einsum('sij,abik,tkl->asbtjl',B,l,B,optimize=True); return q.reshape(2*l.shape[0],2*l.shape[1],q.shape[-2],q.shape[-1])
        for p in range(key[0],key[nl]): l=absorb(l,p,p in key)
        a,b=l.shape[0],r.shape[0]; x=l.reshape(a*a,-1)@r.reshape(b*b,-1).T; return x.reshape(a,a,b,b).transpose(0,2,1,3).reshape(a*b,a*b)
def legs(rho):
    """[bra ; ket] -> one leg 2 bra + ket per spin, as the program stores densities"""
    k=int(round(math.log2(len(rho)))); return rho.reshape([2]*(2*k)).transpose([v for i in range(k) for v in (i,k+i)]).reshape([4]*k)
# ---- lattice, from the definition alone
def bonds(xs,ys):
    """all bonds with the lower-left end x in xs, y in ys: ((x,y),(x,y)), 'g' or '1'"""
    out=[]
    for x in xs:
        for y in ys:
            out+=[((x,y),(x+1,y),'g'),((x,y),(x,y+1),'g')]
            if x%2==0 and y%2==1: out.append(((x,y),(x+1,y+1),'1'))
            if x%2==1 and y%2==0: out.append(((x+1,y),(x,y+1),'1'))
    return out
def q_sites(X,y): return [(2*X+1,y-2),(2*X+1,y-1),(2*X+1,y),(2*X+1,y+1),(2*X+2,y-2),(2*X+2,y-1),(2*X+2,y),(2*X+2,y+1)]        # seam between the rows y-1 and y
def g_sites(X,y): return [(2*X+u,y+v) for v in (-2,-1,0,1) for u in (0,1)]
def random_dims(n):
    """multiplets {doubled spin: number} on the bond behind every site"""
    even={0:2,2:2,4:1}; odd={1:3,3:1}; return [dict(odd if y%2==0 else even) for y in range(n)]
def random_blocks(rng,dims):
    n=len(dims); out=[]
    for y in range(n):
        L=dims[y-1]; R=dims[y]; out.append({(j,k):rng.standard_normal((L[j],R[k])) for j in L for k in R if abs(j-k)==1})
    return out
