"""Infinite strips joined by U1 = exp(-i sum theta_ij X_i Y_j) (i lower, j upper) and local gates on the two edge rows (outside U1).
Density matrix of U1|S>|S> on the cone: columns 0..n-1 of both edge rows. Turned frame, S invariant under staggered rotations about z."""
from imps import *
C128=torch.complex128
def pats(n): return torch.tensor(list(itertools.product((-1,0,1),repeat=n)),dtype=torch.float64)      # digit k = flip at column k
class Cone:
    def __init__(S,D,edge,cp):
        S.D=D; S.H=D.H; S.edge=edge; S.cp=cp; S.R,S.r=cp.R,cp.r; S.A=D.A; S.memo={}
        R,r=S.R,S.r; S.Jt=torch.zeros(2*R+1,r,r)      # J as a matrix: J[(x,a),(x',b)] = s(x,a) theta(x'-x,a,b)
    def theta(S,i,j): t=S.cp.theta(j[0]-i[0],i[1],j[1]); return 0. if t is None else float(t)
    def order(S): return list(range(S.H)) if S.edge=='b' else list(range(S.H))
    def rot(S,x,y,lo,hi,P,lower,extra):
        """rotations exp(i alpha Y) at site (x,y) for flips on the other strip at columns lo..hi-1 of the edge row (patterns P) and at extra sites {(x,a): sign}; None if there are none"""
        a=y if S.edge=='b' else S.H-1-y
        if a>=S.r: return None
        i=(x,a); sg=s_(x,a) if lower else 1.; th=(lambda k: S.theta(i,k)) if lower else (lambda k: S.theta(k,i))
        c=torch.tensor([2*sg*th((k,0)) for k in range(lo,hi)]); e=sum(2*sg*th(k)*v for k,v in extra.items())
        al=(P@c if hi>lo else torch.zeros(len(P)))+e
        if not al.any(): return None
        return al
    def step(S,E,y,al,op,right):
        """one site: E (P,Q,D,D); al rotation angles (P,) or None; op None, 'open', or a real 2x2 matrix (replaces the rotation when it is a flip)"""
        A=S.A[y]; P,Q=E.shape[:2]
        if right: X=E[:,:,None]@A.transpose(1,2)[None,None]            # (P,Q,s',Dr,Dl) : E A[s']^T
        else: X=E[:,:,None]@A[None,None]
        if isinstance(op,str):
            B=A if right else A.transpose(1,2)      # bra side
            return (B[None,None,:,None]@X[:,:,None]).reshape(P,Q*4,B.shape[1],B.shape[1])      # s, s'
        if op is not None: X=torch.einsum('st,pqtab->pqsab',op,X)
        if al is not None:
            c,s=torch.cos(al).to(X.dtype),torch.sin(al).to(X.dtype)      # c + s J, J = [[0,1],[-1,0]]
            X=torch.stack([c[:,None,None,None]*X[:,:,0]+s[:,None,None,None]*X[:,:,1],c[:,None,None,None]*X[:,:,1]-s[:,None,None,None]*X[:,:,0]],2)
        if right: return (A.permute(1,0,2).reshape(A.shape[1],-1)[None,None]@X.reshape(P,Q,-1,X.shape[-1]))
        return A.reshape(-1,A.shape[2]).T[None,None]@X.reshape(P,Q,-1,X.shape[-1])
    def halves(S,n,lower,ins=None,extra=None):
        """ins: {(x,a): (matrix, rotate?)} operators off the edge row; extra: flips on the other strip off its edge row. Without `extra` only the patterns 0..(3^k-1)/2 are kept:
        the opposite flips give the transpose (bra and ket exchanged, with a sign for an antisymmetric insertion)"""
        ins=ins or {}; extra=extra or {}; R,H=S.R,S.H; m=n//2; D0=S.A[0].shape[1]; dt=S.A[0].dtype; edge_y=0 if S.edge=='b' else H-1; ay=lambda y: y if S.edge=='b' else H-1-y; half=not extra
        num=lambda k: (3**k+1)//2 if half else 3**k
        E=torch.eye(D0,dtype=dt)[None,None]; k=0; al_=lambda x,y,lo,hi: S.rot(x,y,lo,hi,(pats(hi-lo) if hi>lo else torch.zeros(1,0))[:num(hi-lo)],lower,extra)
        for x in range(-R,m):
            k2=max(0,min(n,x+R+1))
            if k2>k: E=E[torch.arange(num(k2))//3**(k2-k)]; k=k2
            for y in range(H):
                if y==edge_y and 0<=x<n: E=S.step(E,y,None,'open',False); continue
                o=ins.get((x,ay(y))); al=al_(x,y,0,k); E=S.step(E,y,al if (o is None or o[1]) else None,None if o is None else o[0].to(dt),False)
        L=(E,k); E=S.D.R[None,None].to(dt); k=n; sg=1.
        for x in range(n-1+R,m-1,-1):
            k2=min(n,max(0,x-R))
            while k>k2: E=S.full(E,n-k,sg) if half else E; E=E[torch.arange(num(n-k+1))%3**(n-k)]; k-=1
            for y in reversed(range(H)):
                if y==edge_y and 0<=x<n: E=S.step(E,y,None,'open',True); continue
                o=ins.get((x,ay(y))); al=al_(x,y,k,n); E=S.step(E,y,al if (o is None or o[1]) else None,None if o is None else o[0].to(dt),True)
                if o is not None and float((o[0]+o[0].T).abs().max())==0: sg=-sg
        if half: E=S.full(E,n-k,sg)
        return L,(E,k)
    @staticmethod
    def full(E,k,sg):
        """all 3^k patterns from the first half: pattern -d is the transpose of pattern d"""
        P,Q,a,b=E.shape; j=round(math.log(Q,4)); t=E[:(3**k-1)//2].flip(0).transpose(2,3)
        if j: t=t.reshape([t.shape[0]]+[2,2]*j+[a,b]).permute([0]+[q for i in range(j) for q in (2+2*i,1+2*i)]+[1+2*j,2+2*j]).reshape(t.shape[0],Q,a,b)
        return torch.cat([E,sg*t])
    def dens(S,n,lower,ins=None,extra=None):
        """(3^n, 2^n, 2^n): <S| |s><s'| x strings |S>, s and s' over columns 0..n-1 of the edge row, Z basis"""
        half=not extra; (L,kl),(Rr,kr)=S.halves(n,lower,ins,extra); m=n//2; N=(3**n+1)//2 if half else 3**n; ql,qr=L.shape[1],Rr.shape[1]; L=L.reshape(L.shape[0],ql,-1); Rr=Rr.reshape(Rr.shape[0],qr,-1); out=torch.empty(N,ql,qr,dtype=torch.float64)
        il=torch.arange(N)//3**(n-kl); ir=torch.arange(N)%3**(n-kr)
        for p in range(N): out[p]=(L[il[p]]@Rr[ir[p]].T).double()
        out=out.reshape([N]+[2,2]*n); ax=[1+2*i for i in range(m)]+[1+2*(m+(n-1-j)) for j in range(m,n)]; out=out.permute([0]+ax+[q+1 for q in ax]).reshape(N,2**n,2**n)
        if not half: return out
        sg=1.
        for o in (ins or {}).values(): sg*=-1. if float((o[0]+o[0].T).abs().max())==0 else 1.
        return torch.cat([out,sg*out[:N-1].flip(0).transpose(1,2)])
def basis(n,lower):
    """columns: eigenvectors, (2^n, 2^n), of X (seen through the staggered rotation) or Y; index bit 0 = eigenvalue +1"""
    B=torch.ones(1,1,dtype=C128)
    for x in range(n):
        s=s_(x,0) if lower else 1.; B=torch.kron(B,torch.tensor([[1,1],[1j*s,-1j*s]],dtype=C128)/math.sqrt(2))
    return B
def flips_index(n):
    """index of the flip pattern delta = (a-a')/2 for every pair (a,a')"""
    a=torch.tensor(list(itertools.product((1,-1),repeat=n))); d=(a[:,None]-a[None])//2+1; pw=3**torch.arange(n-1,-1,-1); return (d*pw).sum(-1)
def cone_density(Rl,Ru,cp,n,both=False):
    """rho[(a,b),(a',b')] = <|a'b'><ab|> of U1|S>|S> in the basis X (lower) x Y (upper); E = Tr(rho O)"""
    Bl,Bu=basis(n,True),basis(n,False); T=lambda R,B: B.T[None]@R.to(C128)@B.conj()[None]      # <|a><a'|> = sum v_a[s] v_a'[s']* R[s,s']
    rl,ru=T(Rl,Bl),T(Ru,Bu); f=flips_index(n); d=2**n; a=torch.tensor(list(itertools.product((1.,-1.),repeat=n)))
    th=torch.tensor([[0. if (t:=cp.theta(j-i,0,0)) is None else float(t) for j in range(n)] for i in range(n)]); ph=torch.exp(1j*(a@th@a.T)).reshape(-1)      # (a,b)
    # rl[f(b,b'), a, a'], ru[f(a,a'), b, b']
    x=rl[f.reshape(-1)].reshape(d,d,d,d).permute(2,0,3,1)      # a b a' b'
    y=ru[f.reshape(-1)].reshape(d,d,d,d).permute(0,2,1,3)
    M=(x*y).reshape(d*d,d*d)*(ph[:,None]*ph.conj()[None]); return M.T      # M[ab,a'b'] multiplies O[ab,a'b']
def to_z(rho,n):
    """same matrix in the Z basis of all 2n spins"""
    a=torch.tensor([[1,1],[1,-1]],dtype=C128)/math.sqrt(2); B=torch.ones(1,1,dtype=C128)
    for x in range(n): B=torch.kron(B,a)
    B=torch.kron(B,basis(n,False)); return B@rho@B.conj().T
