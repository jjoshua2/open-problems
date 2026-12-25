"""strip solver with extra pair couplings at any distance: a term [row, 0, d, M[None]] couples op b on `row` with op c d sites later"""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
from strip import *
class Strip2(Strip):
    def advL(S,y,Lh,Lo,A,B=None):
        W=S.W; B=A if B is None else B; OA=[on(O,A) for O in OPS]
        n=[[tl(B,None,o) for o in OA]]+[[tl(B,Lo[d-1][a],A) for a in range(3)] for d in range(1,W)]
        tri={}; done=[]; prod={}
        for (k,left),(_,X) in Lo[W].items():          # running strings: key (term, sites until the last spin)
            if left==1: done.append(X)
            else: tri[k,left-1]=(left-1,[tl(B,x,A) for x in X])
        for k,(q,d1,d2,T) in enumerate(S.mod.tri):
            if q==y:
                use=[(a,b) for a in range(len(T)) for b in range(3) if T[a,b].any()]
                for a,b in use:
                    if (d1,a,b) not in prod: prod[d1,a,b]=n[0][b] if d1==0 else tl(B,Lo[d1-1][a],OA[b])
                tri[k,d2]=(d2,[lin([T[a,b,c] for a,b in use],[prod[d1,a,b] for a,b in use]) if any(T[a,b,c]!=0 for a,b in use) else np.zeros_like(n[0][0]) for c in range(3)])
        n.append(tri)
        if Lh is None: return None,n
        h=S.field(y); H=tl(B,Lh,A)
        if done:
            for c in range(3): H=H+tl(B,sum(X[c] for X in done),OA[c])
        if h.any(): H=H+lin(h[:2],n[0][:2])
        for d,de in S.mod.partners(y):
            M=de
            for b in range(3):
                if M[:,b].any(): H=H+tl(B,lin(M[:,b],Lo[d-1]),OA[b])
        return H,n
    def advR(S,y,Rh,Ro,A,B=None):
        W=S.W; B=A if B is None else B; OA=[on(O,A) for O in OPS]; o=[tr(B,None,x) for x in OA]; P=dict(S.mod.partners(y)); n=[]; extra=0
        z=np.zeros((B.shape[1],A.shape[1]),A.dtype)
        for d in range(1,W+1):
            l=[]
            for a in range(3):
                X=tr(B,Ro[d][a],A) if d<W else z
                if d in P: X=X+lin(P[d][a],o)
                l.append(X)
            n.append(l)
        tri={}
        for (k,left),(_,X) in Ro[W].items():
            q,d1,d2,T=S.mod.tri[k]
            if left==d2:         # the string starts at this site
                for a in range(len(T)):
                    for b in range(3):
                        if T[a,b].any():
                            m=tr(B,lin(T[a,b],X),OA[b])
                            if d1==0: extra=extra+m
                            else: n[d1-1][a]=n[d1-1][a]+m
            else: tri[k,left+1]=(left+1,[tr(B,x,A) for x in X])
        for k,(q,d1,d2,T) in enumerate(S.mod.tri):
            if (q+d2)%W==y: tri[k,1]=(1,o)
        n.append(tri)
        if Rh is None: return None,n
        h=S.field(y); H=tr(B,Rh,A)+extra
        if h.any(): H=H+lin(h[:2],o[:2])
        for a in range(3): H=H+tr(B,Ro[0][a],OA[a])
        return H,n
    def hac(S,y,Lh,Lo,Rh,Ro):
        W=S.W; h=S.field(y); Lb=[np.zeros_like(Lh) for _ in range(3)]
        for d,de in S.mod.partners(y):
            M=de
            for b in range(3): Lb[b]=Lb[b]+lin(M[:,b],Lo[d-1])
        mid=[]; op_=[]; ro=[Ro[0][b].T for b in range(3)]
        for (k,left),(_,X) in Lo[W].items():
            if left==1:
                for b in range(3): Lb[b]=Lb[b]+X[b]
            else: mid.append((X,[x.T for x in Ro[W][k,left-1][1]]))
        for k,(q,d1,d2,T) in enumerate(S.mod.tri):
            if q==y:
                X=Ro[W][k,d2][1]
                for b in range(3):
                    for a in range(len(T)):
                        if T[a,b].any():
                            m=lin(T[a,b],X).T
                            if d1==0: ro[b]=ro[b]+m
                            else: op_.append((b,Lo[d1-1][a],m))
        RT=[[Ro[d][a].T for a in range(3)] for d in range(W)]
        g={}
        for b,l,q_ in op_: g.setdefault((b,id(l)),[l,0]); g[b,id(l)][1]=g[b,id(l)][1]+q_
        op_=[(b,l,q_) for (b,_),(l,q_) in g.items()]
        def f(x):
            r=Lh@x+x@Rh.T
            for d in range(1,W):
                for a in range(3): r+=(Lo[d-1][a]@x)@RT[d][a]
            if h.any(): r+=on(h[0]*OPS[0]+h[1]*OPS[1],x)
            for l,q in mid:
                for a in range(3):
                    if l[a].any(): r+=(l[a]@x)@q[a]
            for b in range(3):
                o=on(OPS[b],x); r+=Lb[b]@o+o@ro[b]
                for c,l,q in op_:
                    if c==b: r+=(l@o)@q
            return r
        return f
def adopt(S,mod,dt=None):
    """same state, new couplings: rebuild the environments (long strings need several periods)"""
    m=len(S.C[0]); z=np.zeros((m,m),S.dt); S.mod=mod; S.Lh=z;S.Rh=z; S.Lo=[[z]*3 for _ in range(S.W)]+[{}]; S.Ro=[[z]*3 for _ in range(S.W)]+[{}]
    for _ in range(5): S.right()
    for _ in range(5): S.left()
    return S
class Strip3(Strip2):
    def __init__(S,mod,**k):
        bare=Model(mod.W); bare.h,bare.v,bare.d,bare.f=mod.h,mod.v,mod.d,mod.f; super().__init__(bare,**k)
        for _ in range(6): S.sweep()
        adopt(S,mod)
def solve(mod,plan,S=None,log=None):
    """plan: list of (bond dimension, sweeps)"""
    if S is None: S=Strip3(mod)
    else: adopt(S,mod)
    for m,n in plan:
        while len(S.C[0])<m:
            S.expand(min(m,2*len(S.C[0]))); 
            for _ in range(2 if len(S.C[0])<m else 0): S.sweep()
        for _ in range(n): S.sweep()
        if log: log(m,S.energy())
    return S
