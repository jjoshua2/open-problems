"""Uniform matrix-product state on an infinite strip with a conserved charge, block by block (NumPy only, not trusted).
A block matrix is a dict {column charge: (row charge, array)}. H is a list of strings [first row, [(distance, op), ...], coefficient],
op in 'z+-' (Sz, S+, S- in the turned frame), one string of every conjugate pair; strings of z only are their own conjugate."""
import numpy as np, math, time
def mul(A,B):
    return {c:(A[r][0],A[r][1]@m) for c,(r,m) in B.items() if r in A}
def T(A): return {r:(c,m.T) for c,(r,m) in A.items()}
def acc(R,A,s=1.):
    """R += s A in place (R owned)"""
    for c,(r,m) in A.items():
        if c in R: R[c][1].__iadd__(m if s==1. else m.dtype.type(s)*m)
        else: R[c]=(r,m.copy() if s==1. else m.dtype.type(s)*m)
    return R
def add(A,B): return acc({c:(r,m.copy()) for c,(r,m) in A.items()},B)
def dot(A,B): return float(sum(np.vdot(m,B[c][1]) for c,(r,m) in A.items() if c in B))
def eye(dims,dt,s=1.): return {q:(q,np.eye(d,dtype=dt)*dt(s)) for q,d in dims.items()}
# a site tensor is a pair (A[0],A[1]) of block matrices, s=0 spin up (+1), s=1 down (-1)
OPM={'z':((0,0,.5),(1,1,-.5)),'+':((0,1,1.),),'-':((1,0,1.),),'i':((0,0,1.),(1,1,1.))}   # (new spin, old spin, value)
CONJ={'z':'z','+':'-','-':'+','i':'i'}
def app(op,A):
    B=[{},{}]
    for n,o,v in OPM[op]: B[n]={c:(r,m if v==1. else m.dtype.type(v)*m) for c,(r,m) in A[o].items()}
    return B
def tdot(A,B): return dot(A[0],B[0])+dot(A[1],B[1])
def comb(R,B,X,A):          # sum_s B_s^T X A_s, X None = 1
    out={}
    for s in (0,1):
        if A[s] and B[s]: acc(out,mul(T(B[s]),A[s] if X is None else mul(X,A[s])))
    return out
def combR(B,X,A):           # sum_s B_s X A_s^T
    out={}
    for s in (0,1):
        if A[s] and B[s]: acc(out,mul(B[s] if X is None else mul(B[s],X),T(A[s])))
    return out
class Mpo:
    def __init__(S,W,strings):
        S.W=W; S.tr=[{} for _ in range(W)]; S.pair={}
        def put(y,a,b,op,c):
            k=(a,b,op); S.tr[y][k]=S.tr[y].get(k,0.)+c if b=='E' else 1.
        for y0,ops,coef in strings:
            if coef==0: continue
            kind=[]; pre='S'; p=0; seen=False
            net=0
            for j,(d,op) in enumerate(ops):
                p+=d; y=(y0+p)%W; last=j==len(ops)-1
                net+={'z':0,'+':1,'-':-1}[op]
                pr=net!=0      # open charge: this state stands for itself and its transpose
                if last: put(y,pre,'E',op,coef); break
                key=(y0,tuple(ops[:j+1])); st=(key,0); S.pair[st]=pr; put(y,pre,st,op,1.)
                for a in range(1,ops[j+1][0]):
                    n=(key,a); S.pair[n]=pr; put((y+a)%W,st,n,'i',1.); st=n
                pre=st
        S.out=[sorted({b for (a,b,o) in t if b!='E'},key=repr) for t in S.tr]      # states after row y
        S.by=[]
        for t in S.tr:
            g={}
            for (a,b,o),c in t.items(): g.setdefault(a,[]).append((b,o,c))
            S.by.append(g)
class Strip:
    def __init__(S,W,mpo,dt=np.float32,neel=True,start=None):
        S.W=W; S.dt=dt; S.H=mpo
        # charge of the bond after row y (rows of A: bond before). q_after = q_before + sg*s; at the end of a column the label changes sign (W even)
        S.flip=neel and W%2==0; S.sg=[1 if y%2==0 or not neel else -1 for y in range(W)]; start=start or [0]*W
        o=np.ones((1,1),dt); q=0; S.AL=[]; seq=[0]
        # product state 'all up in the turned frame' (Neel order): charges alternate and close after one column up to the relabelling
        for y in range(W): seq.append(seq[-1]+S.sg[y]*(1-2*start[y]))
        S.off=0
        for y in range(W):
            r=S.right_label(y,seq[y],start[y]); a=({r:(seq[y],o.copy())},{}); S.AL.append(a if start[y]==0 else a[::-1])
        S.AR=[(dict(a),dict(b)) for a,b in S.AL]; S.C=[{S.right_label(y,seq[y],start[y]):(S.right_label(y,seq[y],start[y]),o.copy())} for y in range(W)]
        S.Lh={};S.Rh={};S.L={};S.R={}
    def right_label(S,y,q,s):
        n=q+S.sg[y]*(1 if s==0 else -1)
        return -n if (y==S.W-1 and S.flip) else n
    def left_labels(S,y,n):      # (spin, left charge) pairs that lead to right charge n
        if y==S.W-1 and S.flip: n=-n
        return [(0,n-S.sg[y]),(1,n+S.sg[y])]
    def dims(S,y): return {q:m.shape[1] for q,(r,m) in S.C[y].items()}
    def advL(S,y,Lh,L,A,B=None):
        B=A if B is None else B; H=comb(None,B,Lh,A) if Lh else {}; n={}
        O={o:app(o,A) for o in 'z+-'}; pr=S.H.pair
        for a,lst in S.H.by[y].items():
            LA={}
            for b,o,c in lst:
                Ao=A if o=='i' else O[o]
                X=comb(None,B,None if a=='S' else L[a],Ao)
                ap=a!='S' and pr[a]
                if b=='E':
                    acc(H,X,c)
                    if ap: acc(H,comb(None,B,T(L[a]),A if o=='i' else app(CONJ[o],A)),c)
                else:
                    if ap and not pr[b]: acc(X,comb(None,B,T(L[a]),A if o=='i' else app(CONJ[o],A)))
                    n[b]=X
        return H,n
    def advR(S,y,Rh,R,A,B=None):
        """right environments indexed by the state on the bond, contracted so that value = <x| L x R^T>"""
        B=A if B is None else B; H=combR(B,Rh,A) if Rh else {}; n={}; O={o:app(o,A) for o in 'z+-'}; pr=S.H.pair
        for a,lst in S.H.by[y].items():
            tot={}
            for b,o,c in lst:
                Ao=A if o=='i' else O[o]; X=combR(B,None if b=='E' else R[b],Ao)
                acc(tot,X,c if b=='E' else 1.)
                if b!='E' and pr[b] and (a=='S' or not pr[a]): acc(tot,combR(B,T(R[b]),A if o=='i' else app(CONJ[o],A)))
            if a=='S': acc(H,tot)
            else: n[a]=tot
        return H,n
    def shift(S,X,C,right=False):
        e=dot(C,mul(X,C)) if not right else dot(C,mul(C,T(X)))
        for q in list(X):
            r,m=X[q]
            if r==q: m[np.diag_indices(len(m))]-=S.dt(e)
        d=S.dims(S.W-1)
        for q,k in d.items():
            if q not in X: X[q]=(q,-S.dt(e)*np.eye(k,dtype=S.dt))
        return e
    def left(S):
        L,Lh=S.L,S.Lh
        for y in range(S.W): Lh,L=S.advL(y,Lh,L,S.AL[y])
        e=S.shift(Lh,S.C[-1]); S.Lh,S.L=Lh,L; return e
    def right(S):
        S.Rs=[None]*S.W; R,Rh=S.R,S.Rh
        for y in reversed(range(S.W)): S.Rs[y]=(Rh,R); Rh,R=S.advR(y,Rh,R,S.AR[y])
        S.shift(Rh,S.C[-1],True); S.Rh,S.R=Rh,R
    def boot(S,n=None):
        """environments from scratch"""
        S.L={};S.R={};S.Lh={};S.Rh={}
        # one pass with missing strings treated as absent
        for _ in range(2): S.left0(); S.right0()
    def left0(S):
        L=dict(S.L)
        for b in S.H.by[0]:
            if b!='S' and b not in L: L[b]={}
        S.L=L; S.left()
    def right0(S):
        R=dict(S.R)
        for b in S.H.out[S.W-1]:
            if b not in R: R[b]={}
        S.R=R; S.right()
    def hac(S,y,Lh,L,Rh,R):
        RT={b:T(X) for b,X in R.items() if X}; RhT=T(Rh); pr=S.H.pair; by=S.H.by[y]; LT={a:T(X) for a,X in L.items() if a in by and pr[a]}
        def f(x):
            out=[{},{}]; xR={b:[mul(x[0],X),mul(x[1],X)] for b,X in RT.items()}; xRt={b:[mul(x[0],R[b]),mul(x[1],R[b])] for b in RT if pr[b]}
            for s in (0,1): acc(out[s],mul(Lh,x[s])); acc(out[s],mul(x[s],RhT))
            for a,lst in by.items():
                ap=a!='S' and pr[a]; t1=[{},{}]; t2=[{},{}]
                for b,o,c in lst:
                    if b=='E': X=x; Xt=x; bp=False
                    else:
                        if b not in xR: continue
                        X=xR[b]; bp=pr[b]; Xt=xRt[b] if bp else X
                    for n,q,v in OPM[o]: acc(t1[n],X[q],v*c if b=='E' else v)
                    if ap or bp:
                        tt=t2 if ap else t1
                        for n,q,v in OPM[CONJ[o]]: acc(tt[n],Xt[q],v*c if b=='E' else v)
                for s in (0,1):
                    if t1[s]: acc(out[s],t1[s] if a=='S' else mul(L[a],t1[s]))
                    if ap and t2[s]: acc(out[s],mul(LT[a],t2[s]))
            return out
        return f
    def hc(S,Lh,L,Rh,R):
        RhT=T(Rh); pr=S.H.pair; it=[(L[a],T(R[a]),pr[a]) for a in L if a in R and L[a] and R[a]]
        def f(x):
            out=mul(Lh,x); out={c:(r,m) for c,(r,m) in out.items()}; acc(out,mul(x,RhT))
            for l,r,p in it:
                acc(out,mul(mul(l,x),r))
                if p: acc(out,mul(mul(T(l),x),T(r)))
            return out
        return f
    def sweep(S,k=3,kc=3):
        S.right(); S.left(); Lh,L=S.Lh,S.L
        for y in range(S.W):
            Rh,R=S.Rs[y]
            x=[mul(S.AL[y][s],S.C[y]) for s in (0,1)]
            AC=ground(S.hac(y,Lh,L,Rh,R),x,k,True)
            C=ground(S.hc(*S.advL(y,Lh,L,S.AL[y]),Rh,R),S.C[y],kc)
            Cl=ground(S.hc(Lh,L,*S.advR(y,Rh,R,S.AR[y])),S.C[y-1],kc)
            S.AL[y]=S.isoL(y,AC,C); S.AR[y]=S.isoR(y,AC,Cl); S.C[y]=C; S.C[y-1]=Cl
            Lh,L=S.advL(y,Lh,L,S.AL[y])
        S.shift(Lh,S.C[-1]); S.Lh,S.L=Lh,L
    def isoL(S,y,AC,C):
        out=[{},{}]
        for n,(_,c) in C.items():
            parts=[(s,AC[s][n]) for s in (0,1) if n in AC[s]]
            M=np.concatenate([m@c.T for s,(r,m) in parts]); U=polar(M); i=0
            for s,(r,m) in parts: out[s][n]=(r,U[i:i+len(m)]); i+=len(m)
        return tuple(out)
    def isoR(S,y,AC,Cl):
        out=[{},{}]; AT=[T(a) for a in AC]
        for l,(_,c) in Cl.items():
            parts=[(s,AT[s][l]) for s in (0,1) if l in AT[s]]
            M=np.concatenate([m@c for s,(n,m) in parts]); U=polar(M); i=0
            for s,(n,m) in parts: out[s][n]=(l,U[i:i+len(m)].T); i+=len(m)
        return tuple(out)
    def energy(S,envs=3):
        for _ in range(envs): e=S.left()
        return e
    def expand(S,m,cut=0):
        """double the bond spaces along the directions H reaches with two sites (up to m states a bond)"""
        W=S.W; S.right();S.right();S.left(); add_=[]; L=S.L; Lh=S.Lh; pr=S.H.pair
        for y in range(W):
            n=(y+1)%W; AL,C,AR=S.AL[y],S.C[y],S.AR[n]; D=S.dims(y); BL=[{},{}];BR=[{},{}]; Dl=S.dims(y-1); Dr=S.dims(n)
            cand=set()
            for l in Dl:
                for s in (0,1): cand.add(S.right_label(y,l,s))
            for q in cand:
                pl=[(s,l,Dl[l]) for s,l in S.left_labels(y,q) if l in Dl]; pr_=[(s,S.right_label(n,q,s)) for s in (0,1)]; pr_=[(s,r,Dr[r]) for s,r in pr_ if r in Dr]
                if not pl or not pr_: continue
                k=D.get(q,0)
                A=np.concatenate([AL[s][q][1] if q in AL[s] else np.zeros((d,k),S.dt) for s,l,d in pl]); ART=[T(AR[0]),T(AR[1])]
                B=np.concatenate([ART[s][q][1] if q in ART[s] else np.zeros((d,k),S.dt) for s,r,d in pr_])
                NL=np.linalg.qr(A,mode='complete')[0][:,k:]; NR=np.linalg.qr(B,mode='complete')[0][:,k:]
                if NL.shape[1]==0 or NR.shape[1]==0: continue
                i=0
                for s,l,d in pl: BL[s][q]=(l,NL[i:i+d]); i+=d
                i=0
                for s,r,d in pr_: BR[s][r]=(q,NR[i:i+d].T); i+=d
            ALC=[mul(AL[s],C) for s in (0,1)]
            a=S.advL(y,{},L,ALC,BL)[1]; b=S.advR(n,{},S.Rs[n][1],AR,BR)[1]; G={}
            for st in a:
                if st in b and a[st] and b[st]:
                    acc(G,mul(a[st],T(b[st])))
            # transposes: states that stand for a conjugate pair
            at=S.advLt(y,L,ALC,BL); bt=S.advRt(n,S.Rs[n][1],AR,BR)
            for st in at:
                if st in bt and at[st] and bt[st]: acc(G,mul(at[st],T(bt[st])))
            sv=[]
            for q,(r,g) in G.items():
                if r!=q: continue
                u,z,v=np.linalg.svd(g,full_matrices=False); sv+=[(-float(w),q,i) for i,w in enumerate(z)]; G[q]=(q,(u,v))
            sv.sort(); room=min(m-sum(D.values()),sum(D.values()) if sum(D.values())>8 else 8); take={}
            for w,q,i in sv[:max(room,0)]:
                if w<-1e-12: take[q]=take.get(q,0)+1
            add_.append((q_part(BL,G,take,0),q_part(BR,G,take,1),take)); L=S.advL(y,{},L,AL)[1]
        nl,nr,nc=[],[],[]
        for y in range(W):
            kl,kr=add_[y-1][2],add_[y][2]; Dl,D=S.dims(y-1),S.dims(y); XL=[{},{}]; XR=[{},{}]
            for q in set(D)|set(kr):
                for s,l in S.left_labels(y,q):
                    if l not in Dl and l not in kl: continue
                    a0,a1=Dl.get(l,0),kl.get(l,0); b0,b1=D.get(q,0),kr.get(q,0); X=np.zeros((a0+a1,b0+b1),S.dt); Y=np.zeros((a0+a1,b0+b1),S.dt)
                    if q in S.AL[y][s]: X[:a0,:b0]=S.AL[y][s][q][1]
                    if q in add_[y][0][s]: X[:a0,b0:]=add_[y][0][s][q][1]
                    if q in S.AR[y][s]: Y[:a0,:b0]=S.AR[y][s][q][1]
                    if q in add_[y-1][1][s]: Y[a0:,:b0]=add_[y-1][1][s][q][1]
                    XL[s][q]=(l,X); XR[s][q]=(l,Y)
            c={}
            for q in set(D)|set(kr):
                b0,b1=D.get(q,0),kr.get(q,0); M=np.zeros((b0+b1,b0+b1),S.dt)
                if q in S.C[y]: M[:b0,:b0]=S.C[y][q][1]
                c[q]=(q,M)
            nl.append(tuple(XL));nr.append(tuple(XR));nc.append(c)
        S.AL,S.AR,S.C=nl,nr,nc; d=S.dims(W-1)
        def pad(X):
            return {c:(r,np.pad(m,((0,d[r]-m.shape[0]),(0,d[c]-m.shape[1])))) for c,(r,m) in X.items()}
        S.Lh=pad(S.Lh);S.Rh=pad(S.Rh);S.L={k:pad(X) for k,X in S.L.items()};S.R={k:pad(X) for k,X in S.R.items()}
        S.right();S.left();S.right();S.left()
    def truncate(S,m):
        """keep the m largest Schmidt values of every bond, so that the next expansion can move states between charge sectors"""
        Us,Vs,Ns=[],[],[]
        for y in range(S.W):
            f={}; sv=[]
            for q,(r,c) in S.C[y].items():
                u,z,v=np.linalg.svd(c,full_matrices=False); f[q]=(u,z,v.T); sv+=[(-float(w),q) for w in z]
            sv.sort(); k={}
            for w,q in sv[:m]: k[q]=k.get(q,0)+1
            Us.append({q:(q,f[q][0][:,:k[q]]) for q in k}); Vs.append({q:(q,f[q][2][:,:k[q]]) for q in k}); Ns.append({q:(q,np.diag(f[q][1][:k[q]]).astype(S.dt)) for q in k})
        rot=lambda U,X,V: mul(mul(T(U),X),V)
        S.AL=[tuple(rot(Us[y-1],S.AL[y][s],Us[y]) for s in (0,1)) for y in range(S.W)]; S.AR=[tuple(rot(Vs[y-1],S.AR[y][s],Vs[y]) for s in (0,1)) for y in range(S.W)]; S.C=Ns
        S.Lh=rot(Us[-1],S.Lh,Us[-1]); S.Rh=rot(Vs[-1],S.Rh,Vs[-1]); S.L={k:rot(Us[-1],X,Us[-1]) for k,X in S.L.items()}; S.R={k:rot(Vs[-1],X,Vs[-1]) for k,X in S.R.items()}
        S.right();S.left();S.right();S.left()
    def advLt(S,y,L,A,B):
        """transposed partner of the pair states after row y, between bra tensor B and ket tensor A"""
        n={}; pr=S.H.pair
        for a,lst in S.H.by[y].items():
            for b,o,c in lst:
                if b=='E' or not pr[b]: continue
                n[b]=comb(None,B,None if a=='S' else (T(L[a]) if pr[a] else L[a]),app(CONJ[o],A))
        return n
    def advRt(S,y,R,A,B):
        n={}; pr=S.H.pair
        for a,lst in S.H.by[y].items():
            if a=='S' or not pr[a]: continue
            tot={}
            for b,o,c in lst: acc(tot,combR(B,None if b=='E' else (T(R[b]) if pr[b] else R[b]),app(CONJ[o],A)),c if b=='E' else 1.)
            n[a]=tot
        return n
def q_part(B,G,take,side):
    out=[{},{}]
    for s in (0,1):
        for c,(r,m) in B[s].items():
            q=c if side==0 else r
            if q in take:
                u,v=G[q][1]; k=take[q]
                out[s][c]=(r,m@u[:,:k]) if side==0 else (r,v[:k]@m)
    return out
def polar(M):
    try: u,_,v=np.linalg.svd(M,full_matrices=False)
    except np.linalg.LinAlgError: u,_,v=np.linalg.svd(M.astype(np.float64),full_matrices=False)
    return (u@v).astype(M.dtype)
def ground(f,x,k,site=False):
    if site: D=tdot; ax=lambda a,b,s: (acc(a[0],b[0],s),acc(a[1],b[1],s)); cp=lambda a,s: [acc({},a[0],s),acc({},a[1],s)]
    else: D=dot; ax=acc; cp=lambda a,s: acc({},a,s)
    x=cp(x,1/math.sqrt(D(x,x))); V=[x]; al=[]; be=[]
    for i in range(k):
        w=f(V[-1]); a=D(V[-1],w); al.append(a)
        w=cp(w,1.) if not site else w
        for v in V: ax(w,v,-D(v,w))
        b=math.sqrt(max(D(w,w),0))
        if b<1e-7 or i==k-1: break
        be.append(b); V.append(cp(w,1/b))
    n=len(al); t=np.diag(al)
    for i in range(n-1): t[i,i+1]=t[i+1,i]=be[i]
    e,u=np.linalg.eigh(t); r=cp(V[0],float(u[0,0]) if u[0,0]!=0 else 1e-9)
    for i in range(1,n): ax(r,V[i],float(u[i,0]))
    nn=math.sqrt(D(r,r)); s=1 if D(r,x)>=0 else -1; return cp(r,s/nn)
def optimise(W,strings,plan,log=print,S=None,limit=1e9,dt=np.float32,neel=True,start=None):
    t=time.time(); H=Mpo(W,strings)
    if S is None: S=Strip(W,H,dt,neel,start); S.boot()
    elif S.H is not H: S.H=H; S.boot(); 
    for m,n in plan:
        while True:
            D=min(sum(S.dims(y).values()) for y in range(W))
            if D>=m*.98: break
            before=sum(sum(S.dims(y).values()) for y in range(W))
            S.expand(min(m,2*max(D,8)))
            D2=min(sum(S.dims(y).values()) for y in range(W))
            for _ in range(2): S.sweep()
            if sum(sum(S.dims(y).values()) for y in range(W))<=before: break
        for _ in range(n):
            if time.time()-t<limit: S.sweep()
        log(W,m,sum(S.dims(W-1).values()),round(S.energy(),6),f'{time.time()-t:.1f} s')
    return S
def neel_strings(W,edge=()):
    """turned-frame nearest-neighbour model: S.S' = -Sz Sz' + ... : -(Sx Sx' + Sz Sz') + Sy Sy' = -Sz Sz' - (S+S+ + S-S-)/2"""
    s=[]
    for y in range(W):
        for d in ([W] if y==W-1 else [1,W]): s+=[[y,[(0,'z'),(d,'z')],-1.],[y,[(0,'+'),(d,'+')],-.5]]
    return s
if __name__=='__main__':
    import sys; W=int(sys.argv[1]); S=optimise(W,neel_strings(W),[(int(m),8) for m in sys.argv[2:]]); print(S.energy()/W, S.dims(W-1))
