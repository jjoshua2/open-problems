import os; from u1 import *; import torch, itertools, sys, pickle
import g2; from g2 import SO,TR,T64,optimise_gates,seam_energy,MASK,MS
# ---------- densities of the strip ----------
class St:
    def __init__(S,strip,dt=np.float32,tol=2e-6):
        S.W=strip.W; S.dt=dt; S.A=[({c:(r,m.astype(dt)) for c,(r,m) in a[0].items()},{c:(r,m.astype(dt)) for c,(r,m) in a[1].items()}) for a in strip.AL]
        C={c:(r,m.astype(dt)) for c,(r,m) in strip.C[-1].items()}; R=mul(C,T(C)); n=S.trace(R); R=acc({},R,1/n)
        for k in range(300):
            q=R
            for a in reversed(S.A): q=combR(a,q,a)
            q=add(q,T(q)); q=acc({},q,1/S.trace(q)); d=math.sqrt(sum(np.sum((m-R[c][1])**2) if c in R else np.sum(m**2) for c,(r,m) in q.items())); R=q
            if d<tol: break
        S.R=R; S.k=k; S.cache={}
    def trace(S,X): return float(sum(np.trace(m) for c,(r,m) in X.items() if r==c))
    def half(S,right,items,stop):
        """items: (position, None=open | op name), met in order. Bra index = rows. One block matrix per value of the open legs 2*bra+ket."""
        key=(right,tuple(items),stop)
        if key in S.cache: return S.cache[key]
        W=S.W; last,op=items[-1]; A=S.A
        if len(items)==1:
            X=[S.R if right else None]
            if right:
                for p in range((last//W+1)*W-1,last,-1): X=[combR(A[p%W],x,A[p%W]) for x in X]
        else: X=S.half(right,items[:-1],last+1 if right else last-1)
        a=A[last%W]; Y=[]
        if op is not None: b=app(op,a); Y=[combR(a,x,b) if right else comb(None,a,x,b) for x in X]
        else:
            for x in X:
                for s in (0,1):
                    for t in (0,1):
                        if right: Y.append(mul(mul(a[s],x),T(a[t])))
                        else: Y.append(mul(T(a[s]),a[t] if x is None else mul(x,a[t])))
        rng=range(last-1,stop-1,-1) if right else range(last+1,stop+1)
        for p in rng: Y=[combR(A[p%W],x,A[p%W]) if right else comb(None,A[p%W],x,A[p%W]) for x in Y]
        if len(Y)<=16:
            S.cache[key]=Y
        return Y
    def rdm(S,open_,ins=()):
        W=S.W; items=sorted([(x*W+y,None) for x,y in open_]+[(x*W+y,o) for (x,y),o in ins],key=lambda q:q[0]); so=sorted(x*W+y for x,y in open_); n=len(so)
        j=[p for p,_ in items].index(so[n//2]); sh=items[0][0]//W*W; it=[(p-sh,o) for p,o in items]; cut=it[j][0]
        L=S.half(False,it[:j],cut-1); R=S.half(True,it[j:][::-1],cut)
        sig=lambda X: next(((c,r) for c,(r,m) in sorted(X.items()) if m.size),None)
        def groups(X):
            g={}
            for i,x in enumerate(X):
                if not x: continue
                k={r-c for c,(r,m) in x.items()}; assert len(k)==1; g.setdefault(k.pop(),[]).append(i)
            return g
        gl,gr=groups(L),groups(R); M=np.zeros((len(L),len(R)))
        for k in gl:
            if k not in gr: continue
            for c in {c for i in gl[k] for c in L[i]}&{c for i in gr[k] for c in R[i]}:
                il=[i for i in gl[k] if c in L[i]]; ir=[i for i in gr[k] if c in R[i]]
                P=np.stack([L[i][c][1].ravel() for i in il])@np.stack([R[i][c][1].ravel() for i in ir]).T; M[np.ix_(il,ir)]+=P
        k=n-n//2; M=M.reshape([4]*n).transpose(list(range(n-k))+list(range(n-k,n))[::-1])
        return torch.tensor(M.transpose([so.index(x*W+y) for x,y in open_]).copy(),dtype=T64)
    def pair(S,p,q):
        """<S.S'> in the turned frame"""
        r=S.rdm([p,q]).numpy(); O=[o.numpy().reshape(4) for o in SO]; return -sum(float(o@r@o) for o in O)
def rdms(st):
    W=st.W;B,b,r=W-1,W-2,W-3; O={}
    O['cB']=st.rdm([(0,B),(1,B),(2,B),(3,B),(1,b),(2,b)]); O['cT']=st.rdm([(0,0),(1,0),(2,0),(3,0),(1,1),(2,1)])
    O['bB']=st.rdm([(i,B) for i in range(6)]+[(2,b),(3,b)]); O['bT']=st.rdm([(i,0) for i in range(6)]+[(2,1),(3,1)])
    for x in (1,2):
        for side,o,i,rr in (('B',B,b,r),('T',0,1,2)):
            E={q:st.rdm([(k,o) for k in range(4)]+[(x,i)],[((x,rr),q)]) for q in 'z+-'}
            O[f'e{side}{x}']=-torch.stack([(E['+']+E['-'])/2,E['z'],(E['+']-E['-'])/2])
    return O
def total(st,G,O):
    W=st.W; b=0
    for y in range(2,W-2):
        b+=st.pair((0,y),(1,y))
        if y+1<W-2: b+=st.pair((0,y),(0,y+1))
    return (2*b+float(seam_energy(O,G,MS)))/2/W
def gates(th):
    G=[]
    for t in th:
        K=torch.zeros(16,16,dtype=T64).index_put((g2.torch.triu_indices(16,16,1)[0],g2.torch.triu_indices(16,16,1)[1]),t.double())*MASK[len(G)]; G.append(torch.linalg.matrix_exp(K-K.T))
    return G
# ---------- couplings: the derivative of the energy written as short strings on the edge ----------
CH={'z':0,'+':1,'-':-1}; D1={'z':np.diag([.5,-.5]),'+':np.array([[0,1.],[0,0]]),'-':np.array([[0,0],[1.,0]]),'i':np.eye(2)}
def words(n,par):
    """op names on n sites that conserve the charge; par: sublattice parity of each. In the turned frame S+ changes the charge by the parity sign."""
    out=[]
    for w in itertools.product('z+-',repeat=n):
        if sum(CH[o]*(1 if p==0 else -1) for o,p in zip(w,par)): continue
        f=[o for o in w if o!='z']
        if f and f[0]=='-': continue
        out.append(w)
    return out
def shapes(sites,nmax,span):
    for n in range(1,nmax+1):
        for c in itertools.combinations(range(len(sites)),n):
            xs=[sites[k][0] for k in c]
            if max(xs)-min(xs)<=span[n]: yield c
def sup2mat(X):
    n=X.dim(); return X.reshape([2]*(2*n)).permute([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(2**n,2**n).double().numpy()
_basis={}
def basis(sites,W,nmax,span):
    key=(tuple(sites),W,nmax,tuple(sorted(span.items())))
    if key in _basis: return _basis[key]
    n=len(sites); tags=[None]; ops=[np.eye(2**n)]
    for c in shapes(sites,nmax,span):
        c=sorted(c,key=lambda k: sites[k][0]*W+sites[k][1]); par=[sum(sites[k])%2 for k in c]; pos=[sites[k][0]*W+sites[k][1] for k in c]
        for w in words(len(c),par):
            M=np.ones((1,1)); d=dict(zip(c,w))
            for k in range(n): M=np.kron(M,D1[d.get(k,'i')])
            if any(o!='z' for o in w): M=M+M.T
            tags.append((pos[0]%W,tuple((p-q,o) for p,q,o in zip(pos,[pos[0]]+pos[:-1],w)))); ops.append(M)
    nz=np.nonzero(sum(np.abs(o) for o in ops).ravel())[0]; import scipy.sparse as sp
    _basis[key]=(tags,[sp.csr_matrix(o) for o in ops]); return _basis[key]
def fit(Op,rho,tags,ops,reg):
    n=len(rho); e,u=np.linalg.eigh((rho+rho.T)/2); w=(u*np.sqrt(np.clip(e,0,None)+reg/n))@u.T   # any square root of rho+reg/n
    q=charge_blocks(n,w); B=np.stack([(o@w).ravel()[q] for o in ops],1).astype(np.float64); y=(Op@w).ravel()[q]
    s=np.linalg.norm(B,axis=0); G=(B/s).T@(B/s); c=np.linalg.solve(G+1e-8*np.eye(len(G)),(B/s).T@y)/s
    res=np.linalg.norm(B@c-y)/np.linalg.norm(y-B[:,0]*(B[:,0]@y)/(s[0]**2)); return c,s,res
def charge_blocks(n,w): return np.nonzero(np.abs(w).ravel()>1e-13)[0] if False else slice(None)
def feedback(O,G,W,nmax=4,span={1:0,2:2,3:2,4:1},keep=60,reg=1e-4,verbose=False,keys=None):
    P={k:v.to(torch.float32).requires_grad_(True) for k,v in O.items()}; seam_energy(P,[g.float() for g in G],MS).backward()
    co={}; wt={}; rs=[]
    def put(tag,v,w):
        co[tag]=co.get(tag,0)+v/2; wt[tag]=max(wt.get(tag,0),w)
    for side in 'BT':
        o,i,r=(W-1,W-2,W-3) if side=='B' else (0,1,2)
        for key,sites in (('c',[(0,o),(1,o),(2,o),(3,o),(1,i),(2,i)]),('b',[(k,o) for k in range(6)]+[(2,i),(3,i)])):
            Op=sup2mat(P[key+side].grad); Op=(Op+Op.T)/2; tags,ops=basis(sites,W,nmax,span); c,s,res=fit(Op,sup2mat(O[key+side]),tags,ops,reg); rs.append(res)
            for t,v,z in zip(tags,c,s):
                if t: put(t,v,abs(v)*z)
        for x in (1,2):
            A=P[f'e{side}{x}'].grad.double(); rho=sup2mat(torch.einsum('abcdef,'+('f' if x==1 else 'e')+'->abcd'+('e' if x==1 else 'f'),O['c'+side],TR))
            Z=[]
            for c in range(3):
                Op=sup2mat(A[c]); bs=[np.kron(np.eye(16),SO[c].numpy())]+([np.eye(32)] if c==1 else []); e,u=np.linalg.eigh((rho+rho.T)/2); w=(u*np.sqrt(np.clip(e,0,None)+reg/32))@u.T
                B=np.stack([(b@w).ravel() for b in bs],1); cf=np.linalg.lstsq(B,(Op@w).ravel(),rcond=None)[0]; Z.append(cf)
            # -(cx SxSx' + cz SzSz' + cy iSy iSy') on the bond between rows i and r, and a field on r
            lo=min(i,r); cx=(Z[0][0]+Z[2][0])/2; put((lo,((0,'z'),(1,'z'))),-Z[1][0],1e9); put((lo,((0,'+'),(1,'+'))),-cx/2,1e9); put((r,((0,'z'),)),-Z[1][1],1e9)
    main={}
    for y in range(2,W-2):
        main[y,((0,'z'),(W,'z'))]=-1.; main[y,((0,'+'),(W,'+'))]=-.5
        if y+1<W-2: main[y,((0,'z'),(1,'z'))]=-1.; main[y,((0,'+'),(1,'+'))]=-.5
    top=sorted((t for t in co if t not in main),key=lambda t:-wt[t])[:keep]
    if keys is not None: top=[t for t in keys if t in co]
    for t in top: main[t]=main.get(t,0)+co[t]
    if verbose: print('fit residuals',np.round(rs,3),'strings',len(co),'kept',len(top),'smallest kept',wt[top[-1]])
    feedback.keys=top; return main
def tolist(m): return [[y,list(ops),float(c)] for (y,ops),c in m.items()]
if __name__=='__main__':
    W=int(sys.argv[1]); m=int(sys.argv[2]); t=time.time()
    S=optimise(W,neel_strings(W),[(m,10)]); st=St(S); print('fixed point steps',st.k,time.time()-t); O=rdms(st); print('rdms',time.time()-t)
    print('trace',float(torch.einsum('abcdefgh,a,b,c,d,e,f,g,h->',O['bB'],*[TR]*8)),'bond',st.pair((0,3),(1,3)))
    print('plain',total(st,[torch.eye(16,dtype=T64)]*4,O)); G,th=optimise_gates(O,MS,iters=15); print('gates',total(st,G,O),time.time()-t)
    H=feedback(O,G,W,verbose=True); print(len(H),time.time()-t); pickle.dump((H,th),open(sys.argv[3],'wb'))
    H2=Mpo(W,tolist(H)); print('states',[len(o) for o in H2.out])
