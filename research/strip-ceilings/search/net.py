"""Generic strips joined by gates. A lattice is given by its bonds; every bond is measured after the gates by building its light cone."""
from u1 import *; from dens import St,T64; import torch, itertools, sys, pickle, opt_einsum as oe, os
torch.set_num_threads(int(os.environ.get('TH','1')))
SO=[torch.tensor([[0,.5],[.5,0]],dtype=T64),torch.tensor([[.5,0],[0,-.5]],dtype=T64),torch.tensor([[0,.5],[-.5,0]],dtype=T64)]
SS=sum((1. if a<2 else -1.)*torch.outer(SO[a].reshape(4),SO[a].reshape(4)) for a in range(3)); TR=torch.tensor([1.,0,0,1.],dtype=T64)
def perm_op(p):
    n=len(p); M=np.zeros((2**n,2**n))
    for i in range(2**n):
        b=[(i>>(n-1-k))&1 for k in range(n)]; j=0
        for k in range(n): j=2*j+b[p[k]]
        M[j,i]=1
    return M
_gen={}
def generators(n):
    """orthonormal real antisymmetric matrices on n spins that commute with all spin rotations"""
    if n not in _gen:
        V=[]
        for p in itertools.permutations(range(n)):
            M=perm_op(p); K=(M-M.T).ravel()
            if K.any(): V.append(K)
        V=np.array(V); 
        G=V@V.T; e,u=np.linalg.eigh(G); k=e>1e-9*e.max(); _gen[n]=torch.tensor(((u[:,k]/np.sqrt(e[k])).T@V).reshape(-1,2**n,2**n))*2**(n/2)
    return _gen[n]
def sup(G,n):
    X=torch.einsum('ab,cd->acbd',G,G).reshape([2]*(4*n)); p=[]
    for blk in (0,2*n):
        for i in range(n): p+=[blk+i,blk+n+i]
    return X.permute(p).reshape([4]*(2*n))
class Kagome:
    """strips of H cells; period two columns of cells; 6H sites a period. Sites (x,y,l), l = 0,1,2 for A,B,C."""
    def __init__(S,H):
        S.H=H; loc=[(0,-1,2)]
        for x in (0,1):
            for y in range(H):
                for l in range(3):
                    if l==2 and y==H-1 and x==0: continue
                    loc.append((x,y,l))
        S.loc=sorted(loc); S.idx={s:i for i,s in enumerate(S.loc)}; S.n=len(loc); assert S.n==6*H
    def where(S,s):
        """global site -> (strip, position along the strip)"""
        x,y,l=s; p,c=divmod(x,2)
        for k in (y//S.H,y//S.H+1):
            t=(c,y-k*S.H,l)
            if t in S.idx: return k,p*S.n+S.idx[t]
        raise KeyError(s)
    def site(S,k,p):
        q,i=divmod(p,S.n); x,y,l=S.loc[i]; return (x+2*q,y+k*S.H,l)
    def shift(S,s,t): return (s[0]+2*t,s[1],s[2])
    def bonds(S):
        """one period of one strip and its upper seam: 12 H bonds"""
        out=[]
        for x in (0,1):
            for y in range(S.H):
                for d in (0,1):
                    A,B,C=(x,y,0),(x-d,y,1),(x,y-d,2); out+=[(A,B),(A,C),(B,C)]
        return out
class Net:
    def __init__(S,lat,layers):
        """layers: list of layers; a layer is a list of gates; a gate is a list of sites; every gate is repeated with the period"""
        S.lat=lat; S.layers=layers; S.gid=[(i,j) for i,l in enumerate(layers) for j in range(len(l))]; S.gn=[len(layers[i][j]) for i,j in S.gid]
        base=lambda s: (s[0]%2,(s[1]) ,s[2])
        S.on=[]     # per layer: residue site -> (gate, leg, period)
        for l in layers:
            m={}
            for j,g in enumerate(l):
                for k,s in enumerate(g): r=(s[0]%2,s[1],s[2]); assert r not in m,'gates of one layer overlap'; m[r]=(j,s[0]//2)
            S.on.append(m)
        S.touched={r for m in S.on for r in m}; S.plain=[]; S.cones=[]
        H=lat.H
        for a,b in lat.bonds():
            # move the bond so that a seam it belongs to is the seam between strip 0 and strip 1 (rows H-1 / H)
            done=False
            for t in (0,H):
                q=[(s[0],s[1]+t,s[2]) for s in (a,b)]
                if any((s[0]%2,s[1],s[2]) in S.touched for s in q): S.cones.append(S.cone(q)); done=True; break
            if not done:
                (k1,p1),(k2,p2)=lat.where(a),lat.where(b); assert k1==k2,'a bond between strips is not covered by a gate'; S.plain.append((k1,min(p1,p2),max(p1,p2)))
        S.need={}
        for c in S.cones:
            for side in c['side']: S.need[side]=None
    def cone(S,q):
        lab=itertools.count(); cur={}; ops=[]; terms=[]
        i,j=next(lab),next(lab); cur={q[0]:i,q[1]:j}; terms.append(('SS',(i,j)))
        for L in reversed(range(len(S.layers))):
            hit={}
            for s in list(cur):
                r=(s[0]%2,s[1],s[2])
                if r in S.on[L]: g,p0=S.on[L][r]; hit[(g,s[0]//2-p0)]=1
            for g,t in hit:
                leg=[(s[0]+2*t,s[1],s[2]) for s in S.layers[L][g]]; out=[]; inn=[]
                for s in leg:
                    if s in cur: out.append(cur.pop(s))
                    else: o=next(lab); terms.append(('TR',(o,))); out.append(o)
                for s in leg: n=next(lab); cur[s]=n; inn.append(n)
                terms.append((('G',S.gid.index((L,g))),tuple(out+inn)))
        side=[]
        ks={}
        for s,l in cur.items():
            k,p=S.lat.where(s); ks.setdefault(k,[]).append((p,l))
        for k,v in ks.items():
            v.sort(); m=v[0][0]//S.lat.n*S.lat.n; key=tuple(p-m for p,_ in v); side.append(key); terms.append((('R',key),tuple(l for _,l in v)))
        return dict(terms=terms,side=side)
    def info(S): return dict(cones=len(S.cones),plain=len(S.plain),densities=sorted({len(k) for k in S.need}),count=len(S.need))
    def compile(S,dt=torch.float32):
        S.dt=dt
        for c in S.cones:
            sh=[]; a=[]
            for name,ix in c['terms']: sh.append(tuple([4]*len(ix))); a.append(ix)
            args=[]
            for s,ix in zip(sh,a): args+=[np.empty(s,dtype=np.int8) if len(s)<13 else np.broadcast_to(np.int8(0),s),ix]
            path,inf=oe.contract_path(*args,(),optimize='auto-hq' if len(a)<14 else 'auto'); c['path']=path; c['cost']=float(inf.opt_cost); c['big']=float(inf.largest_intermediate); c['ix']=a
            eq,_,_=oe.parser.parse_einsum_input(tuple(args)+((),)) if False else (None,None,None)
        return [(c['cost'],c['big']) for c in S.cones]
    def energy(S,O,G):
        """seam energy of one period; O: densities by key, G: list of gate matrices"""
        dt=S.dt; sg=[sup(g.to(dt),n) for g,n in zip(G,S.gn)]; e=0; ss=SS.to(dt); tr=TR.to(dt)
        for c in S.cones:
            x=[]
            for name,ix in c['terms']:
                x+=[ss if name=='SS' else tr if name=='TR' else sg[name[1]] if name[0]=='G' else O[name[1]].to(dt),ix]
            e=e+oe.contract(*x,(),optimize=c['path'],backend='torch')
        return e
    def densities(S,st):
        O={}; n=S.lat.n
        for k in sorted(S.need,key=lambda k:-len(k)):
            sup_=next((q for q in O if set(k)<=set(q)),None)
            if sup_ is not None and len(sup_)<=len(k)+3:
                X=O[sup_]
                for i in reversed(range(len(sup_))):
                    if sup_[i] not in k: X=torch.tensordot(X,TR,dims=([i],[0]))
                O[k]=X
            else: O[k]=st.rdm([divmod(p,n) for p in k])
        return O
    def plain_energy(S,st):
        n=S.lat.n; e=0
        for k,p,q in S.plain: m=p//n*n; e+=float(torch.einsum('ab,ab->',st.rdm([divmod(p-m,n),divmod(q-m,n)]),SS))
        return e
    def total(S,st,O,G): return (S.plain_energy(st)+float(S.energy(O,G)))/S.lat.n
    def gates(S,th): return [torch.linalg.matrix_exp(torch.tensordot(t.double(),generators(n),dims=([0],[0]))) for t,n in zip(th,S.gn)]
    def start(S,noise=.05,seed=0):
        g=torch.Generator().manual_seed(seed); return [noise*torch.randn(len(generators(n)),dtype=T64,generator=g) for n in S.gn]
    def optimise(S,O,th,iters):
        th=[t.clone().double().requires_grad_(True) for t in th]; opt=torch.optim.LBFGS(th,lr=1,max_iter=iters,history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-7,tolerance_change=1e-9)
        O={k:v.to(S.dt) for k,v in O.items()}
        def f(): opt.zero_grad(); e=S.energy(O,S.gates(th)); e.backward(); return e
        opt.step(f); return [t.detach() for t in th]
# ---------- couplings of the strip: derivative of the energy as short strings ----------
CH={'z':0,'+':1,'-':-1}; D1={'z':np.diag([.5,-.5]),'+':np.array([[0,1.],[0,0]]),'-':np.array([[0,0],[1.,0]]),'i':np.eye(2)}
def words(n):
    out=[]
    for w in itertools.product('z+-',repeat=n):
        if sum(CH[o] for o in w): continue
        f=[o for o in w if o!='z']
        if f and f[0]=='-': continue
        out.append(w)
    return out
def mat(X):
    n=X.dim(); return X.reshape([2]*(2*n)).permute([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(2**n,2**n).double().numpy()
def basis(key,n,ok,cache={}):
    """spin-rotation invariant products of pairs: S.S and (S.S)(S.S) on sites that satisfy ok; as lists of strings"""
    if key in cache: return cache[key]
    m=len(key); out=[]
    def dense(strs):
        M=0
        for pos,w,c in strs:
            K=np.ones((1,1)); d=dict(zip(pos,w))
            for i in range(m): K=np.kron(K,D1[d.get(i,'i')])
            M=M+c*(K+K.T if any(o!='z' for o in w) else K)
        return M
    pair=lambda i,j: [((i,j),('z','z'),1.),((i,j),('+','-'),.5)]
    for i,j in itertools.combinations(range(m),2):
        if ok([key[i],key[j]]): out.append(pair(i,j))
    for q in itertools.combinations(range(m),4):
        if not ok([key[i] for i in q]): continue
        for (a,b),(c,d) in (((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))):
            t=[]
            comp=[('z','z',1.),('+','-',.5),('-','+',.5)]
            for u in comp:
                for v in comp:
                    w=[None]*4; w[a],w[b],w[c],w[d]=u[0],u[1],v[0],v[1]
                    f=[o for o in w if o!='z']
                    if f and f[0]=='-': continue
                    t.append((q,tuple(w),u[2]*v[2]))
            out.append(t)
    cache[key]=[(t,dense(t)) for t in out]; return cache[key]
FULL=bool(int(os.environ.get('FULL','0')))
def feedback(net,O,G,keep=40,reg=1e-3,span=1,verbose=False,keys=None):
    n=net.lat.n; P={k:v.to(net.dt).requires_grad_(True) for k,v in O.items()}; net.energy(P,G).backward(); co={}; wt={}; rs=[]
    def ok(ps):
        s=[net.lat.site(0,p) for p in ps]; xy=[(2*a+(l==1),2*b+(l==2)) for a,b,l in s]; r=max((u[0]-v[0])**2+(u[1]-v[1])**2+(u[0]-v[0])*(u[1]-v[1]) for u in xy for v in xy); return FULL or r<=(9 if len(ps)==2 else 7)
    for key,p in P.items():
        if p.grad is None or len(key)<2: continue
        Op=mat(p.grad); Op=(Op+Op.T)/2; rho=mat(O[key]); d=len(rho); e,u=np.linalg.eigh((rho+rho.T)/2); w=(u*np.sqrt(np.clip(e,0,None)+reg/d))@u.T
        bs=basis(key,n,ok)
        if not bs: continue
        B=np.stack([np.eye(d).ravel()@np.kron(np.eye(d),w) if False else w.ravel()]+[(o@w).ravel() for _,o in bs],1); y=(Op@w).ravel(); s=np.linalg.norm(B,axis=0); c=np.linalg.solve((B/s).T@(B/s)+1e-7*np.eye(B.shape[1]),(B/s).T@y)/s
        y0=y-B[:,0]*(B[:,0]@y)/s[0]**2; rs.append((float(np.linalg.norm(B@c-y)),float(np.linalg.norm(y0))))
        for (t,_),v,z in zip(bs,c[1:],s[1:]):
            m=key[t[0][0][0]]//n*n; pos=tuple(key[i]-m for i in t[0][0]) if len(t[0][0])==2 else tuple(key[i]-m for i in t[0][0]); tag=(pos,tuple((w_,c_) for _,w_,c_ in t)); co[tag]=co.get(tag,0)+v; wt[tag]=wt.get(tag,0)+abs(v)*z
    main={}
    for k,p,q in net.plain: m=p//n*n; main[((p-m,q-m),(( ('z','z'),1.),(('+','-'),.5)))]=1.
    top=sorted((t for t in co if t not in main),key=lambda t:-wt[t])[:keep] if keys is None else [t for t in keys if t in co]; feedback.keys=top
    for t in co:
        if t in main: main[t]+=co[t]
    for t in top: main[t]=co[t]
    if verbose: print('fit: left over / size',np.round(rs,4).tolist() if len(rs)<14 else np.round([sum(r[0]**2 for r in rs)**.5,sum(r[1]**2 for r in rs)**.5],4),'terms',len(co),'kept',len(top))
    return main
def strings(H,n):
    out={}
    for (pos,ws),c in H.items():
        for w,cf in ws:
            k=(pos[0],tuple((p-q,o) for p,q,o in zip(pos,(pos[0],)+pos[:-1],w))); out[k]=out.get(k,0)+c*cf
    return [[y,list(o),float(c)] for (y,o),c in out.items()]
def strip_model(lat):
    """every bond inside the strip with weight one"""
    H={}; n=lat.n
    for a,b in lat.bonds():
        (k1,p1),(k2,p2)=lat.where(a),lat.where(b)
        if k1==k2: p,q=sorted((p1,p2)); m=p//n*n; H[((p-m,q-m),((('z','z'),1.),(('+','-'),.5)))]=1.
    return H
def bowties(H):
    """the site C between two strips with its two triangles; C(0,H-1) belongs to the upper strip, C(1,H-1) to the lower one"""
    return [[(x,H-1,2),(x,H-1,0),(x,H-1,1),(x,H,0),(x-1,H,1)] for x in (0,1)]
