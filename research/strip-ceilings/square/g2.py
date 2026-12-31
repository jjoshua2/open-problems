from seam import *
def sup(G,k):  # superoperator of a k-spin orthogonal gate: legs out[k], in[k], each leg 2*bra+ket
    d=2**k; X=torch.einsum('ab,cd->acbd',G,G).reshape([2]*(4*k))   # out bra, out ket, in bra, in ket
    p=[]
    for blk in(0,2*k):
        for i in range(k): p+=[blk+i,blk+k+i]
    return X.permute(p).reshape([4]*(2*k))
TR=torch.tensor([1.,0,0,1.],dtype=T64)
def rdms(st,Ms):
    W=st.W;B,b,r=W-1,W-2,W-3; Mv,Md=Ms['v'],Ms['d']; O={}
    O['cB']=st.rdm([(0,B),(1,B),(2,B),(3,B),(1,b),(2,b)]); O['cT']=st.rdm([(0,0),(1,0),(2,0),(3,0),(1,1),(2,1)])
    O['bB']=st.rdm([(i,B) for i in range(6)]+[(2,b),(3,b)]); O['bT']=st.rdm([(i,0) for i in range(6)]+[(2,1),(3,1)])
    mix=lambda c: sum(float(c[a])*SO[a] for a in range(3))
    for x in(1,2):
        O[f'eB{x}']=torch.stack([st.rdm([(i,B) for i in range(4)]+[(x,b)],{(x,r):mix(Mv[:,c])})+st.rdm([(i,B) for i in range(4)]+[(x,b)],{(x+1,r):mix(Md[c,:])}) for c in range(3)])
        O[f'eT{x}']=torch.stack([st.rdm([(i,0) for i in range(4)]+[(x,1)],{(x,2):mix(Mv[c,:])})+st.rdm([(i,0) for i in range(4)]+[(x,1)],{(x-1,2):mix(Md[:,c])}) for c in range(3)])
    return O
def opv(O): return O.reshape(4)   # value = sum O[bra,ket] rho
def seam_energy(O,G,Ms,parts=False):
    dt=G[0].dtype; dev=lambda x:x.to(dt); tr=TR.to(dt); s=[opv(o).to(dt) for o in SO]; M={k:torch.as_tensor(np.asarray(v),dtype=dt) for k,v in Ms.items()}
    Sg,Sf,S1,S2=[sup(g,4) for g in G]
    bond=lambda R,m: torch.einsum('ij,ai,bj,ab->',R,torch.stack(s),torch.stack(s),m)
    # core columns 1,2
    gl=torch.einsum('abcdefgh,a,b->cdefgh',Sg,tr,tr)      # out col1 (B,T); in B0 T0 B1 T1
    gr=torch.einsum('abcdefgh,c,d->abefgh',Sg,tr,tr)      # out col2 ; in B2 T2 B3 T3
    X=torch.einsum('uvabcd,acmnkl->uvbdmnkl',gl,dev(O['cB']))       # B1o T1o T0 T1 B2 B3 b1 b2
    X=torch.einsum('uvbdmnkl,bdpqrs->uvmnklpqrs',X,dev(O['cT']))    # + T2 T3 t1 t2
    X=torch.einsum('uvmnklpqrs,xympnq->uvxyklrs',X,gr)              # B1 T1 B2 T2 b1 b2 t1 t2
    X=torch.einsum('ABCDuvxy,uvxyklrs->ABCDklrs',Sf,X)
    Y=torch.einsum('abcdkABr,ABCDklrs->abcdCDls',S1,X); Y=torch.einsum('efghlCDs,abcdCDls->abcdefgh',S2,Y)  # col1 b B T t, col2 b B T t
    E1=0
    let='abcdefgh'
    def two(Y,i,j):
        e='abcdefgh'; return torch.einsum(e+','+','.join(c for k,c in enumerate(e) if k not in(i,j))+'->'+e[i]+e[j],Y,*[tr]*6)
    for c in(0,4):
        for i in range(3): E1=E1+bond(two(Y,c+i,c+i+1),M['v'])
    def across(Y):
        e=0
        for i in range(4): e=e+bond(two(Y,i,4+i),M['h'])
        for i in range(3): e=e+bond(two(Y,i+1,4+i),M['d'])
        return e
    E1=E1+across(Y)
    # exterior
    E3=0
    for x in(1,2):
        Sx=S1 if x==1 else S2; Fx=torch.einsum('abcdefgh,'+('c,d->abefgh' if x==1 else 'a,b->cdefgh'),Sf,tr,tr)
        for side in 'BT':
            A=dev(O['e'+side+str(x)]); P=torch.einsum('abcdef,'+('f' if x==1 else 'e')+'->abcd'+('e' if x==1 else 'f'),dev(O['c'+('T' if side=='B' else 'B')]),tr)
            a,b=('zacmnk','bdpqr') 
            RB,RT=(A,P) if side=='B' else (P,A)
            if side=='B':
                X=torch.einsum('uvabcd,zacmnk->zuvbdmnk',gl,RB); X=torch.einsum('zuvbdmnk,bdpqr->zuvmnkpqr',X,RT); X=torch.einsum('zuvmnkpqr,xympnq->zuvxykr',X,gr)
            else:
                X=torch.einsum('uvabcd,acmnk->uvbdmnk',gl,RB); X=torch.einsum('uvbdmnk,zbdpqr->zuvmnkpqr',X,RT); X=torch.einsum('zuvmnkpqr,xympnq->zuvxykr',X,gr)
            X=torch.einsum('ABuvxy,zuvxykr->zABkr',Fx,X); Z=torch.einsum('abcdkABr,zABkr->zabcd',Sx,X)
            Z=torch.einsum('zabcd,b,c,d->za' if side=='B' else 'zabcd,a,b,c->zd',Z,tr,tr,tr); E3=E3+torch.einsum('za,za->',Z,torch.stack(s))
    # bridge columns 2,3 (gates g01 g23 g45, f12 f34)
    fl=torch.einsum('abcdefgh,a,b->cdefgh',Sf,tr,tr); fr=torch.einsum('abcdefgh,c,d->abefgh',Sf,tr,tr)
    RB,RT=dev(O['bB']),dev(O['bT'])
    X=torch.einsum('uvabcd,acmnefkl->uvbdmnefkl',gl,RB); X=torch.einsum('uvbdmnefkl,bdpqghrs->uvmnefklpqghrs',X,RT)  # col1o, B2B3 B4B5 b2b3 T2T3 T4T5 t2t3
    X=torch.einsum('uvmnefklpqghrs,xyegfh->uvmnpqxyklrs',X,gr)          # col4o xy
    X=torch.einsum('ABCDmpnq,uvmnpqxyklrs->ABCDuvxyklrs',Sg,X)          # B2 T2 B3 T3
    X=torch.einsum('EFuvAB,ABCDuvxyklrs->EFCDxyklrs',fl,X); X=torch.einsum('GHCDxy,EFCDxyklrs->EFGHklrs',fr,X)
    Y=torch.einsum('abcdkEFr,EFGHklrs->abcdGHls',S2,X); Y=torch.einsum('efghlGHs,abcdGHls->abcdefgh',S1,Y)
    E2=across(Y)
    return (E1,E2,E3) if parts else E1+E2+E3
def total(st,G,Ms,O=None):
    O=O or rdms(st,Ms); W=st.W; b=bulk(st,range(2,W-2),Ms)
    return b, float(seam_energy(O,G,Ms))
def optimise_gates(O,Ms,th=None,iters=60,dt=torch.float32,log=False,noise=.05):
    iu=torch.triu_indices(16,16,1)
    if th is None: th=[noise*torch.randn(120,dtype=dt,generator=torch.Generator().manual_seed(i)) for i in range(4)]
    th=[t.clone().to(dt).requires_grad_(True) for t in th]
    def mk():
        G=[]
        for t in th:
            K=torch.zeros(16,16,dtype=dt).index_put((iu[0],iu[1]),t)*MASK[len(G)]; G.append(torch.linalg.matrix_exp(K-K.T))
        return G
    opt=torch.optim.LBFGS(th,lr=1,max_iter=iters,history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-7,tolerance_change=1e-9); n=[0]
    def f():
        opt.zero_grad(); e=seam_energy(O,mk(),Ms); e.backward(); n[0]+=1
        if log and n[0]%10==0: print(n[0],e.item(),flush=True)
        return e
    opt.step(f)
    with torch.no_grad(): return [g.double() for g in mk()],[t.detach() for t in th]

QS=None
def charges(par):
    q=np.zeros(1)
    for p in par: q=(q[:,None]+p*np.array([1.,-1.])).ravel()
    return q
GPAR=[[1,-1,-1,1],[1,-1,-1,1],[1,-1,1,-1],[1,-1,1,-1]]
MASK=[torch.tensor(np.abs(charges(p)[:,None]-charges(p)[None])<1e-9) for p in GPAR]
P1=[SO[0],SO[1]]; I2=torch.eye(2,dtype=T64)
def mat(X):  # legs (2*bra+ket) per site -> matrix [bra..., ket...]
    n=X.dim(); return X.reshape([2]*(2*n)).permute([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(2**n,2**n)
def kron(ops):
    r=torch.ones(1,1,dtype=T64)
    for o in ops: r=torch.kron(r,o)
    return r
def fit(Op,rho,basis,reg=1e-4):
    """least squares of Op by basis under rho: minimise tr rho (Op-sum c P)^2"""
    n=len(rho); e,u=torch.linalg.eigh((rho+rho.T)/2); w=u*torch.sqrt(e.clamp_min(0)+reg/n)
    B=torch.stack([(b@w).reshape(-1) for b in basis],1); y=(Op@w).reshape(-1)
    return torch.linalg.lstsq(B,y).solution
PAIR=[(a,b) for a in(0,1) for b in(0,1)]+[(2,2)]
TRI={'B':[((0,'b'),(0,'B'),(1,'B')),((0,'B'),(1,'B'),(2,'B')),((0,'B'),(1,'b'),(1,'B')),((0,'B'),(1,'B'),(2,'b')),((0,'b'),(1,'b'),(1,'B')),((0,'b'),(0,'B'),(1,'b'))],
     'T':[((0,'B'),(1,'B'),(1,'b')),((0,'B'),(1,'B'),(2,'B')),((0,'B'),(0,'b'),(1,'B')),((0,'b'),(1,'B'),(2,'B')),((0,'B'),(0,'b'),(1,'b')),((0,'b'),(1,'B'),(1,'b'))]}
T3=[q for q in __import__('itertools').product(range(3),repeat=3) if q.count(2)%2==0]
def tri_basis(par):
    out=[[((1,1,1),1.)]]
    for z in range(3):
        i,j=[k for k in range(3) if k!=z]; g=-1. if (par[i]+par[j])%2==0 else 1.
        q0=[0,0,0]; q0[z]=1; q2=[2,2,2]; q2[z]=1; out.append([(tuple(q0),1.),(tuple(q2),g)])
    return out
def feedback(O,G,Ms,W):
    """two-spin strip Hamiltonian closest to the exact derivative of the total energy with respect to the strip state"""
    P={k:v.to(torch.float32).requires_grad_(True) for k,v in O.items()}
    seam_energy(P,[g.float() for g in G],Ms).backward()
    mod=Model(W); mod.h=[NEEL for _ in range(W)]
    H=np.zeros((W,3,3));V=np.zeros((W,3,3));D=np.zeros((W,3,3));F=np.zeros((W,3))
    def add(arr,coef): arr+=coef
    TT={(sd,ti):np.zeros((3,3,3)) for sd in 'BT' for ti in range(6)}
    for side in 'BT':
        o,i,r=(W-1,W-2,W-3) if side=='B' else (0,1,2)
        for key,sites in (('c',[(0,o),(1,o),(2,o),(3,o),(1,i),(2,i)]),('b',[(k,o) for k in range(6)]+[(2,i),(3,i)])):
            Op=mat(P[key+side].grad.double()); Op=(Op+Op.T)/2; rho=mat(O[key+side]); n=len(sites); basis=[torch.eye(2**n,dtype=T64)]; tag=[None]
            def op(d): return kron([d.get(k,I2) for k in range(n)])
            for k,(x,y) in enumerate(sites):
                basis.append(op({k:SO[1]})); tag.append((F,y,[((1,),1.)]))
            for k,(x,y) in enumerate(sites):
                for l,(X,Y) in enumerate(sites):
                    arr=None
                    if (X,Y)==(x+1,y): arr=(H,y)
                    if (X,Y)==(x,y+1): arr=(V,Y)
                    if (X,Y)==(x+1,y-1): arr=(D,Y)
                    if arr:
                        g=-1. if (x+y+X+Y)%2==0 else 1.
                        basis.append(op({k:SO[1],l:SO[1]})); tag.append((*arr,[((1,1),1.)])); basis.append(op({k:SO[0],l:SO[0]})+g*op({k:SO[2],l:SO[2]})); tag.append((*arr,[((0,0),1.),((2,2),g)]))
            for ti,t in enumerate(TRI[side]):
                for x0 in range(-1,5):
                    pl=[(x0+x,i if l=='b' else o) for x,l in t]
                    if all(p in sites for p in pl):
                        ks=[sites.index(p) for p in pl]
                        for lst in tri_basis([sum(sites[k]) for k in ks]):
                            basis.append(sum(cf*op({k:SO[a] for k,a in zip(ks,q)}) for q,cf in lst)); tag.append((TT,(side,ti),lst))
            c=fit(Op,rho,basis).numpy()
            for t,v in zip(tag,c):
                if t:
                    for q,cf in t[2]: t[0][t[1]][q]+=cf*v/2
        for x in(1,2):
            A=P[f'e{side}{x}'].grad.double(); full=O['c'+side]; rho=mat(torch.einsum('abcdef,'+('f' if x==1 else 'e')+'->abcd'+('e' if x==1 else 'f'),full,TR))
            basis=[torch.eye(32,dtype=T64)]+[torch.kron(torch.eye(16,dtype=T64),SO[a]) for a in range(3)]
            for c in range(3):
                Op=mat(A[c]); cf=fit(Op,rho,[basis[0],basis[1+c]]).numpy(); cc=np.zeros(4); cc[0]=cf[0] if c==1 else 0; cc[1+c]=cf[1]; cf=cc   # sum_c V^c (cf0 + cf_{1+a} S_i^a);  V^c = sum_a' M S_r^a'
                Mv,Md=np.asarray(Ms['v']),np.asarray(Ms['d'])
                if side=='B': add(F[r],(Mv[:,c]+Md[c,:])*cf[0]/2)
                else: add(F[r],(Mv[c,:]+Md[:,c])*cf[0]/2)
                for a in range(3):
                    if side=='B': V[i][:,a]+=Mv[:,c]*cf[1+a]/2; D[r][a,:]+=Md[c,:]*cf[1+a]/2
                    else: V[r][a,:]+=Mv[c,:]*cf[1+a]/2; D[i][:,a]+=Md[:,c]*cf[1+a]/2
    clean=lambda M: M*np.array([[1,1,0],[1,1,0],[0,0,1.]])
    for y in range(W):
        if y in(0,1,W-2,W-1): mod.h[y]=clean(H[y])
        if y in(1,2,W-2,W-1): mod.v[y]=clean(V[y])
        if y in(0,1,W-3,W-2): mod.d[y]=clean(D[y])
        F[y][2]=0; mod.f[y]=F[y]
    for (side,ti),t in TT.items():
        p=[x*W+((W-2 if l=='b' else W-1) if side=='B' else (1 if l=='b' else 0)) for x,l in TRI[side][ti]]
        mod.tri.append([p[1]%W,p[1]-p[0],p[2]-p[1],t])
    return mod
def blend(a,b,t):
    m=Model(a.W); mix=lambda p,q: None if p is None else (1-t)*p+t*q
    m.h=[mix(p,q) for p,q in zip(a.h,b.h)];m.v=[mix(p,q) for p,q in zip(a.v,b.v)];m.d=[mix(p,q) for p,q in zip(a.d,b.d)];m.f=[mix(p,q) for p,q in zip(a.f,b.f)]; return m
