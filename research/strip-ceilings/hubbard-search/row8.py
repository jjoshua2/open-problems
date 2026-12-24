"""experiment: a strip of H rows (half of them stored) with the same couplings on its edge; energy with the two edges taken as independent. row8.py H "PLAN" out"""
import sys,types,pickle,copy
m=types.ModuleType('m'); exec(compile(open('t1.py').read(),'run','exec'),m.__dict__); np=m.np; W=8
H=int(sys.argv[1]); plan=eval(sys.argv[2]); th,st,A,C=m.unpack(); N=7*H; n=H//2*W; t0=m.time.time()
def ham(strings,cut):
    Q=m.strip_hamiltonian(strings,cut); return Q+[Q[W+k%W] for k in range(n-2*W)]
def random_left(A0,n,N,mm,seed=0,wN=2,Jmax=3):
    rng=np.random.default_rng(seed); A=[dict(a) for a in A0]; dim={r:v.shape[1] for (l,r),v in A[-1].items()}
    for k in range(len(A),n):
        d={}
        for l,x in dim.items():
            for r in m.nxt(l):
                if r[1]<=Jmax and abs(r[0]-N*(k+1)/(2*n))<=wN: d[r]=d.get(r,0)+x
        tot=sum(d.values()); d={r:max(1,min(x,int(mm*x/tot)+1)) for r,x in d.items()}; a={}
        for r,x in d.items():
            ls=[l for l in m.prv(r) if l in dim and l[1]>=0]; f=sum(dim[l] for l in ls); x=min(x,f); d[r]=x; M=np.linalg.qr(rng.normal(size=(f,x)))[0]; c=0
            for l in ls: a[l,r]=M[c:c+dim[l]]; c+=dim[l]
        A.append(a); dim=d
    C={r:rng.normal(size=(x,dim[N-r[0],r[1]])) for r,x in dim.items() if (N-r[0],r[1]) in dim}; return A,C
class H2(m.Half):
    def __init__(S,Q,N): super().__init__(Q,N); S.n=len(Q)
if H>4: A,C=random_left(A,n,N,100)
h=H2(ham(st,.03),N); h.start(A,C); print('middle %.4f'%h.middle(30),h.size(n),flush=True)
def value(h):
    Q0=ham({},.03) if 0 else None; g=H2(plain,N); g.start(h.A,h.C); L=g.L[n]; R=g.mirror(L); X,Y=L.X[m.CT],R.X[m.CT]; e=0.
    for (r1,r),x in X.items():
        if r in g.C and (r1,r) in Y and r1 in g.C: y=Y[r1,r]; e+=2*float(np.vdot(g.C[r1],(x.reshape(-1,x.shape[2])@g.C[r]).reshape(len(x),-1)@y.reshape(-1,y.shape[2])))
    for r,c in g.C.items():
        if r in L.H: e+=float(np.vdot(c,L.H[r]@c))
        if r in R.H: e+=float(np.vdot(c,c@R.H[r]))
    return e
# plain Hamiltonian of rows one to H-2 only: no strings on row zero
E={}; keys={k:0. for k in st}
plain=[]
Q=m.strip_hamiltonian(st,.03)
for k in range(n):
    if k<W: S=m.Site(); S.op={m.CT:{m.CT:[(-1,None)]}}; S.op={}; plain.append(S)
    else:
        q=Q[W+k%W]; S=m.Site(); S.__dict__.update({x:y for x,y in q.__dict__.items() if x!='memo'}); S.memo={}
        plain.append(S)
# row one of the plain Hamiltonian starts with no channels: build them row by row
unit=lambda w,i: np.eye(w)[i]
for x in range(W):
    S=plain[W+x]; w=x; S.cut=False; S.p0=S.p1=slice(None); c=np.zeros(w)
    if x: c[w-1]+=1
    if x==W-1: c[0]+=1
    S.op={m.CT:{m.CT:[(-1,np.eye(w,w+1))]}} if w else {}; S.en={m.CT:[(6,m.D6*c),(7,m.D7*c)]} if w else {}; S.st={m.CT:[(4,m.C4*unit(w+1,w)),(5,m.C5*unit(w+1,w))]}
for i,(D,p,k) in enumerate(plan):
    e=h.cycle(D,p,k); print((D,p,k),h.size(n),'effective %.6f'%e[1],'lost %.1e'%h.maxlost,'%.0fs'%(m.time.time()-t0),end=' ',flush=True)
    if D>=250:
        er=value(h); P=m.Proof(h.A[:2*W],{},N,lambda *a:None) if 0 else None
        # densities of row zero from the state: right environment of bond 16 as a density
        class Q2(m.Proof):
            def __init__(S,A,C,N):
                S.n=2*W; S.N=N; S.memo={}; S.A=[{q:v.astype(float) for q,v in a.items()} for a in A]; S.iso=[0.]*n; S.gl=[m.grp(a,0) for a in S.A]; S.gr=[m.grp(a,1) for a in S.A]; S.nA=[{q:m.nf(v) for q,v in a.items()} for a in S.A]; S.dim=[{m.O0:1}]+[{r:v.shape[1] for (l,r),v in a.items()} for a in S.A]; S.off=0.
                S.R=[None]*(n+1); S.R[n]={m.O0:([()],{(r,r):(c@c.T).astype(float)[:,None,:] for r,c in C.items()},np.zeros(1),np.ones(1))}
                for k in range(n-1,-1,-1): S.R[k]=S.step(True,k,S.R[k+1],[-1])
        P=Q2(h.A,h.C,N); G=[m.gate(x) for x in th]; es,_,g=m.seam_energy(G,P); print('rows %.4f seam %.4f'%(er,es),'E per site %.6f'%((er+es)/(8*H)),'%.0fs'%(m.time.time()-t0),end='',flush=True)
    print(flush=True)
if len(sys.argv)>3: pickle.dump(dict(A=h.A,C=h.C),open(sys.argv[3],'wb'))
