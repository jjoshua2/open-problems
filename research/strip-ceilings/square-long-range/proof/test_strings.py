"""strings of rotations on a small random strip against a state vector: python test_strings.py run.py"""
import sys,importlib.util,itertools,numpy as np,math
sp=importlib.util.spec_from_file_location('prog',sys.argv[1]); P=importlib.util.module_from_spec(sp); sp.loader.exec_module(P)
rng=np.random.default_rng(3); P.say=lambda *a:None
def strip(H):
    even=[[-2,1],[0,2],[2,1]]; odd=[[-1,2],[1,2]]; dims=[odd if y%2==0 else even for y in range(H)]; A=[]
    for y in range(H):
        l,r=dict(dims[y-1]),dict(dims[y]); a={}
        for q in l:
            for s in (0,1):
                c=(q+(1-2*s)*(-1)**y)*(-1 if y==H-1 else 1)
                if c in r: a[s,q,c]=rng.normal(size=(l[q],r[c]))
        A.append(a)
    return P.Strip(dims,A)
def dense(st):
    out=[]
    for y in range(st.H):
        a=np.zeros((2,st.D[y-1],st.D[y]))
        for s in (0,1):
            for o,i,m,_ in st.B[y,1][s][0]: a[s][o,i]=m
        out.append(a)
    return out
def brute(st,cp,row,opens,flips,pats,lo,hi):
    """state vector (left bond, spins, right bond), right bond weighted by the root of rho"""
    A=dense(st); w,v=np.linalg.eigh(st.R); psi=np.eye(st.D[-1])[:,None,:]; sites=[]
    for x in range(lo,hi+1):
        for y in range(st.H): psi=np.einsum('aib,sbc->aisc',psi,A[y]).reshape(psi.shape[0],-1,A[y].shape[2]); sites.append((x,row(y)))
    psi=(psi@(v*np.sqrt(np.clip(w,0,None)))).transpose(1,0,2).reshape([2]*len(sites)+[-1]); out=[]; J=np.array([[0.,1],[-1,0]]); n=len(opens)
    for p in pats:
        t=psi
        for k,s in enumerate(sites):
            if s in opens: continue
            al=-2*sum(d*cp.J(f,s) for d,f in zip(p,flips))
            if al: t=np.moveaxis(np.tensordot(math.cos(al)*np.eye(2)+math.sin(al)*J,t,(1,k)),0,k)
        ax=[sites.index(o) for o in opens]; rest=[i for i in range(psi.ndim) if i not in ax]      # F[s,s'] = <psi| |s'><s| t> = sum t[s] psi[s']
        out.append(np.transpose(t,ax+rest).reshape(2**n,-1)@np.transpose(psi,ax+rest).reshape(2**n,-1).T)
    return np.array(out)
worst=0.
for H,R,r in ((2,1,1),(2,1,2),(4,1,2)):
    st=strip(H); cp=P.Couplings([[d,a,b,float(rng.normal()*.4)] for d in range(R+1) for a in range(r) for b in range(a,r) if a!=b or d%2==0]); R=cp.R
    cases=[([(0,0),(1,0),(2,0)],[(0,0),(1,0),(2,0)]),([],[(0,1),(0,0)]),([(0,1),(1,1)],[]),([(0,0),(1,0),(1,1)],[(0,0),(1,0)]),([(0,0),(1,0)],[(0,0),(1,0),(1,1)]),([(1,0),(0,0)],[(1,1),(0,0)])]
    for name in 'tb':
        E=P.Edge(st,cp,name)
        for op,fl in cases:
            n=len(fl); pats=np.array(list(itertools.product((-1,0,1),repeat=n)),int).reshape(3**n,n); xs=[x for x,_ in fl]; lo=min([x-R for x in xs]+[x for x,_ in op]); hi=max([x+R for x in xs]+[x for x,_ in op])
            if H*(hi-lo+1)>16: continue
            if n: F,err=E.table(op,fl)
            else: F,err=E.strings(op,fl,pats)
            f0=sorted(fl); q=[fl.index(x) for x in f0]; G=E.strings(op,f0,pats[:,q])[0] if n else F
            B=brute(st,cp,E.row,op,fl,pats,lo,hi); d=max(np.abs(F-B).max(),np.abs(G-B).max()); (d>1e-12 and print(np.abs(F-B).max(),np.abs(G-B).max(),np.abs(F-B).max((1,2)),np.abs(B-B[::-1].transpose(0,2,1)).max())); worst=max(worst,d); print(H,name,'open',op,'flips',fl,'difference %.1e'%d,'largest entry %.2f'%np.abs(B).max(),'bound %.0e'%err)
print('largest difference %.1e'%worst); assert worst<1e-12
