"""kagome 16 sites: heavy ball for L at fixed X, then the joint Anderson search of the floors thread.  python ksearch.py OUT.pkl HEAVY ROUNDS [START.pkl]"""
import sys,time,os; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from fromnpz import *; import math
import run as R0, search as SE
def eigs32(rho): return {q:np.linalg.eigh(x.astype(np.float32)) for q,x in rho.items()}
def lnL(rho,clip):
    e=eigs32(rho); top=max(float(w[-1]) for w,_ in e.values()); return {q:(v*np.log(np.maximum(w.astype(float),clip*top)).astype(np.float32))@v.T for q,(w,v) in e.items()},e
def make(T=None):
    lattice,P,c,cells,_,cold=R0.NAMES['kagome16']; p=Problem(lattices.get(lattice),[(P,c)],level=3,dt=np.float32); return p
def from_cert(p):
    h,X=load(__import__('os').environ['KAG_ENT']+'/kagome16.npz'); at={(tuple(map(tuple,R)),tuple(map(tuple,Q))):x for (i,j,R,Q),x in zip(h['overlaps'],X)}
    p.start(h['T'][0]); p.X=[{q:x.astype(np.float32) for q,x in at[tuple(R),tuple(m[y] for y in R)].items()} for i,j,R,m in p.overlaps]
def onlyL(p,A0,L):
    C=p.C[0]; idx,par,w=C.regions[C.at_A]; M={S:x.copy() for S,x in A0.items()}; SE.raise_(C.R,w,len(idx),L,M); spec=C.spectra(M); top=max(float(w_[-1]) for _,_,w_,_ in spec)
    z=math.log(sum((S+1)*np.exp(w_.astype(float)-top).sum() for S,_,w_,_ in spec))+top; r=SE.lower(C.R,w,len(idx),C.state(spec,z)); return z,r,spec
def heavy(p,n,clip=1e-6,log=print):
    C=p.C[0]; T=math.exp(p.lt[0]); keep=p.L[0]; p.L[0]=C.zero(len(C.A)); A0=p.exponent(0,p.operators()); L=keep; last=L; t0=time.time()
    for k in range(n):
        z,r,spec=onlyL(p,A0,L); new,e=lnL(r,clip); a,b=(1.,0.) if k==0 or k>=n-2 else (1.3,0.) if k<3 else (2.9,.5); d=max(float(abs(new[q]-L[q]).max()) for q in L)
        L,last={q:L[q]+np.float32(a)*(new[q]-L[q])+np.float32(b)*(L[q]-last[q]) for q in L},L; log(f'heavy {k+1} {time.time()-t0:.0f} s value {-T*z:.6f} change {d:.2f}',flush=True)
    p.L[0]={q:(x+x.T)/2 for q,x in L.items()}; p.value=-T*z; return A0
def certify(p,A0):
    """floating-point value of the certificate"""
    T=math.exp(p.lt[0]); L=p.L[0]; z,r,_=onlyL(p,A0,L); lam=-9e9
    for q,x in L.items():
        l,V=np.linalg.eigh(x.astype(float)); d=abs(l[:,None]-l[None])/2; y=V.T@r[q].astype(float)@V*np.where(d<1e-6,1.,d/np.sinh(np.where(d<1e-6,1.,d)))*np.exp(-(l[:,None]+l[None])/2); lam=max(lam,np.linalg.eigvalsh((y+y.T)/2)[-1])
    return -T*(math.log(lam)+z)
if __name__=='__main__':
    p=make(); from_cert(p)
    if len(sys.argv)>4: p.load(sys.argv[4])
    A0=heavy(p,int(sys.argv[2])); print('certificate about',certify(p,A0),flush=True); p.save(sys.argv[1])
    n=int(sys.argv[3])
    if n: p.run(1e5,maxit=n,m=8,clip=1e-6,every=1,tol=1e-5,save=sys.argv[1],cold=.015); p.save(sys.argv[1])
