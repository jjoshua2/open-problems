# crowded-start test: python3 crowd.py CELL COEF [ROUNDS]
# Climbs log weight (2 log psi + log Jacobian) from squeezed and clumped configurations, then runs chains from the same starts and checks that they join the ordinary chains.
import sys,os,time,numpy as np,eg,ctypes
from concurrent.futures import ThreadPoolExecutor
name,cf=sys.argv[1:3]; RD=int(sys.argv[3]) if len(sys.argv)>3 else 12; g=eg.load(name); c,eta=eg.coefs(g,name,cf); n,L,rs=g.n,g.L,g.rs; CAP=float(os.environ.get('CAP','4')); CAP!=4 and eg.lib.settri(eg.P(np.ascontiguousarray(c[eg.NL:])),ctypes.c_double(CAP)); r=np.random.default_rng(12); nu=n//g.ns
T=c[eg.NL:]; M=np.zeros((12,12)); k=0
for a in range(12):
    for b in range(a,12): M[a,b]+=T[k]/2; M[b,a]+=T[k]/2; k+=1
top=max((2*s)@M@(2*s) for s in (np.array([(k>>q&1)*2-1 for q in range(12)]) for k in range(4096))); print(name,f'three-electron term: largest eigenvalue {np.linalg.eigvalsh(M)[-1]:.2f}, limit {top:.1f} per electron')
N0=eg.start(g,64,3); g.hmc(N0,30,10,.03,1); g.hmc(N0,60,12,.1,2); LP=[]
for k in range(10): lp,_=g.hmc(N0,4,12,.1,10+k); LP.append(lp)
LP=np.array(LP); m0,s0=LP.mean(),LP.std(); lo,hi=m0-6*s0,m0+6*s0; print(f'ordinary chains: log weight {m0:.1f} +- {s0:.1f}, highest {LP.max():.1f}',flush=True)
S=[];K=[]
def add(kind,x): S.append(np.asarray(x).ravel()); K.append(kind)
base=lambda: N0[r.integers(64)].reshape(n,2)
for s in (.03,.08,.15,.25,.4,.55,.7,.85):
    for _ in range(6): add(f'squeeze {s}',(base()%L-L/2)*s+L/2)
for s in (.1,.3,.6):
    for _ in range(4): x=base()%L; x[:,0]=(x[:,0]-L/2)*s+L/2; add(f'stripe {s}',x)
for k in (2,3,4,6,10,20,n//2):
    for w in (.1,.3,.7):
        for _ in range(4):
            q=r.permutation(n); x=base().copy()
            for i in range(0,n,k): ix=q[i:i+k]; x[ix]=x[ix[0]]+w*rs*r.normal(size=(len(ix),2))
            add(f'clumps of {k}, width {w}',x)
X=np.array(S); W=len(X); K=np.array(K)
# 1. climb: normalised gradient steps, always accepted; the exact weight at the end
t=time.time(); eg.lib.coregrad.restype=ctypes.c_double
def climb(x):
    x=x.copy(); best=(-1e300,x)
    for it in range(400):
        v,gr=g.grad(x,1.); v=2*v; h=rs*(.05 if it<150 else .02 if it<300 else .005)
        if np.isfinite(v) and v>best[0]: best=(v,x.copy())
        p=gr.reshape(n,2); d=np.linalg.norm(p,axis=1,keepdims=True); x=x+(h*p/(d+np.median(d)+1e-300)).ravel()
    v,_,lj=g.logpsi(best[1]); return (2*v+lj if abs(lj)<1e200 else -1e300),best[1]
with ThreadPoolExecutor(4) as ex: R=list(ex.map(climb,X)); RN=list(ex.map(climb,N0[:16]))
V=np.array([a[0] for a in R]); VN=np.array([a[0] for a in RN]); o=np.argsort(-V); print(f'climbed from crowded starts: highest {V[o[0]]:.1f} ({K[o[0]]}), then {V[o[1:6]].round(1).tolist()}; from ordinary starts: {VN.min():.1f} to {VN.max():.1f}  {time.time()-t:.0f}s',flush=True)
def spread(x): d=x.reshape(n,2); z=np.exp(2j*np.pi*d/L).mean(0); return abs(z).max()
print('  crowding of the highest one (0 even, 1 a single point): %.2f'%spread(R[o[0]][1]))
# 2. chains from the crowded starts, and from the climbed points
t=time.time(); Z=np.r_[X,np.array([R[i][1] for i in o[:32]])]; KK=np.r_[K,np.array(['climbed '+K[i] for i in o[:32]])]; g.hmc(Z,20,8,.004,50); g.hmc(Z,20,8,.015,51)
for k in range(RD):
    lp,_=g.hmc(Z,15,12,.1 if k>1 else .04,60+k); out=(lp<lo)|(lp>hi); print(f'  after {40+15*(k+1)} trajectories: {out.sum()} of {len(Z)} outside the ordinary range, highest {lp.max():.1f}, lowest {lp.min():.3g}  {time.time()-t:.0f}s',flush=True)
    np.savez(f'/tmp/crowd-{name}.npz',Z=Z,lp=lp,K=KK)
    if not out.any() and k>=3: break
    low=np.flatnonzero(lp<lo)   # starts frozen at very low weight: their steps must be small to get out
    if len(low): y=np.ascontiguousarray(Z[low]); [g.hmc(y,20,12,e,700+10*k+q) for q,e in enumerate((.003,.01,.03))]; Z[low]=y
if out.any(): print('  outside:',sorted(set(KK[out]))[:12])
E=[]; ok=~out; NE=int(sys.argv[4]) if len(sys.argv)>4 else 24
for k in range(NE): lp,_=g.hmc(Z,3,12,.1,90+k); m=g.measure(Z); E.append(g.energy(m,c)[0])
E=np.array(E)[:,ok]; q=NE//4; f=lambda e: f'{e.mean():.1f} +- {e.mean(0).std()/e.shape[1]**.5:.1f}'
print('energy of the relaxed crowded starts, in four stretches:',', '.join(f(E[i*q:(i+1)*q]) for i in range(4)),'; last three quarters',f(E[q:]),f'  {time.time()-t:.0f}s'); print('RESULT',name,'PASS' if not out.any() and V.max()<max(VN.max(),hi)+3*s0+n*.5 else 'LOOK','trapped',int(out.sum()),'of',len(Z),'highest climbed %.1f ordinary %.1f'%(V.max(),VN.max()))
