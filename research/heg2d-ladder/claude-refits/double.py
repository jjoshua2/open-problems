# energy of the packaged state with its layer applied twice (74b20, PR #98), on our samples by reweighting:
#   python3 double.py CELL COEF N PART NPARTS RUN_DIR...   and   python3 double.py CELL COEF check RUN_DIR
# log psi2(y) = L1(w) + L1(x) - L0(x), x = T(w), y = T(x); L1: packaged single layer, L0: the same without any layer term. Derivatives by y are central differences.
import sys,glob,time,numpy as np,eg
name,cf=sys.argv[1:3]; g=eg.load(name); n=g.n; ND=2*n
e0=np.array([g.q['eta_par'],g.q['eta_anti']]); c1=eg.pack(g,name); c0=c1.copy(); c0[33:]=0; cR,eR=eg.coefs(g,name,cf); ctR=g.ct
use=lambda k: eg.setcoef(g,*{'1':(c1,e0,None,None,0.),'0':(c0,e0,None,None,0.),'R':(cR,eR,None,None,ctR)}[k])
def T(x): return maps(x,1)[0]
def jac(x,h=1e-5):
    I=np.eye(ND); return ((maps(x+h*I,1)-maps(x-h*I,1))/(2*h)).T
def solve(F,w,t,Ji,it=4):
    for _ in range(it): w=w+Ji@(t-F(w))
    return w
def inv(x):   # T(w) = x
    w=x.copy(); Lb=g.L
    for _ in range(60):
        r=x-T(w); 
        if abs(r).max()<1e-3*g.rs: break
        w=w+.7*r
    for _ in range(6):
        r=x-T(w); 
        if abs(r).max()<1e-11: break
        w=w+np.linalg.solve(jac(w),r)
    return w,abs(x-T(w)).max()
def L2(w):
    use('1'); a,x,_=g.logpsi(w); b,y,_=g.logpsi(x); use('0'); return a+b-g.logpsi(x)[0]
def psi2(w): return L2(w)
def maps(X,rep): X=np.ascontiguousarray(np.atleast_2d(X)); Y=np.empty_like(X); eg.lib.maps(len(X),rep,eg.P(X),eg.P(Y)); return Y
def lps(X): X=np.ascontiguousarray(np.atleast_2d(X)); o=np.empty(len(X)); eg.lib.logpsis(len(X),eg.P(X),eg.P(o)); return o
def f1(W): use('1'); return lps(W)
def f2(W): use('1'); a=lps(W); x=maps(W,1); b=lps(x); use('0'); return a+b-lps(x)
def energy(w,V,f,rep,h):   # f: log psi by the innermost coordinates; the outer ones are T applied rep times
    use('1'); y=maps(w,rep)[0]; I=np.eye(ND); e=1e-5; J=((maps(w+e*I,rep)-maps(w-e*I,rep))/(2*e)).T; Ji=np.linalg.inv(J); D=np.r_[h*I,-h*I]; W=w+D@Ji.T; tg=y+D
    for _ in range(4):
        r=tg-maps(W,rep); W+=r@Ji.T
        if abs(r).max()<1e-10: break
    v=f(np.r_[W,w[None]]); l0=v[-1]; a,b=v[:ND],v[ND:2*ND]; return 1e6/n*(V-.5*(((a+b-2*l0)/h**2).sum()+(((a-b)/(2*h))**2).sum())),l0
L2_=L2
F1=T; F2=lambda w:T(T(w)); L1=lambda w:(use('1'),g.logpsi(w)[0])[1]
rd=sys.argv[4:] if sys.argv[3]=='check' else sys.argv[6:]
X=np.concatenate([np.load(f)['last'] for d in rd for f in sorted(glob.glob(d+'/r*.npz'))]); X=X[np.random.default_rng(4).permutation(len(X))]
if sys.argv[3]=='check':
    W=[];Y=[]
    for x in X[:3]:
        use('1'); m=g.measure(x[None]); E1,_=g.energy(m,c1); t=time.time(); e=[energy(x,m['V'][0],f1,1,h)[0] for h in (.004*g.rs,.002*g.rs)]; print('single layer: kernel',E1[0],'differences',e,'%.1fs'%(time.time()-t))
        w,r=inv(x); t=time.time(); e=[energy(w,m['V'][0],f2,2,h)[0] for h in (.004*g.rs,.002*g.rs)]; use('1'); print('double layer:',e,'inverse residual',r,'outer point',abs(F2(w)-m['Y'][0]).max(),'log psi',L2(w),'%.1fs'%(time.time()-t),flush=True); W.append(L2(w)); Y.append(m['Y'][0])
    np.savez('/tmp/double-check.npz',l=W,Y=Y); sys.exit()
N,pa,npa=map(int,sys.argv[3:6]); R=[]
for i,x in enumerate(X[:N][pa::npa]):
    use('R'); m=g.measure(x[None]); E,_=g.energy(m,cR); lR=g.logpsi(x)[0]; use('1'); w,r=inv(x)
    if r>1e-9: print('inverse failed',r); continue
    e2,l2=energy(w,m['V'][0],f2,2,.003*g.rs); R.append((E[0],lR,e2,l2))
    if i%10==9: np.save(f'/tmp/double-{name}.{pa}.npy',np.array(R))
np.save(f'/tmp/double-{name}.{pa}.npy',np.array(R)); print('done',pa,len(R))
