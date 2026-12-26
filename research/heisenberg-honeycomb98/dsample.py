"""Sample the Jastrow-pair host multiplied by the switched local-energy factor, and measure its own local energy."""
import numpy as np, time, sys, jastrow as J
g=np.load('geom.npz'); nn=g['nn'].astype(np.int32); N=98
bi=nn[:,0].copy(); bj=nn[:,1].copy()
cls=J.classes().astype(np.int64)
z=np.load(sys.argv[1]); f=np.ascontiguousarray(z['f']); vj=np.asarray(z['vj'])
seed=int(sys.argv[2]); t=float(sys.argv[3])
d=np.load(f'runs/jdress_{seed}.npz') if False else None
m0=float(sys.argv[4]); q=float(sys.argv[5])
chains=int(__import__("os").environ.get("CH","16")); burn=int(__import__("os").environ.get("BURN","60")); nsamp=int(__import__("os").environ.get("NSAMP","20")); thin=2
rng=np.random.default_rng(seed+17); np.random.seed(300+seed)

def el_R(x):
    lp, sg = J.logabs_psi(f, x, cls, vj)
    E=0.0; R=0.0; flips=[]
    diag=0.0
    for b in range(len(bi)):
        i=bi[b]; j=bj[b]
        if x[i]==x[j]:
            E += 0.25; diag += 0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            lp2, sg2 = J.logabs_psi(f, y, cls, vj)
            r=(sg2/sg)*np.exp(lp2-lp)
            E += -0.25 + 0.5*r; diag -= 0.25
            R += (0.5*r)**2
            flips.append((y, r, lp2, sg2))
    return E, R, flips, diag, lp, sg

def F_of(E,R):
    u=E-m0; a=1.0/(1.0+(R/q)**2)
    return np.exp(-t*a*u)*(1.0 - t*(1.0-a)*u)

def logpsi_and_sign(x):
    E,R,flips,diag,lp,sg = el_R(x)
    F=F_of(E,R)
    s = sg * (1.0 if F>=0 else -1.0)
    return lp + np.log(abs(F)+1e-300), s, E, R, flips, diag

def dressed_energy(x):
    lp, s, E0, R0, flips, diag = logpsi_and_sign(x)
    F0=F_of(E0,R0)
    off=0.0
    for y,r,lp2,sg2 in flips:
        E2,R2,_,_,_,_ = el_R(y)
        off += 0.5*r*F_of(E2,R2)/F0
    return diag+off

def sweep(x, lp, s):
    acc=0
    for _ in range(N):
        b=np.random.randint(0,len(bi))
        i=bi[b]; j=bj[b]
        if x[i]==x[j]:
            continue
        y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
        lp2,s2,*_=logpsi_and_sign(y)
        if np.log(np.random.random()) < 2*(lp2-lp):
            x=y; lp=lp2; s=s2; acc+=1
    return x, lp, s, acc/N

t0=time.time()
X=[]; LP=[]; SG=[]
for c in range(chains):
    x=rng.permutation(np.repeat([1.,-1.],49))
    lp,s,*_=logpsi_and_sign(x)
    for _ in range(burn):
        x,lp,s,_=sweep(x,lp,s)
    X.append(x); LP.append(lp); SG.append(s)
Es=np.zeros((chains,nsamp)); accs=[]
for c in range(chains):
    x,lp,s=X[c],LP[c],SG[c]
    for k in range(nsamp):
        for _ in range(thin):
            x,lp,s,ac=sweep(x,lp,s); accs.append(ac)
        Es[c,k]=dressed_energy(x)
m=Es.mean(1)
print(f'seed {seed} t {t}: dressed sampled {m.mean()/N:.8f} +- {m.std(ddof=1)/np.sqrt(chains)/N:.2e}/site  Pauli {4*m.mean():.6f} +- {4*m.std(ddof=1)/np.sqrt(chains):.6f}  acc {np.mean(accs):.3f}  {time.time()-t0:.1f}s', flush=True)
np.savez(f'runs/dsample_s{seed}_t{t}.npz', Es=Es, m0=m0, q=q, t=t)
