import numpy as np, time, sys, jastrow as J
g=np.load('geom.npz'); nn=g['nn'].astype(np.int32); N=98
bi=nn[:,0].copy(); bj=nn[:,1].copy()
cls=J.classes().astype(np.int64)
z=np.load(sys.argv[1]); f=np.ascontiguousarray(z['f']); vj=np.asarray(z['vj'])
seed=int(sys.argv[2]); chains=24; burn=80; nsamp=24; thin=2
rng=np.random.default_rng(seed); np.random.seed(100+seed)
X=np.array([rng.permutation(np.repeat([1.,-1.],49)) for _ in range(chains)])

def el_R(x):
    lp, sg = J.logabs_psi(f, x, cls, vj)
    E=0.0; R=0.0
    flips=[]
    for b in range(len(bi)):
        i=bi[b]; j=bj[b]
        if x[i]==x[j]:
            E += 0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            lp2, sg2 = J.logabs_psi(f, y, cls, vj)
            r=(sg2/sg)*np.exp(lp2-lp)
            E += -0.25 + 0.5*r
            R += (0.5*r)**2
            flips.append((y, r))
    return E, R, flips

def Fval(E, R, t, m0, q):
    u=E-m0
    a=1.0/(1.0+(R/q)**2)
    return np.exp(-t*a*u)*(1.0 - t*(1.0-a)*u)

t0=time.time()
for c in range(chains):
    for s in range(burn):
        X[c],_=J.sweep(f,X[c],cls,vj,bi,bj,None,0)
E=np.zeros((chains,nsamp)); R=np.zeros_like(E); conf=np.zeros((chains,nsamp,N))
for c in range(chains):
    for s in range(nsamp):
        for k in range(thin):
            X[c],_=J.sweep(f,X[c],cls,vj,bi,bj,None,0)
        E[c,s], R[c,s], _ = el_R(X[c])
        conf[c,s]=X[c]
m=E.mean(1)
print(f'host seed {seed}: {m.mean()/N:.8f} +- {m.std(ddof=1)/np.sqrt(chains)/N:.2e}/site  Pauli {4*m.mean():.5f} +- {4*m.std(ddof=1)/np.sqrt(chains):.5f}  {time.time()-t0:.1f}s', flush=True)
m0=E.mean(); q=1.5*float(np.median(R))
# dressed energies on a subset
idx=[(c,s) for c in range(chains) for s in range(0,nsamp,4)]
ts=[0.15,0.22,0.30,0.38]
acc={t:[] for t in ts}
for c,s in idx:
    x=conf[c,s]
    E0,R0,flips=el_R(x)
    diag=0.0
    for b in range(len(bi)):
        diag += 0.25 if x[bi[b]]==x[bj[b]] else -0.25
    neigh=[]
    for y,r in flips:
        E2,R2,_=el_R(y)
        neigh.append((r,E2,R2))
    for t in ts:
        F0=Fval(E0,R0,t,m0,q)
        off=0.0
        for r,E2,R2 in neigh:
            off += 0.5*r*Fval(E2,R2,t,m0,q)/F0
        acc[t].append(diag+off)
for t in ts:
    a=np.array(acc[t])
    print(f'  dressed t={t:.2f}: {a.mean()/N:.8f} +- {a.std(ddof=1)/np.sqrt(len(a))/N:.2e}/site  Pauli {4*a.mean():.5f} +- {4*a.std(ddof=1)/np.sqrt(len(a)):.5f}  n={len(a)}', flush=True)
print('m', m0, 'q', q, 'time', time.time()-t0, flush=True)
np.savez(f'runs/jdress_{seed}.npz', E=E, R=R, conf=conf, f=f, vj=vj, m=m0, q=q)
