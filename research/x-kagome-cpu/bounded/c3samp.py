"""Direct sampling of the C3 sum of the projected Dirac state, optional factor of the summed state's local energy."""
import sys, time, numpy as np, pair
sys.path.insert(0, '.')
from rot import c3_perm

L=int(sys.argv[1]); seed=int(sys.argv[2]); burn=int(sys.argv[3]); count=int(sys.argv[4]); thin=int(sys.argv[5]) if len(sys.argv)>5 else 2
mode=sys.argv[6] if len(sys.argv)>6 else 'sum'   # sum | sumfac
tfac=float(sys.argv[7]) if len(sys.argv)>7 else 0.0

c=pair.dirac(L,L); N=c.N; n=N//2; f=c.f
perm=c3_perm(L)
perms=[np.arange(N), perm, perm[perm]]
# inverse perms: y[p]=x means y = x composed with inverse
invs=[np.argsort(p) for p in perms]
bonds=list(zip(c.bi.tolist(), c.bj.tolist()))

def logpsi_sign(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    sign, ld = np.linalg.slogdet(f[np.ix_(up, dn)])
    if (int(up.sum()) & 1): sign = -sign
    return ld, sign

def copies(x):
    # psi_k(x) = psi(R^{-k} x): spin at site i of rotated config comes from ...
    out=[]
    for inv in invs:
        y=x[inv]
        out.append(logpsi_sign(y))
    return out

def summed(x):
    cs=copies(x)
    lds=np.array([a for a,s in cs]); sgs=np.array([s for a,s in cs])
    m=lds.max()
    amp=np.sum(sgs*np.exp(lds-m))
    return m+np.log(abs(amp)) if amp!=0 else -np.inf, np.sign(amp), cs

def local_energy_sum(x):
    lp, sg, cs = summed(x)
    if not np.isfinite(lp):
        return np.nan, lp
    E=0.0
    for i,j in bonds:
        if x[i]==x[j]:
            E += 0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            lq, sq, _ = summed(y)
            if not np.isfinite(lq):
                r=0.0
            else:
                r = sq*sg*np.exp(lq-lp)
            E += 0.5*r - 0.25
    return E, lp

rng=np.random.default_rng(seed)
starts=np.load(f'start{L}.npy') if L==2 else np.load(f'../prior/second/start{L}.npy')
C=min(8, len(starts))
x=starts[:C].copy()

def logabs_state(x):
    lp, sg, cs = summed(x)
    return lp

# burn and sample |Psi_sum|^2 by single spin exchanges
acc=0; prop=0
samples=[]
logs=[]
for ci in range(C):
    pass

# vectorized over chains sequentially
cur_lp=np.array([logabs_state(x[k]) for k in range(C)])
store=[]
for sw in range(-burn, count*thin):
    for k in range(C):
        for _ in range(N):
            if rng.random()<0.2:
                i=rng.integers(N); j=rng.integers(N)
            else:
                b=bonds[rng.integers(len(bonds))]; i,j=b
            if x[k,i]==x[k,j]:
                continue
            prop+=1
            y=x[k].copy(); y[i]=-y[i]; y[j]=-y[j]
            lp=logabs_state(y)
            if np.log(rng.random()) < 2*(lp-cur_lp[k]):
                x[k]=y; cur_lp[k]=lp; acc+=1
    if sw>=0 and sw%thin==thin-1:
        store.append(x.copy())

Es=[]
for confs in store:
    row=[]
    for k in range(C):
        E, lp = local_energy_sum(confs[k])
        row.append(E/N)
    Es.append(row)
Es=np.array(Es).T  # chains, samples
m=Es.mean(1)
print(f'L{L} seed{seed} C3 {mode} E/N {m.mean():.6f} ({m.std(ddof=1)/np.sqrt(C):.6f}) acc {acc/max(prop,1):.3f} n {Es.size} chains {C}', flush=True)
ee=Es.ravel(); med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]; kk=max(5,int(0.02*len(d)))
print('hill', 1/np.mean(np.log(d[:kk]/d[kk])), 'minmax', ee.min(), ee.max(), flush=True)
np.savez(f'c3_L{L}_seed{seed}.npz', e=Es)
