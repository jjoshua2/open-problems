"""Marshall-signed projected pair state times a translation-symmetric spin Jastrow, honeycomb 7x7.
psi(x) = det f(up, down) * (-1)^{sum of up-site indices} * exp(sum_{i<j} v[class(i,j)] x_i x_j)
Energies in S.S units. The Marshall factor is the one in entry/state.py: (-1)^{sum up indices}.
"""
import numpy as np, numba as nb, sys
sys.path.insert(0, 'repo/research/lattice-energy-factor')
import opt

def classes():
    L=7
    cells=[(x,y) for x in range(L) for y in range(L)]
    return opt.classes(cells,(L,L),2,(1,1),symmetric=True)

@nb.njit(cache=True)
def det_sign_log(f, x):
    N=x.shape[0]; n=N//2
    up=np.empty(n,np.int64); dn=np.empty(n,np.int64); a=0; b=0; sumup=0
    for i in range(N):
        if x[i]>0:
            up[a]=i; a+=1; sumup+=i
        else:
            dn[b]=i; b+=1
    D=np.empty((n,n))
    for r in range(n):
        for c in range(n):
            D[r,c]=f[up[r],dn[c]]
    sg=1.0; lg=0.0
    for c in range(n):
        p=c
        for r in range(c+1,n):
            if abs(D[r,c])>abs(D[p,c]): p=r
        if p!=c:
            sg=-sg
            for k in range(n):
                tmp=D[p,k]; D[p,k]=D[c,k]; D[c,k]=tmp
        d=D[c,c]
        if d==0:
            return 0.0, -1e300
        lg+=np.log(abs(d))
        if d<0: sg=-sg
        for r in range(c+1,n):
            g=D[r,c]/d
            for k in range(c,n):
                D[r,k]-=g*D[c,k]
    if sumup%2==1: sg=-sg
    return sg, lg

@nb.njit(cache=True)
def jastrow(x, cls, v):
    N=x.shape[0]; s=0.0
    for i in range(N):
        for j in range(i+1,N):
            s += v[cls[i,j]]*x[i]*x[j]
    return s

@nb.njit(cache=True)
def logabs_psi(f, x, cls, v):
    sg, lg = det_sign_log(f, x)
    return lg + jastrow(x, cls, v), sg

@nb.njit(cache=True)
def local_energy(f, x, cls, v, bi, bj):
    lp, sg = logabs_psi(f, x, cls, v)
    E=0.0
    nbond=bi.shape[0]
    for b in range(nbond):
        i=bi[b]; j=bj[b]
        if x[i]==x[j]:
            E += 0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            lp2, sg2 = logabs_psi(f, y, cls, v)
            E += -0.25 + 0.5*(sg2/sg)*np.exp(lp2-lp)
    return E

@nb.njit(cache=True)
def sweep(f, x, cls, v, bi, bj, nbr, rngstate):
    # nbr: (N, 3) neighbors? use random pair of opposite spins among all? exchange any opposite pair is ergodic but slow.
    # use nearest-neighbor exchanges only: bipartite, preserves? NN exchange of opposite spins is standard and ergodic in Sz=0 on connected lattice.
    N=x.shape[0]
    acc=0; tries=0
    lp, sg = logabs_psi(f, x, cls, v)
    for t in range(N):
        b=np.random.randint(0, bi.shape[0])
        i=bi[b]; j=bj[b]
        tries+=1
        if x[i]==x[j]:
            continue
        y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
        lp2, sg2 = logabs_psi(f, y, cls, v)
        if np.log(np.random.random()) < 2*(lp2-lp):
            x=y; lp=lp2; sg=sg2; acc+=1
    return x, acc/tries
