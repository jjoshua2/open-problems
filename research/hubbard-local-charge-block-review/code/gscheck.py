import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
import sys
sys.path.insert(0,'/workspace/hub180/work')
from sectors import build
from math import sqrt, pi, cos

def kappa(L,bc):
    if bc=='P':
        a=[2*pi*i/L for i in range(L)]
    else:
        a=[pi*(i+1)/(L+1) for i in range(L)]
    return 4*sum(sorted(map(cos,a), reverse=True)[:L//2])/L

for L,bc in [(4,'O'),(4,'P'),(6,'O'),(6,'P'),(8,'O'),(8,'P'),(10,'O')]:
    states,Dv,K,Kpres=build(L,bc)
    for U in [0,2,4,8,12]:
        if U==0 and bc=='P' and L%4==0:
            continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10)
        v=v[:,0]; E=float(e[0])
        Kv=float(v@(K@v))
        D=float(np.dot(v*v,Dv))
        p0=float(np.sum((v*v)[Dv==0]))
        Kpv=float(v@(Kpres@v))
        Kc=Kv-Kpv
        f0=2*E*p0/Kv if abs(Kv)>1e-14 else float('nan')
        floc=Kc/Kv if abs(Kv)>1e-14 else float('nan')
        ee=-E/L; kk=-Kv/L; dd=D/L
        c=(sqrt(U*U+16)-U)/4
        kap=kappa(L,bc)
        alpha=c*c/256
        flags=[]
        if ee+1e-9 < max(c, kap-U/4): flags.append('e_low')
        if kk > kap+1e-9: flags.append('k_high')
        if f0 < -1e-9 or f0 > 2*p0+1e-8: flags.append('f0')
        if p0 > 4**(-int(alpha*L))+1e-8: flags.append('p0')
        if U>0:
            bound=1-4*(1-max(c, kap-U/4)/kap)/U
            if floc+1e-8 < bound: flags.append('fch')
            if bound+1e-8 < 1-1/kap: flags.append('bulk')
        if abs(Kv) > 0 and abs(Kpv) > 4*D+1e-8: flags.append('pres')
        print(f'{bc}{L} U={U} f0={f0:.6f} fch={floc:.6f} p0={p0:.6g} e={ee:.6f} c={c:.6f} kap={kap:.6f} flags={flags or "ok"}')
