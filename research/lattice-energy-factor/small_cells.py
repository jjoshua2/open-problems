"""Exact tests on small spin cells: energy of psi, of one and two Lanczos steps, and of the local-energy factor, all by summing over every configuration.  python small_cells.py"""
import numpy as np, itertools, sys, time
import scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.optimize import minimize_scalar, minimize
rng=np.random.default_rng(0)
def combos(n,k): return np.array([sum(1<<i for i in c) for c in itertools.combinations(range(n),k)],dtype=np.int64)
def bits(m,n): return ((m[:,None]>>np.arange(n))&1).astype(bool)
def dets(phi,masks,n):
    b=bits(masks,n); k=phi.shape[1]; idx=np.nonzero(b)[1].reshape(len(masks),k); out=np.empty(len(masks),phi.dtype)
    for s in range(0,len(masks),20000): out[s:s+20000]=np.linalg.det(phi[idx[s:s+20000]])
    return out
def orb(h,k,name=""):
    e,v=np.linalg.eigh(h); 
    if e[k]-e[k-1]<1e-9: print("   open shell",name,e[k-1:k+1])
    return v[:,:k]
# spin model H on Sz=0: S.S units
def spinH(n,bonds):  # bonds (i,j,J)
    st=np.sort(combos(n,n//2)); D=np.zeros(len(st)); R=[];C=[];V=[]
    for i,j,J in bonds:
        a=(st>>i)&1; b=(st>>j)&1; D+=J*np.where(a==b,.25,-.25); f=np.nonzero(a!=b)[0]; t=st[f]^((1<<i)|(1<<j)); R.append(f);C.append(np.searchsorted(st,t));V.append(np.full(len(f),J/2))
    H=sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),(len(st),)*2)+sp.diags(D); return st,H.tocsr()
def spinpsi(st,n,phu,phd):
    full=(1<<n)-1; b=bits(st,n); p=dets(phu,st,n)*dets(phd,full^st,n)
    # sign for ordering up/dn -> spin basis: (-1)^{sum of positions of up}
    s=(-1.)**(np.where(b,np.arange(n),0).sum(1)); return p*s
def sq(L,M,J2=0):
    ix=lambda x,y:(x%L)*M+y%M; B={}
    for x in range(L):
        for y in range(M):
            for a,b,J in((1,0,1.),(0,1,1.),(1,1,J2),(1,-1,J2)):
                if J: k=tuple(sorted((ix(x,y),ix(x+a,y+b)))); B[k]=max(B.get(k,0),0)+J if (L==2 or M==2) else J
    return [(i,j,J) for (i,j),J in B.items()]
def flux(L,M,D=0.,apx=1,apy=-1):
    h=np.zeros((L*M,)*2)
    for x in range(L):
        for y in range(M):
            i=x*M+y; j=((x+1)%L)*M+y; s=apx if x==L-1 else 1; h[i,j]+=-s; h[j,i]+=-s
            j=x*M+(y+1)%M; s=(apy if y==M-1 else 1)*(-1)**x; h[i,j]+=-s; h[j,i]+=-s
    return h
def forms(name,H,psi,N,cs=(1,2,4,8,16,32,64,256),two=True):
    psi=psi/np.linalg.norm(psi); psi=np.where(abs(psi)<1e-12,0,psi)
    E0,g=sla.eigsh(H,k=1,which="SA"); E0=E0[0]; g=g[:,0]; D=H.diagonal(); Hoff=(H-sp.diags(D)).tocsr(); Hp=H@psi; E=psi@Hp; v=Hp-E*psi; s2=v@v
    ray=lambda z:(z@(H@z))/(z@z)
    def ritz(*K): Q,_=np.linalg.qr(np.stack(K,1)); return np.linalg.eigvalsh(Q.T@(H@Q))[0]
    p2=psi**2; R=(Hoff.multiply(Hoff)@p2); w=p2; r=np.where(p2>0,R/np.where(p2>0,p2,1),np.inf); o=np.argsort(r); r0=r[o][np.searchsorted(np.cumsum(w[o]),.5)]
    res={}; res["L1"]=ritz(psi,v); res["L2"]=ritz(psi,v,H@v)
    def parts(c): # a, a*u finite everywhere
        den=p2+R/(c*r0); den=np.where(den>0,den,1); a=p2/den; au=psi*v/den; return a,au
    def mix(t,c): a,au=parts(c); return np.exp(-t*au)*(psi-t*(1-a)*v)
    out=[]
    for c in cs:
        a,au=parts(c); f=lambda t:np.exp(-t*au)*(psi-t*(1-a)*v); ts=np.linspace(.01,1.5,40); e=[ray(f(t)) for t in ts]; i=int(np.argmin(e)); m=minimize_scalar(lambda t:ray(f(t)),bounds=(ts[max(i-1,0)],ts[min(i+1,39)]),method="bounded"); out.append((m.fun,m.x,c))
    b=min(out); res["mix"]=b[0]
    # second order: kappa = [H v - ...]: use psi2 = H psi; k2*psi = H Hpsi - (Hpsi)^2/psi  -> regular version: sum_x' H psi'(u'-u)
    z=H@v; # (H v)/psi - E u - u^2 = kappa2 (cumulant)
    c=b[2]
    def mix2(p):
        a,au=parts(c); q=np.where(p2>0,(z*psi-E*v*psi-v*v)*0+ (z*psi-E*v*psi)-v*v,0)/np.where(p2>0,(p2+R/(c*r0)),1)  # a*kappa2
        return np.exp(np.clip(-p[0]*au+p[1]*(q-w@q),-40,40))*(psi-(1-a)*(p[0]*v-p[1]*(z-E*v)))
    if two: m=minimize(lambda p:ray(mix2(p)),[b[1],b[1]**2/4],method="Nelder-Mead"); res["mix2"]=m.fun
    A=v@(H@v)-E*s2; t1=s2/A if A>0 else np.nan
    print(f"{name}: E0/N {E0/N:.6f} host gap/N {(E-E0)/N:.6f} var/N {s2/N:.4f} ov {abs(g@psi):.3f} zeros {np.mean(psi==0):.2f}| t* {b[1]:.3f} c {b[2]}"+(f" p2 {m.x.round(3)}" if two else ""))
    print("   closed: "+"  ".join(f"{k} {100*(E-x)/(E-E0):.1f}%" for k,x in res.items())+"   by c: "+" ".join(f"{100*(E-x[0])/(E-E0):.0f}" for x in out),flush=True); return res
if __name__=="__main__":
    L=18; st,H=spinH(L,[(i,(i+1)%L,1.) for i in range(L)]); h=np.zeros((L,L))
    for i in range(L): h[i,(i+1)%L]-=1; h[(i+1)%L,i]-=1
    p=orb(h,9); forms("chain18",H,spinpsi(st,L,p,p),L)
    h=flux(4,4,apx=1,apy=-1); p=orb(h,8)
    for J2 in(0,.25,.5,.75): st,H=spinH(16,sq(4,4,J2)); forms(f"4x4 flux J2={J2}",H,spinpsi(st,16,p,p),16)
    # generic: weaken symmetry by a random hopping so no exact zeros
    for J2 in(0,.5):
        q=h+0.15*np.where(h!=0,rng.standard_normal(h.shape),0); q=(q+q.T)/2; p=orb(q,8); st,H=spinH(16,sq(4,4,J2)); forms(f"4x4 flux+noise J2={J2}",H,spinpsi(st,16,p,p),16)
