import numpy as np
from scipy.special import erfc
rng=np.random.default_rng(0)
N=21; rs=10.; L=np.sqrt(N*np.pi)*rs; A=L*L
r=rng.random((N,2))*L
def V(alpha, nR=3, mmax=14):
    d=r[:,None,:]-r[None,:,:]
    real=0.0
    for a in range(-nR,nR+1):
        for b in range(-nR,nR+1):
            dd=d+np.array([a*L,b*L])
            dist=np.sqrt((dd**2).sum(-1))
            with np.errstate(divide='ignore',invalid='ignore'):
                t=np.where(dist>1e-12, erfc(alpha*dist)/np.maximum(dist,1e-12), 0.0)
            real+=t.sum()
    real*=0.5  # i!=j plus i=j,R!=0 images included (dist>0 there)
    rec=0.0
    for a in range(-mmax,mmax+1):
        for b in range(-mmax,mmax+1):
            if a==0 and b==0: continue
            G=2*np.pi/L*np.array([a,float(b)]); g=np.linalg.norm(G)
            S=np.exp(1j*(r@G)).sum()
            rec+= (2*np.pi/g)*erfc(g/(2*alpha))*abs(S)**2
    rec*=0.5/A
    selft=-0.5*N*2*alpha/np.sqrt(np.pi)
    return real,rec,selft,real+rec+selft
for alpha in [2/L,3/L,4/L,5/L,7/L,10/L]:
    print(alpha*L, V(alpha))
# single electron madelung per electron: V for N=1 at origin, L such that rs... use L=1

def Vgen(r,L,alpha,nR=4,mmax=20):
    N=len(r); A=L*L; d=r[:,None,:]-r[None,:,:]; real=0.0
    for a in range(-nR,nR+1):
        for b in range(-nR,nR+1):
            dd=d+np.array([a*L,b*L]); dist=np.sqrt((dd**2).sum(-1))
            real+=np.where(dist>1e-12, erfc(alpha*dist)/np.maximum(dist,1e-12),0).sum()
    real*=0.5; rec=0.0
    for a in range(-mmax,mmax+1):
        for b in range(-mmax,mmax+1):
            if a==0 and b==0: continue
            G=2*np.pi/L*np.array([a,float(b)]); g=np.linalg.norm(G)
            rec+=(2*np.pi/g)*erfc(g/(2*alpha))*abs(np.exp(1j*(r@G)).sum())**2
    rec*=0.5/A
    return real+rec-N*alpha/np.sqrt(np.pi)-np.sqrt(np.pi)*N*N/(A*alpha)
print("random21 corrected", [Vgen(r,L,a/L) for a in [2,3,5,8]])
print("madelung L=1 N=1", [Vgen(np.zeros((1,2)),1.0,a) for a in [1.,2.,3.,5.]])
# HF check: kinetic of closed shell + exchange via ewald? exchange integral numeric later
