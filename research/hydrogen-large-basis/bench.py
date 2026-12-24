import sys, time, numpy as np
sys.path.insert(0,'verifier')
from qrec_verify import mps_chem as M
def make(n, N, chi, w=1.0, rng=np.random.default_rng(0), fill=None):
    """random charged MPS, sector sizes Gaussian about the mean filling (width w electrons per spin)"""
    qs=[]
    for k in range(n+1):
        mean=N/2*k/n; ks={}
        for u in range(N//2+1):
            for d in range(N//2+1):
                if max(u,d)<=k and max(N//2-u,N//2-d)<=n-k: ks[u,d]=np.exp(-((u-mean)**2+(d-mean)**2)/(2*w*w))
        t=sum(ks.values()); cap=min(chi, 4.0**min(k,n-k,20))
        l=[]
        for q,x in ks.items(): l+=[q]*int(round(cap*x/t))
        if k in (0,n): l=[(0,0)] if k==0 else [(N//2,N//2)]
        qs.append(np.array(l))
    return qs
if __name__=='__main__':
    n,N,chi=map(int,sys.argv[1:4]); qs=make(n,N,chi); print(n,N,chi,M.cost(qs), len(M._groups(qs[n//2])))
    if len(sys.argv)>4:
        rng=np.random.default_rng(1); sq=np.array(M.SITE_Q); T=[]
        for k in range(n):
            a,b=qs[k],qs[k+1]
            T.append(np.stack([rng.normal(size=(len(a),len(b)))*np.all(a[:,None]+sq[s]==b[None],-1) for s in range(4)],1)/np.sqrt(len(a)))
        # unreached states do not matter
        h=rng.normal(size=(n,n)); h=h+h.T; B=rng.normal(size=(3,n,n)); B=B+B.transpose(0,2,1); g=np.einsum('kpq,krs->pqrs',B,B)
        def log(s): print(s,flush=True)
        r=M.energy(T,h,g,0.,(N//2,N//2),log=log); print(r)
