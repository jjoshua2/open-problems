import numpy as np, time, json
from o46 import build_A, construct_T
from scipy import sparse
from scipy.sparse.linalg import cg, LinearOperator

def analyze(N,a0,seed=0,reps=5):
    A=build_A(N,a=a0/N,s=1.4/np.sqrt(N),seed=seed); Ad=A.toarray()
    T,U,Linv,W=construct_T(A,N)
    t=np.linalg.eigvalsh((T+T.T)/2); c=t*np.exp(1-t)
    lognoise=-0.5*np.sum(np.log(1-(1-c**2)**2)); fourth=np.sum((t-1)**4)
    # det identity: detA = detT * prod detD_i/detS ; reconstruct D,S
    Q=U@U.T; prod=1.0; D=np.zeros_like(Ad)
    for i in range(N):
        blk=N/(N-1)*(Ad[2*i:2*i+2,2*i:2*i+2]-Q[2*i:2*i+2,2*i:2*i+2])
        D[2*i:2*i+2,2*i:2*i+2]=blk; prod*=np.linalg.det(blk)
    S=U.T@D@U
    lhs=np.linalg.slogdet(Ad)[1]; rhs=np.sum(np.log(t))+np.log(prod)-np.linalg.slogdet(S)[1]
    # probe mean in eigenbasis (exact distribution): R=exp(sum_j (1-1/c_j^2) z_j^2/2)? C eig c_j, C^-1 z norm^2=sum z_j^2/c_j^2
    rng=np.random.default_rng(1); Z=rng.standard_normal((200000,2*N))
    R=np.exp(0.5*np.sum(Z**2*(1-1/c**2),axis=1))
    detT=np.exp(np.sum(np.log(t)))
    # timing probe (CG+Taylor) median, dense median
    Linv_sp=sparse.csr_matrix(Linv); W_sp=sparse.csr_matrix(W); U_sp=sparse.csr_matrix(U)
    def mv(v):
        y=Linv_sp.T@v; y=A@y-U_sp@(U_sp.T@y); return Linv_sp@y+W_sp@(W_sp.T@v)
    Top=LinearOperator((2*N,2*N),matvec=mv); tp=[]; td=[]; iters=[]
    for r in range(reps):
        z=rng.standard_normal(2*N); cnt=[0]
        t0=time.perf_counter(); x,info=cg(Top,z,tol=1e-10,maxiter=2000,callback=lambda xk:cnt.__setitem__(0,cnt[0]+1))
        y=x.copy(); term=x.copy(); nt=0
        for k in range(1,60):
            term=(mv(term)-term)/k; y+=term; nt=k
            if np.linalg.norm(term)<1e-12*np.linalg.norm(y): break
        tp.append(time.perf_counter()-t0); iters.append(cnt[0])
        t0=time.perf_counter(); np.linalg.slogdet(Ad); td.append(time.perf_counter()-t0)
    return dict(N=N,a0=a0,seed=seed,fourth_per_N=float(fourth/N),lognoise=float(lognoise),
        lognoise_per_N=float(lognoise/N),rel_sd=float(np.sqrt(np.exp(lognoise)-1)),
        det_identity_err=float(abs(lhs-rhs)),probe_mean_over_detT=float(R.mean()/detT),
        probe_rel_sd_mc=float(R.std()/R.mean()),cg_iters=float(np.median(iters)),taylor_terms=nt,
        t_probe_ms=float(np.median(tp)*1e3),t_dense_ms=float(np.median(td)*1e3),t_max=float(t[-1]),t_min=float(t[0]))

out=[]
for a0 in [0.05,0.1,0.2,0.5,1.0]:
    for N in [50,100,200,400]:
        r=analyze(N,a0); out.append(r); print(r)
json.dump(out,open('scan.json','w'),indent=1)
for a0 in [0.05,0.1,0.2,0.5,1.0]:
    rows=[r for r in out if r['a0']==a0]
    print('a0',a0,'fourth/N',[round(r['fourth_per_N'],8) for r in rows],
          'lognoise',[round(r['lognoise'],6) for r in rows],
          'probe_ms',[round(r['t_probe_ms'],2) for r in rows],
          'dense_ms',[round(r['t_dense_ms'],2) for r in rows],'cg',[r['cg_iters'] for r in rows])
