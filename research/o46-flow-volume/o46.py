"""O-46: scaling of block+probe flow-determinant estimator (E-166 follow-up).

Own implementation from library/formulas/flow-volume-local-blocks.md.
Synthetic A = I + H/8, H = Hessian of a pair potential sum_ij phi(|x_i-x_j|)
on a torus (fractional coords), phi(r)=a*exp(-r^2/(2 s^2)) with a chosen so
typical |H| entries match a contraction step. H annihilates translations,
is symmetric; A SPD if a small enough (checked).

T = L^-1 (A-Q) L^-T + W W^T as in the formula page.
Noise: log(E R^2/(E R)^2) = -1/2 sum_j log[1-(1-c_j^2)^2], c=t e^{1-t}.
Fourth-power sum: sum_j (t_j-1)^4 / N  (leading term of log-noise ~ sum (t-1)^4... check factor)
Probe cost: solve T x = z by CG (sparse matvecs), then apply exp(T-I) by Taylor.
Timing vs dense slogdet(A).
"""
import numpy as np, time, json
from scipy import sparse
from scipy.sparse.linalg import cg, LinearOperator

rng_global = np.random.default_rng(20261223)

def build_A(N, a=2.0, s=0.18, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.random((N,2))
    # pair Hessian blocks, minimum image, cutoff 3s
    rows=[];cols=[];vals=[]
    Hdiag = np.zeros((N,2,2))
    for i in range(N):
        d = x[i]-x
        d -= np.round(d)
        r2 = np.sum(d*d,axis=1)
        mask = (r2>1e-12)&(r2<(3*s)**2)
        idx=np.where(mask)[0]
        for j in idx:
            # phi=a exp(-r2/2s2); phi' /r = -a/s2 e; phi''-phi'/r = a r2/s4 e
            e=np.exp(-r2[j]/(2*s*s))
            c1=-a/s**2*e
            c2=a*r2[j]/s**4*e
            B=c1*np.eye(2)+c2*np.outer(d[j],d[j])/r2[j]  # d2phi/dx_i dx_i block contribution
            Hdiag[i]+=B
            # off diag block -B
            for p in range(2):
                for q in range(2):
                    rows.append(2*i+p);cols.append(2*j+q);vals.append(-B[p,q]/8)
    for i in range(N):
        B=np.eye(2)+Hdiag[i]/8
        for p in range(2):
            for q in range(2):
                rows.append(2*i+p);cols.append(2*i+q);vals.append(B[p,q])
    A=sparse.csr_matrix((vals,(rows,cols)),shape=(2*N,2*N))
    return A

def construct_T(A,N):
    Ad=A.toarray()
    U=np.zeros((2*N,2)); U[0::2,0]=1/np.sqrt(N); U[1::2,1]=1/np.sqrt(N)
    Q=U@U.T
    # D blocks
    D=np.zeros((2*N,2*N)); Linv=np.zeros((2*N,2*N)); L=np.zeros((2*N,2*N))
    for i in range(N):
        blk=N/(N-1)*(Ad[2*i:2*i+2,2*i:2*i+2]-Q[2*i:2*i+2,2*i:2*i+2])
        D[2*i:2*i+2,2*i:2*i+2]=blk
        l=np.linalg.cholesky(blk)
        L[2*i:2*i+2,2*i:2*i+2]=l
        Linv[2*i:2*i+2,2*i:2*i+2]=np.linalg.inv(l)
    S=U.T@D@U
    W=L.T@U@np.linalg.inv(np.linalg.cholesky(S)).T
    T=Linv@(Ad-Q)@Linv.T+W@W.T
    return T,U,Linv,W

def main():
    out=[]
    for N in [50,100,200,400]:
        for seed in range(3):
            A=build_A(N,a=1.0/N,s=1.4/np.sqrt(N),seed=seed)
            Ad=A.toarray()
            evA=np.linalg.eigvalsh(Ad)
            T,U,Linv,W=construct_T(A,N)
            t=np.linalg.eigvalsh((T+T.T)/2)
            c=t*np.exp(1-t)
            lognoise=-0.5*np.sum(np.log(1-(1-c**2)**2))
            fourth=np.sum((t-1)**4)
            # identity check det
            sign,ldA=np.linalg.slogdet(Ad)
            # det T * prod det D_i / det S ; recompute quickly via T det + ...
            # probe cost: CG solve T x=z with sparse-ish matvec via dense T? Use operator from A sparse:
            # T v = Linv (A-Q) Linv^T v + W(W^T v); Linv block diag sparse
            Linv_sp=sparse.csr_matrix(Linv); W_sp=sparse.csr_matrix(W)
            U_sp=sparse.csr_matrix(U)
            def mv(v):
                y=Linv_sp.T@v
                y=A@y - U_sp@(U_sp.T@y)
                return Linv_sp@y + W_sp@(W_sp.T@v)
            Top=LinearOperator((2*N,2*N),matvec=mv)
            z=rng_global.standard_normal(2*N)
            iters=[0]
            def cb(xk): iters[0]+=1
            t0=time.perf_counter()
            x,info=cg(Top,z,tol=1e-10,maxiter=2000,callback=cb)
            # Taylor exp(T-I) x
            y=x.copy(); term=x.copy(); nterm=0
            for k in range(1,60):
                term=(mv(term)-term)/k
                y=y+term; nterm=k
                if np.linalg.norm(term)<1e-12*np.linalg.norm(y): break
            t_probe=time.perf_counter()-t0
            R=np.exp((z@z - y@y)/2) if False else None  # C^-1 z = exp(T-I) T^-1 z = y ; R=exp((|z|^2-|y|^2)/2)
            R=np.exp((z@z-y@y)/2)
            t0=time.perf_counter(); sign,ld=np.linalg.slogdet(Ad); t_dense=time.perf_counter()-t0
            rec=dict(N=N,seed=seed,min_eigA=float(evA[0]),max_eigA=float(evA[-1]),
                     t_min=float(t[0]),t_max=float(t[-1]),trT=float(np.sum(t)),
                     fourth_per_N=float(fourth/N),lognoise=float(lognoise),
                     lognoise_per_N=float(lognoise/N),rel_noise_sd=float(np.sqrt(np.exp(lognoise)-1)),
                     cg_iters=iters[0],cg_info=int(info),taylor_terms=nterm,
                     t_probe_s=t_probe,t_dense_s=t_dense,detT=float(np.exp(np.sum(np.log(t)))),R=float(R))
            out.append(rec); print(rec)
    json.dump(out,open('results.json','w'),indent=1)
    # scaling fits (means over seeds)
    for key in ['fourth_per_N','lognoise_per_N','cg_iters','t_probe_s','t_dense_s']:
        Ns=np.array([50,100,200,400.]); vals=np.array([np.mean([r[key] for r in out if r['N']==n]) for n in Ns])
        slope=np.polyfit(np.log(Ns),np.log(vals),1)[0]
        print(key,'means',vals,'loglog slope',slope)
if __name__=='__main__': main()
