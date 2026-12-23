"""Stretched H-chain free-1s determinant state, own implementation.
Psi = det_up[exp(-zeta|r_i-R_a|)] det_down[...] * exp(sum_{i<j} a*exp(-r_ij/L))
Up electrons: even indices, orbitals on even sites; down: odd/odd (alternating).
Energies Ha/atom, nuclear repulsion included. float64, NumPy only.
"""
import numpy as np

def sites(N,R):
    z=(np.arange(N)-(N-1)/2)*R
    return np.stack([np.zeros(N),np.zeros(N),z],axis=1)

def logpsi_eloc(X,N,R,zeta=1.0,a=0.0,L=2.0):
    # X: (W,N,3)
    S=sites(N,R); W=X.shape[0]
    logpsi=np.zeros(W); kin=np.zeros(W)
    gD=np.zeros_like(X)
    for parity in (0,1):
        idx=np.arange(parity,N,2); m=len(idx)
        if m==0: continue
        d=X[:,idx,None,:]-S[None,idx,:]          # W,m(elec),m(orb),3
        r=np.linalg.norm(d,axis=-1)              # W,m,m
        phi=np.exp(-zeta*r)
        sign,logdet=np.linalg.slogdet(phi)
        logpsi+=np.log(np.abs(sign))+logdet  # sign handled: use log|det|; sign in ratio via slogdet below
        logpsi-=np.log(np.abs(sign))
        # actually log|det| = logdet from slogdet
        Minv=np.linalg.inv(phi)                  # W,m,m  Minv[a,i] needed = inv.T? D_{i,a}=phi, (D^-1)_{a,i}
        Minv_ai=np.transpose(Minv,(0,2,1))
        unit=d/np.maximum(r,1e-300)[...,None]
        grad_phi=-zeta*unit*phi[...,None]        # d/dr_i phi_a
        gD[:,idx,:]=np.einsum('wai,wiax->wix',Minv_ai,grad_phi)
        lap_phi=(zeta**2-2*zeta/np.maximum(r,1e-300))*phi
        lapD_over_D=np.einsum('wai,wia->wi',Minv_ai,lap_phi)
        kin+= -0.5*np.sum(lapD_over_D,axis=1)    # Jastrow correction added below
    # potentials
    d_en=X[:,:,None,:]-S[None,None,:,:]
    r_en=np.linalg.norm(d_en,axis=-1)
    pot=-np.sum(1.0/r_en,axis=(1,2))
    iu=np.triu_indices(N,1)
    d_ee=X[:,iu[0],:]-X[:,iu[1],:]
    r_ee=np.linalg.norm(d_ee,axis=-1)
    pot+=np.sum(1.0/r_ee,axis=1)
    Enuc=sum(1.0/(abs(i-j)*R) for i in range(N) for j in range(i+1,N))
    if a!=0.0:
        f=a*np.exp(-r_ee/L); fp=-f/L; fpp=f/L**2
        logpsi+=np.sum(f,axis=1)
        gJ=np.zeros_like(X); lapJ=np.zeros(W)
        unit=d_ee/np.maximum(r_ee,1e-300)[...,None]
        contrib=fp[...,None]*unit
        np.add.at(gJ.transpose(1,0,2),iu[0],contrib.transpose(1,0,2))
        np.add.at(gJ.transpose(1,0,2),iu[1],(-contrib).transpose(1,0,2))
        lapJ=np.sum(2*(fpp+2*fp/np.maximum(r_ee,1e-300)),axis=1)
        kin+= -0.5*(lapJ+np.sum(2*gD*gJ+gJ*gJ,axis=(1,2)))
    return logpsi,(kin+pot+Enuc)/N


def logpsi_fast(X,N,R,zeta=1.0,a=0.0,L=2.0):
    S=sites(N,R); lp=np.zeros(X.shape[0])
    for parity in (0,1):
        idx=np.arange(parity,N,2)
        d=X[:,idx,None,:]-S[None,idx,:]
        r=np.linalg.norm(d,axis=-1)
        sign,logdet=np.linalg.slogdet(np.exp(-zeta*r))
        lp+=logdet
    if a!=0.0:
        iu=np.triu_indices(N,1)
        r=np.linalg.norm(X[:,iu[0],:]-X[:,iu[1],:],axis=-1)
        lp+=np.sum(a*np.exp(-r/L),axis=1)
    return lp

def sample(N,R,zeta=1.0,a=0.0,L=2.0,W=2048,burn=2000,prod=20000,thin=5,seed=1,sigma=0.8,store=False):
    rng=np.random.default_rng(seed); S=sites(N,R)
    X=S[None,:,:]+rng.normal(scale=0.7,size=(W,N,3))
    lp=logpsi_fast(X,N,R,zeta,a,L)
    Es=[]; stored=[]; acc=0; tot=0
    for step in range(burn+prod):
        i=step%N
        prop=X.copy(); prop[:,i,:]+=rng.normal(scale=sigma,size=(W,3))
        lp_new=logpsi_fast(prop,N,R,zeta,a,L)
        ok=np.log(rng.random(W))<2*(lp_new-lp)
        X[ok]=prop[ok]; lp[ok]=lp_new[ok]
        if step>=burn:
            acc+=ok.sum(); tot+=W
            if (step-burn)%thin==0:
                _,e=logpsi_eloc(X,N,R,zeta,a,L); Es.append(e.copy())
                if store and (step-burn)%50==0: stored.append(X.copy())
    E=np.array(Es)  # T,W
    # walker-group SE: 32 groups of walkers, mean over time+walkers in group
    G=32; groups=E.reshape(E.shape[0],G,W//G).mean(axis=(0,2))
    mean=E.mean(); se=groups.std(ddof=1)/np.sqrt(G)
    out=dict(N=N,R=R,zeta=zeta,a=a,L=L,mean=float(mean),se=float(se),
             std=float(E.std()),acc=float(acc/tot),n=int(E.size))
    if store: out['configs']=np.concatenate(stored,axis=0)
    return out

if __name__=='__main__':
    # exact check: N=2,R huge -> -0.5/atom, eloc constant-ish; N=1 not used (parity code handles)
    rng=np.random.default_rng(0)
    X=rng.normal(scale=0.7,size=(5,1,3))
    lp,e=logpsi_eloc(X,1,10.0)
    print('N=1 eloc (exact -0.5):',e)
    import time; t=time.time()
    print(sample(4,10.0,W=512,burn=200,prod=1000,seed=3))
    print('sec',time.time()-t)
