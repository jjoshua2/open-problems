import numpy as np, itertools, json
rng=np.random.default_rng(44)
N=12; m=N//2
sets=list(itertools.combinations(range(N),m)); idx={s:i for i,s in enumerate(sets)}
big=list(itertools.combinations(range(N),m+1))
Inc=np.zeros((len(big),len(sets)))
for r,v in enumerate(big):
    sv=set(v)
    for u in sets:
        if set(u)<sv: Inc[r,idx[u]]=1
# projector ker Inc via SVD
U,S,Vt=np.linalg.svd(Inc)
rank=(S>1e-10).sum()
Q=Vt[rank:].T  # basis ker
print("sets",len(sets),"ker dim",Q.shape)
mask=np.zeros((len(sets),N),bool)
for k,u in enumerate(sets): mask[k,list(u)]=True

def exact(theta,g):
    c=np.cos(theta/2); s=np.sin(theta/2)
    # a_U = prod_i (c_i if up else s_i)
    loga=mask@np.log(np.abs(c))+(~mask)@np.log(np.abs(s))
    sign=np.prod(np.where(mask,np.sign(c),np.sign(s)),axis=1)
    a=sign*np.exp(loga)
    Pa=Q@(Q.T@a); W=Pa@Pa
    tan=np.tan(theta/2)
    coef=np.where(mask,-0.5*tan[None,:],0.5/tan[None,:])  # sets x N
    da=a[:,None]*coef
    Pda=Q@(Q.T@da)
    T=np.sum(g**2*np.sum(Pda**2,axis=0))
    return T/W

def surrogate(theta,D):
    alpha=0.5*np.angle(np.sum(np.exp(2j*theta)))
    phis=(np.arange(N+1)+0.5)*np.pi/(N+1)
    num=0j; den=0j
    for phi in phis:
        z=np.cos(phi)+1j*np.sin(phi)*np.cos(theta-alpha)
        u=np.sin(phi)*np.sin(theta-alpha)/z
        prod=np.prod(z)
        bracket=np.sum((np.conj(z)/z+u**2)*np.diag(D)) - u@D@u
        num+=prod*bracket; den+=prod
    return np.real(num)/(4*np.real(den))

results=[]
for trial in range(30):
    Y=rng.normal(size=(N,2)); q=np.array([0.7,0.0]); base=Y@q
    v=rng.normal(size=N)*0.5; w=rng.normal(size=(N,2))*0.5
    lams=np.linspace(-2,2,81); ex=[]; su=[]
    for lam in lams:
        theta=base+lam*v
        if np.min(np.abs(np.cos(theta/2)))<0.01 or np.min(np.abs(np.sin(theta/2)))<0.01:
            ex.append(np.nan); su.append(np.nan); continue
        grads=q[None,:]+lam*w; g=np.linalg.norm(grads,axis=1)
        J=np.zeros((N,2*N))
        for i in range(N): J[i,2*i:2*i+2]=grads[i]
        Jbar=J-J.mean(axis=0,keepdims=True); D=Jbar@Jbar.T
        ex.append(exact(theta,g)); su.append(surrogate(theta,D))
    ex=np.array(ex); su=np.array(su); ok=np.isfinite(ex)&np.isfinite(su)
    ex_o,su_o,lam_o=ex[ok],su[ok],lams[ok]
    if len(ex_o)<10: continue
    r=dict(trial=trial,lam_exact=float(lam_o[np.argmin(ex_o)]),lam_surr=float(lam_o[np.argmin(su_o)]),
        exact_min=float(ex_o.min()),exact_at_surr=float(ex_o[np.argmin(su_o)]),
        exact_at_0=float(ex_o[np.argmin(np.abs(lam_o))]),
        corr=float(np.corrcoef(ex_o,su_o)[0,1]),
        grad_sign_agree=float(np.mean(np.sign(np.gradient(ex_o))==np.sign(np.gradient(su_o)))))
    results.append(r); print(r,flush=True)
print("mean |lam diff|",np.mean([abs(r['lam_exact']-r['lam_surr']) for r in results]))
print("mean penalty surr-opt",np.mean([r['exact_at_surr']-r['exact_min'] for r in results]),
      "rel",np.mean([(r['exact_at_surr']-r['exact_min'])/r['exact_min'] for r in results]))
print("mean gain vs lam0 exact-opt",np.mean([r['exact_at_0']-r['exact_min'] for r in results]),
      "surr-opt",np.mean([r['exact_at_0']-r['exact_at_surr'] for r in results]))
print("mean corr",np.mean([r['corr'] for r in results]),"grad sign",np.mean([r['grad_sign_agree'] for r in results]))
json.dump(results,open('results.json','w'),indent=1)
