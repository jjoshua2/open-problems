"""Fit the local energy residual to the archived training chains only."""
import hashlib,json
from pathlib import Path
import numpy as np

def orth(S,V,exclude):
    # Gram-Schmidt in the metric <f g> of the frozen trained state.
    if exclude.shape[1]:V=V-exclude@(exclude.T@S@V)
    n=np.sqrt(np.maximum(np.diag(V.T@S@V),0))
    V=V[:,n>1e-10]/n[n>1e-10]
    if not V.shape[1]:return V
    d,A=np.linalg.eigh(V.T@S@V)
    keep=d>1.e-7*d.max()
    return V@(A[:,keep]/np.sqrt(d[keep]))

def directions(keys,S,H):
    n=len(keys)+1
    s,h=S.mean(0),H.mean(0)
    E=h[0,0]/s[0,0]  # respect floating-point normalization of <1,1>
    I=np.eye(n);one=I[:,:1]/np.sqrt(s[0,0])
    p=np.array([k.startswith('p_') for k in keys])
    old=np.array([k.startswith('t_motion') for k in keys])
    P=orth(s,I[:,1:][:,p],one)
    B=np.column_stack([one,P])
    T=orth(s,I[:,1:][:,~p],B)
    A=orth(s,I[:,1:]@old[:,None],one)
    overlap=float(np.max(np.abs(B.T@s@T)))
    assert overlap<1e-7 and np.max(abs(T.T@s@T-np.eye(T.shape[1])))<1e-6
    diag={"pair_rank":P.shape[1],"triple_rank":T.shape[1],"max_overlap":overlap}
    def solve(V,name):
        # The normalized Rayleigh quotient has first derivative 2g,
        # g = <O*(Eloc-E)>. Bound a noisy curvature away from zero.
        K=V.T@(h-E*s)@V
        ev,U=np.linalg.eigh(.5*(K+K.T))
        W=V@U
        scores=(H[:,:,0]-E*S[:,:,0])@W
        g=scores.mean(0)
        var=scores.var(0,ddof=1)/len(scores)
        med=max(1e-6,float(np.median(abs(ev))))
        den=np.maximum(ev,.1*med)+.05*med
        z2=g*g/np.maximum(var,1e-30)
        diag[name]=dict(max_z=float(np.sqrt(z2.max())),above_two=int((z2>4).sum()),
             noise_floor=float(np.sum(var/den)),raw_predicted=float(np.sum(g*g/den)),
             min_curvature=float(ev.min()),median_curvature=med)
        def limit(x):
            return W@(x*min(1.,.025/max(1.e-30,np.linalg.norm(x))))
        step=-g/den
        return limit(step),limit(step*np.maximum(0,1-2/np.maximum(z2,1e-30)))
    out={}
    for name,V in [("pair",P),("triple",T),("joint",np.column_stack([P,T])),("formula",A)]:
        out[name],out[name+"_shrink"]=solve(V,name)
    return out,diag

def gain(S,H,c):
    y=c.copy();y[0]+=1
    return H[:,0,0]/S[:,0,0]-np.einsum('i,bij,j->b',y,H,y)/np.einsum('i,bij,j->b',y,S,y)
def fit(keys,S,H):
    D,diag=directions(keys,S,H)
    cv={}
    folds=np.random.default_rng(915).permutation(len(S))%4
    for f in range(4):
        take=folds==f
        fitdir,_=directions(keys,S[~take],H[~take])
        for name,v in fitdir.items():
            for step in (.125,.25,.5,1.):
                k=(name,step)
                cv.setdefault(k,np.zeros(len(S)))[take]=gain(S[take],H[take],v*step)
    chosen={};arms={}
    def select(label,groups):
        choices=[]
        for (name,t),z in cv.items():
            if name.split("_")[0] not in groups:continue
            err=float(z.std(ddof=1)/np.sqrt(len(z)))
            choices.append((float(z.mean()-err),name,t,float(z.mean()),err))
        value,name,t,mu,err=max(choices)
        # Always report the nonzero proposal alongside the abstention rule.
        chosen[label]=dict(method=name,step=t,cv_gain=mu,cv_se=err,accepted=value>0)
        return t*D[name] if value>0 else D[name]*0.
    for g in ("pair","triple","joint","formula"):
        arms[g]=select(g,[g])
        arms[g+"_half"]=.5*D[g]
    arms["selected"]=select("selected",["pair","triple","joint","formula"])
    arms["separate"]=arms["pair"]+arms["triple"]
    arms["reverse_triple"]=-arms["triple_half"]
    arms["reverse_joint"]=-arms["joint_half"]
    arms["separate_half"]=arms["pair_half"]+arms["triple_half"]
    # Expose the portion of the joint proposal orthogonal to the paired channel.
    base=np.eye(len(keys)+1)
    p=np.array([k.startswith("p_") for k in keys])
    s=S.mean(0)
    P=orth(s,base[:,1:][:,p],base[:,:1]/np.sqrt(s[0,0]))
    for k in ("joint","joint_half"):
        arms[k+"_pair_part"]=P@(P.T@s@arms[k])
    for c in arms.values():
        assert np.isfinite(c).all() and abs(s[0]@c)<1.e-7 and c@s@c<=.051**2
    return arms,diag,chosen

if __name__=="__main__":
    path=Path("matrices/development.npz")
    a=np.load(path)
    keys=a["keys"].tolist()
    S,H=a["S"],a["H"]
    arms,diag,chosen=fit(keys,S,H)
    # A constant local energy must generate zero force.
    print("S00",S[:,0,0].min(),S[:,0,0].max())
    zero=H.copy()
    zero[:,0,:]=S[:,0,:]*.5;zero[:,:,0]=S[:,:,0]*.5
    assert max(np.linalg.norm(x) for x in directions(keys,S,zero)[0].values())<1e-10
    control=json.loads(Path("matrices/control.json").read_text())
    result=dict(control=control,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                keys=keys,diag=diag,chosen=chosen,arms={k:c.tolist() for k,c in arms.items()})
    Path("frozen.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FIT",json.dumps(dict(control=control,diag=diag,chosen=chosen)))
    print("FROZEN",hashlib.sha256(Path("frozen.json").read_bytes()).hexdigest())
