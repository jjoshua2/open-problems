"""Sufficient statistics for constrained optimization and independent scoring."""
import hashlib,json,os,time
from pathlib import Path
import numpy as np
from features import Basis,OLD

def compute(source,pr,phase):
    start=time.monotonic()
    parent=json.loads((OLD/"parents.json").read_text())[pr]
    previous=json.loads((OLD/"measurements.json").read_text())
    digest=hashlib.sha256((source/"sample.npz").read_bytes()).hexdigest()
    a=np.load(source/"sample.npz")
    X,E,B=a["X"],a["E"],int(a["B"])
    seed=int(a["seed"]);dev=phase=="dev"
    if dev: assert digest==previous["projection"][pr]["sha256"]
    else: assert digest!=previous["projection"][pr]["sha256"]
    assert seed=={"dev":390000,"fresh":590000,"confirm":690000,"longburn":790000}[phase]+int(pr)
    assert len(E)%B==0 and np.isfinite(E).all()
    b=Basis(pr);Q=len(E);n=b.sites
    if b.hub:
        keys,x=b.lattice(X[:8]);_,xx=b.lattice(X[:8].reshape(-1,2,64)[:,::-1])
        _,xt=b.lattice(np.roll(X[:8].reshape(-1,2,8,8),1,axis=-1))
        err=max(abs(x-xx).max(),abs(x-xt).max())
    else:
        keys,x,g=b.gas(X[:8]);v=np.random.default_rng(1024).normal(size=X[:8].shape)
        h=1.e-6
        fd=(b.gas(X[:8]+v*h,False)[1]-b.gas(X[:8]-v*h,False)[1])/(2*h)
        err=max(abs(fd-(g*v[...,None]).sum((1,2))).max(),abs(g.sum(1)).max(),
                abs(b.gas(X[:8,::-1],False)[1]-x).max())
    print("FEATURES",pr,keys,"symmetry/FD error",err,flush=True)
    assert err<2e-6
    F=len(keys)
    val=np.empty((Q,F));kin=np.empty((Q,F,F))
    hoperr=0.
    if b.hub:
        edge=np.load(source/"edges.npy")
        assert np.isfinite(edge).all()
        nn=np.array([[8*((i//8+a)%8)+(i%8+c)%8 for a,c in [(1,0),(0,1),(-1,0),(0,-1)]] for i in range(64)])
        src=np.arange(128).repeat(4); dst=np.r_[nn.ravel(),nn.ravel()+64]
        pos=0
        for first in range(0,Q,16):
            x=X[first:first+16];last=first+len(x)
            z=b.lattice(x)[1];val[first:last]=z
            ix,t=np.nonzero((x[:,src]==1)&(x[:,dst]==0))
            H=edge[pos:pos+len(ix)];pos+=len(ix)
            y=x[ix].copy()
            y[np.arange(len(ix)),src[t]]=0;y[np.arange(len(ix)),dst[t]]=1
            w=b.lattice(y)[1]-z[ix]
            local=(8*(x[:,:64]*x[:,64:]).sum(1)-np.bincount(ix,weights=H))/n
            hoperr=max(hoperr,abs(local-E[first:last]).max())
            ptr=np.r_[0,np.cumsum(np.bincount(ix))]
            for j,(lo,hi) in enumerate(zip(ptr,ptr[1:])):
                u=w[lo:hi]
                kin[first+j]=u.T@(u*H[lo:hi,None])/(2*n)
        assert pos==len(edge) and hoperr<1e-6
    else:
        for first in range(0,Q,96):
            x=X[first:first+96]
            _,z,g=b.gas(x)
            val[first:first+len(x)]=z
            g=g.reshape(len(x),-1,F)
            kin[first:first+len(x)]=(g.transpose(0,2,1)@g)/(2*n)
    assert np.isfinite(kin).all() and np.isfinite(val).all()
    mot=np.array([k.startswith("t_motion") for k in keys],float)
    old=val@mot-b.center
    def chain(x):return x.reshape(-1,B).mean(0)
    mu=chain(E)
    old_error=None
    if dev:
        # The old pilot used the first third and its holdout used the rest.
        use=np.arange(Q)%B>=B//3
        w=(1+old[use])**2
        old_delta=E[use].mean()-(np.sum(E[use]*w)+np.sum(mot@kin[use]@mot))/w.sum()
        old_error=float(abs(old_delta-previous["density"][pr]["arms"]["unit"]["gain"]))
        print("REPLAY",old_delta,old_error,flush=True)
        assert old_error<2.e-8
    info=dict(pr=pr,phase=phase,seed=seed,sample_sha256=digest,chains=B,rows=Q,
              old_error=old_error,hop_error=float(hoperr),feature_error=float(err),
              energy=float(E.mean()),se=float(mu.std(ddof=1)/np.sqrt(B)))
    info["parent_z"]=float(abs(info["energy"]-parent["bar"])/np.hypot(info["se"],parent["se"]))
    print("CONTROL",json.dumps(info),round(time.monotonic()-start,2),flush=True)
    assert info["parent_z"]<4
    return keys,val,E,kin,B,info

def moments(val,E,kin,B):
    # Each independent chain contributes one overlap and one Hamiltonian matrix.
    Z=np.column_stack([np.ones(len(val)),val])
    y=Z.reshape(-1,B,Z.shape[1]).transpose(1,0,2)
    e=E.reshape(-1,B).T[:,:,None]
    q=y.transpose(0,2,1)/y.shape[1]
    S=q@y
    H=q@(y*e)
    H[:,1:,1:]+=kin.reshape(-1,B,val.shape[1],val.shape[1]).mean(0)
    return S,H
if __name__=="__main__":
    key,V,E,K,B,info=compute(Path('parent'),os.environ["CELL"],"dev")
    S,H=moments(V,E,K,B)
    np.savez_compressed("development.npz",keys=key,S=S,H=H)
    Path("control.json").write_text(json.dumps(info,indent=2))
