"""Independent evaluation of the entire frozen panel. Positive gain means lower energy."""
import hashlib,json,os
from pathlib import Path
import numpy as np
from moments import compute,moments

def score(keys,val,E,kin,B,info,fit):
    assert keys==fit["keys"] and info["pr"]==fit["control"]["pr"]
    assert info["sample_sha256"]!=fit["control"]["sample_sha256"]
    arms={"parent":np.zeros(len(keys)+1),**fit["arms"]}
    C=np.array(list(arms.values())).T
    names=list(arms)
    q=val@C[1:]+C[0]
    w=(1+q)**2
    pen=np.sum((kin@C[1:])*C[None,1:,:],axis=1)
    num=(E-E.mean())[:,None]*w+pen
    def leave(v):
        x=v.reshape(-1,B,v.shape[1]).mean(0)
        return (B*x.mean(0)-x)/(B-1)
    mu=num.mean(0)/w.mean(0)
    loo=leave(num)/leave(w)
    def se(x):return float(np.std(x)*np.sqrt(B-1))
    influence=(num-w*mu)/w.mean(0)
    ess=w.mean(0)**2/(w*w).mean(0)
    assert np.isfinite(loo).all() and mu[0]**2<1e-22
    assert abs(se(loo[:,0])-info["se"])<1e-11
    S,H=moments(val,E,kin,B)
    y=C.copy();y[0]+=1
    check=(y*(H.mean(0)@y)).sum(0)/(y*(S.mean(0)@y)).sum(0)
    info["matrix_error"]=float(max(abs(check-mu-E.mean())))
    assert info["matrix_error"]<1e-10
    def contrast(k,r):
        i,j=names.index(k),names.index(r)
        diff=influence[:,i]-influence[:,j]
        gain=float(mu[j]-mu[i]);err=se(loo[:,j]-loo[:,i])
        peak=float(abs(diff).max()/max(1e-12,abs(diff).sum()))
        frac=float(min(ess[i],ess[j]))
        low=float(1+min(q[:,i].min(),q[:,j].min()))
        clean=bool(peak<.05 and frac>.9 and low>0)
        return dict(gain=gain,se=err,peak=peak,ess=frac,min_f=low,clean=clean,
                    pass_gate=bool(clean and gain>max(1.e-7,3*err)))
    rows={}
    for i,k in enumerate(names):
        rows[k]=dict(energy=float(E.mean()+mu[i]),energy_se=se(loo[:,i]),
                     rms=float(np.sqrt((q[:,i]**2).mean())),penalty=float(pen[:,i].mean()/w[:,i].mean()),
                     **contrast(k,"parent"))
    inc={k+"-"+r:contrast(k,r) for k,r in [
        ("joint","pair"),("joint","joint_pair_part"),("joint_half","joint_half_pair_part"),
        ("joint_half","pair_half"),("separate","pair"),("separate_half","pair_half"),
        ("triple_half","reverse_triple"),("joint_half","reverse_joint")]}
    return dict(control=info,arms=rows,incremental=inc)

if __name__=="__main__":
    pr=os.environ["CELL"];phase=os.environ.get("PHASE","fresh")
    raw=Path("data/"+pr+".json").read_bytes()
    key=hashlib.sha256(raw).hexdigest()
    assert key==json.loads(Path("locked.json").read_text())[pr]
    fit=json.loads(raw)
    result=score(*compute(Path("parent"),pr,phase),fit)
    result["locked_sha256"]=key
    Path("scores.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("SCORE",json.dumps(result))
