"""Descriptive diagnostics only. No refit after unblinding."""
import json,os,hashlib
import numpy as np
from pathlib import Path
from features import Basis
from fit import orth
from moments import compute
from score import score

pr=os.environ["CELL"]
b=Basis(pr)
fit=json.loads(Path(f"data/{pr}.json").read_text())
keys=fit["keys"]
def support(X):
    vals=[]
    for i in range(0,len(X),128):
        x=X[i:i+128]
        k,v=(b.lattice(x) if b.hub else b.gas(x,False)[:2])
        assert k==keys
        vals.append(v)
    Z=np.column_stack([np.ones(len(X)),np.concatenate(vals)])
    stats={}
    for k,c in fit["arms"].items():
        f=1+Z@c
        w=f*f
        stats[k]=dict(overlap=float(f.mean()/np.sqrt(w.mean())),ess=float(w.sum()**2/(w@w)),
                      max_weight=float(w.max()/w.sum()),min_f=float(f.min()),max_f=float(f.max()))
    return stats
out={}
for phase in ["dev","fresh","confirm","longburn"]:
    path=Path(phase)
    if not path.exists():continue
    h=hashlib.sha256((path/"sample.npz").read_bytes()).hexdigest()
    a=np.load(path/"sample.npz")
    control=(fit if phase=="dev" else json.loads(Path(f"results/{pr}-{phase}.json").read_text()))["control"]
    assert h==control["sample_sha256"] and int(a["seed"])==control["seed"]
    out[phase]=dict(support=support(a["X"]),rows=len(a["X"]),sha256=h)
    if pr not in ("340","602"):continue
    # Decompose the *same* selected wavefunction in a fixed order: pairs,
    # then screened motion channels, then what is left of the local triples.
    # All projections use only the fitting overlap matrix.
    if phase=="dev":
        S=np.load("matrices/development.npz")["S"].mean(0)
        eye=np.eye(len(S));one=eye[:,:1]/np.sqrt(S[0,0])
        P=orth(S,eye[:,1:][:,[k.startswith('p_') for k in keys]],one)
        B=np.column_stack([one,P])
        M=orth(S,eye[:,1:][:,[k.startswith('t_motion') for k in keys]],B)
        c=np.array(fit["arms"]["selected"])
        pair=B@(B.T@S@c);motion=M@(M.T@S@c);other=c-pair-motion
        out["decomposition"]=dict(pair=float(pair@S@pair),motion=float(motion@S@motion),
             local=float(other@S@other),total=float(c@S@c))
        continue
    # Repurpose score's contrast names internally, and publish explicit labels below.
    import copy
    compare=copy.deepcopy(fit)
    compare["arms"].update(joint=c,pair=pair,joint_pair_part=pair+motion,
                           separate=pair+other,triple=motion)
    rows=score(*compute(path,pr,phase),compare)
    inc=rows["incremental"];arms=rows["arms"]
    out[phase]["attribution"]=dict(selected=arms["joint"],pair=arms["pair"],
        screened_only=arms["triple"],pair_screened=arms["joint_pair_part"],pair_local=arms["separate"],
        add_local_to_pair_screened=inc["joint-joint_pair_part"],add_local_to_pair=inc["separate-pair"],
        add_all_triples_to_pair=inc["joint-pair"])
    assert abs(arms["joint"]["gain"]-json.loads(Path(f"results/{pr}-{phase}.json").read_text())["arms"]["selected"]["gain"])<1e-12
print("SUPPORT",pr)
Path("diagnostics.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
