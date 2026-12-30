"""Leave out each whole chain on the held-out states. No changes to the estimates."""
import json,os,hashlib
from pathlib import Path
import numpy as np
from moments import compute
pr=os.environ["CELL"]
fit=Path(f"data/{pr}.json")
assert hashlib.sha256(fit.read_bytes()).hexdigest()==json.loads(Path("locked.json").read_text())[pr]
z=json.loads(fit.read_text())
c=np.array(z["arms"]["selected"])
out={}
for phase in ("fresh","confirm","longburn"):
    if not Path(phase).exists():continue
    keys,V,E,K,B,h=compute(Path(phase),pr,phase)
    original=json.loads(Path(f"results/{pr}-{phase}.json").read_text())
    assert h["sample_sha256"]==original["control"]["sample_sha256"] and keys==z["keys"]
    w=(1+c[0]+V@c[1:])**2
    e=E-E.mean()
    score=e*w+(K@c[1:])@c[1:]
    def loo(x):
        chains=x.reshape(-1,B).sum(0)
        return (chains.sum()-chains)/(len(x)-len(x)//B)
    centre=score.mean()/w.mean()
    full=e.mean()-centre
    estimates=loo(e)-loo(score)/loo(w)
    row=original["arms"]["selected"]
    assert abs(row["gain"]-full)<1e-12 and abs(row["se"]-estimates.std()*np.sqrt(B-1))<1e-12
    # Check leverage with the exact effect of excluding individual positions too.
    point=(e.sum()-e)/(len(E)-1)-(score.sum()-score)/(w.sum()-w)
    worst=int(abs(point-full).argmax())
    pressure=np.abs(e-(score-w*centre)/w.mean())
    out[phase]=dict(gain=float(full),chain_min=float(estimates.min()),chain_max=float(estimates.max()),
           chain_flips=int((estimates*full<0).sum()),point_flips=int((point*full<0).sum()),
           point_index=worst,largest_shift=float(abs(point[worst]-full)),
           peak=float(pressure.max()/pressure.sum()),chain_values=estimates.tolist())
    print("RANGE",pr,phase,float(full),estimates.min(),estimates.max(),out[phase]["chain_flips"],out[phase]["point_flips"])
    del V,E,K
Path("omissions.json").write_text(json.dumps(out,indent=2)+"\n")
