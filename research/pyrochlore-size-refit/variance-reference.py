"""No optimization. Recreate reference log amplitudes from the earlier fixture spins."""
import numpy as np
from pathlib import Path
import json,hashlib
from stable import smooth
from sample import load
d=Path("variance-evidence")
d.mkdir(exist_ok=True)
z,i,j,g,_=load(96)
x=np.load("ref96.npz")["x"]
p=json.load(open("fit96.json"))["coefficients"]
old=Path("state96.dat").read_bytes()
new=Path("variance96.dat").read_bytes()
assert old[-200:]==np.array(p["extended"],"<f8").tobytes()
w=np.array(p["extvar"],"<f8")
assert new==old[:-200]+w.tobytes() and new!=old
ref=np.array([smooth(z,i,j,g,t,w,0) for t in x])
other=np.array([smooth(z,i,j,g,t,w,1) for t in x])
err=max(abs(np.expm1(other-ref)))
assert err<1e-7 and np.isfinite(ref).all()
np.savez_compressed('variance-ref96.npz',x=x,logpsi=ref)
(d/"variance-ref96.npz").write_bytes(Path("variance-ref96.npz").read_bytes())
record=dict(configurations=len(x),lines_max_difference=float(err),checkpoint=hashlib.sha256(new).hexdigest())
print(record)
(d/"reference.json").write_text(json.dumps(record,indent=1))
