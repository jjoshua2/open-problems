"""Attach the selected frozen Hubbard residual to the original compiled host."""
import hashlib,json,os,sys
from pathlib import Path
import numpy as np
from features import Basis
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
m=json.loads(Path("parents.json").read_text())["421"]
path=Path(os.environ["SOURCE"])/m["params"]
assert digest(path)==m["sha"]
fit=Path("data/421.json")
assert digest(fit)==json.loads(Path("locked.json").read_text())["421"]
a=json.loads(fit.read_text())
c=np.array(a["arms"]["selected"])
b=Basis("421")
assert len(b.parts)==3
out=Path("entry")
with np.load(path) as data:
    np.savez_compressed(out/"params.npz",**dict(data),residual_coef=c,residual_k=b.k,
                        **{"residual_motion"+str(i):t for i,t in enumerate(b.parts)})
print("ENTRY","421",digest(out/"state.py"),digest(out/"params.npz"),digest(fit))
if "--source-only" in sys.argv:sys.exit(0)
from entry.state import build,Correction
q=np.load("parent/sample.npz")
ix=np.linspace(0,len(q["X"])-1,256,dtype=int)
x=q["X"][ix]
k,v=b.lattice(x)
assert k==a["keys"]
f=1+c[0]+v@c[1:]
ref=q["A"][ix]+np.log(abs(f))+1j*np.pi*(q["S"][ix]*np.sign(f)<0)
fun=build(str(out/"params.npz"))
err=[]
for y in [fun(x),fun(x[::-1])[::-1],np.concatenate([fun(t) for t in np.split(x,4)])]:
    err.append(float(max(abs(ref.real-y.real).max(),abs(np.angle(np.exp(1j*(ref.imag-y.imag)))).max())))
print("PACKAGE ERRORS",err,fun.stats())
assert max(err)<1e-7
np.savez(out/"reference.npz",x=x,logpsi=ref)
