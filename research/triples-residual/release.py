"""Make a standalone JAX entry using the immutable parent checkpoint."""
import os,sys,json,hashlib,importlib.util,shutil
from pathlib import Path
import numpy as np
from features import Basis
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
pr=os.environ["CELL"]
m=json.loads(Path("parents.json").read_text())[pr]
src=Path(os.environ["SOURCE"])
out=Path("entry");out.mkdir()
b=Basis(pr)
assert b.d==3
fit=Path(f"data/{pr}.json")
assert digest(fit)==json.loads(Path("locked.json").read_text())[pr]
z=json.loads(fit.read_text())
c=z["arms"]["selected"];p=dict(zip(z["keys"],c[1:]))
assert digest(src/m["params"])==m["sha"]

inst=json.loads(Path(os.environ["INSTANCE"]).read_text())
assert inst["instance_id"]==m["id"]
weights=np.concatenate([g[:,4]*p[f"t_motion{i}"] for i,g in enumerate(b.parts)])
local=[[p[f"p_rad{q}{i}"] for i in (0,1)]+
       [p[f"t_local{q}{a}{i}{j}"] for a in (0,1) for i,j in [(0,0),(0,1),(1,1)]] for q in range(3)]
const=dict(instance=m["id"],offset=c[0],local=local,rs=b.rs,dk=float(b.dk),
    cc=[p[f"p_charge{i}"] for i,k in enumerate(b.grid) for _ in k],
    ss=[p[f"p_spin{i}"] for i,k in enumerate(b.grid) for _ in k],
    waves=np.concatenate(b.grid).tolist(),ks=b.k.tolist(),
    idx=np.concatenate(b.parts)[:,:4].astype(int).T.tolist(),weights=weights.tolist())
learned=("offset","cc","ss","local","weights")
state=dict(np.load(src/m["params"]))
assert not any(k.startswith("residual_") for k in state)
np.savez(out/"params.npz",**state,**{"residual_"+k:np.asarray(const.pop(k),dtype=np.float64) for k in learned})
original=(src/m["state"]).read_text()
assert original.count("def build(")==1
file=out/"state.py"
file.write_text(original.replace("def build(","def _parent_build(")+
    "\n# Fixed cell geometry, parent "+m["pin"]+"\n"+
    "".join("_"+k+" = "+repr(v)+"\n" for k,v in const.items())+Path("portable.py").read_text())
print("ENTRY",pr,digest(file),digest(out/"params.npz"),digest(fit))
if sys.argv[1:]==['--source-only']:sys.exit(0)
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as j
spec=importlib.util.spec_from_file_location("frozen",file)
model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
params=dict(np.load(out/"params.npz"))
a=np.load("parent/sample.npz")
ix=np.linspace(0,len(a["X"])-1,128,dtype=int)
X=a["X"][ix];x=X.reshape(len(X),42)
keys,v,g=b.gas(X)
assert keys==z["keys"]
f=1+v@c[1:]+c[0]
grad=g@c[1:]
fv,dv=jax.jit(jax.vmap(jax.value_and_grad(lambda y:model._residual(y,tuple(params['residual_'+k] for k in learned)))))(x)
logpsi=a["A"][ix]+np.log(abs(f))+1j*np.pi*(a["S"][ix]*np.sign(f)<0)
s,l=jax.jit(model.build(inst))(params,x)
err=[float(np.max(abs(u))) for u in [fv-f,dv-grad.reshape(x.shape),l-logpsi.real,s-np.cos(logpsi.imag)]]
spec0=importlib.util.spec_from_file_location("inline",Path("entries")/pr/"state.py")
inline=importlib.util.module_from_spec(spec0);spec0.loader.exec_module(inline)
s0,l0=jax.jit(inline.build(inst))(state,x)
err.extend([float(np.max(abs(s-s0))),float(np.max(abs(l-l0)))])
print("PACKAGE ERRORS",err)
assert max(err)<1e-8
np.savez(out/"reference.npz",x=x,logpsi=logpsi)
def trace(fun):
    def one(y):
        def logamp(x):return fun(params,x[None])[1][0]
        def component(t):
            def first(x):return jax.jvp(logamp,(x,),(t,))[1]
            g,h=jax.jvp(first,(y,),(t,))
            return g*g+h
        return -.5*jax.vmap(component)(j.eye(42)).sum()
    return np.array(jax.jit(jax.vmap(one))(x[:3]))
e=np.max(abs(trace(model.build(inst))-trace(model.build(inst,False))))
def inline_forward(_,x):return inline.build(inst)(state,x)
e=max(e,np.max(abs(trace(inline_forward)-trace(model.build(inst)))))
print("TRACE ERROR",float(e))
assert e<1e-7
