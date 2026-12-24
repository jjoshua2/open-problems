import os, sys, json
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,"/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2")
sys.path.insert(0,"/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2/submission-fcc102b2")
sys.path.insert(0,"/home/hatch/workspace/qmbl-refit-114b20/n07")
import jax
jax.config.update("jax_enable_x64", True)
import fcc102 as F
import state as packaged
import state_refit as n07

inst={"model":"HEG3D","lattice":"fcc","params":{"N_up":51,"N_dn":51,"rs":2.0,"twist":"Gamma"}}
# N-07 support check
try:
    n07.geometry(inst); n07_support="accepted (unexpected)"
except Exception as e:
    n07_support=f"rejected: {e}"
z=np.load("/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2/submission-fcc102b2/params.npz")
params={k:z[k] for k in ("u_par","u_anti","eta_par","eta_anti","p")}
theta=z["theta36"]
d=np.load("/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2/final_state.npz")
x=d["samp"][:,::15].reshape(-1,306)[:240]
rng=np.random.default_rng(7)
xr=(rng.uniform(size=(48,102,3))@F.A).reshape(48,-1)
out={}
for name,xx in [("stored",x),("uniform",xr)]:
    sign,la=packaged.build(inst)(params,xx)
    la=np.asarray(la); sign=np.asarray(sign)
    la_np=F.logabs_fast(theta,xx)
    # swap two same-spin electrons: sign flip, logabs same
    xs=xx.copy(); a=xs[:,0:3].copy(); xs[:,0:3]=xs[:,3:6]; xs[:,3:6]=a
    s2,l2=packaged.build(inst)(params,xs)
    out[name]=dict(n=len(xx),max_abs_dlogabs=float(np.max(np.abs(la-la_np))),
                   mean_dlogabs=float(np.mean(la-la_np)),
                   swap_max_abs_dlogabs=float(np.max(np.abs(np.asarray(l2)-la))),
                   swap_sign_flip=bool(np.all(np.asarray(s2)==-sign)))
print(json.dumps(dict(n07_support=n07_support,parity=out,theta_norm=float(np.linalg.norm(theta))),indent=1))
json.dump(dict(n07_support=n07_support,parity=out),open("parity.json","w"),indent=1)
