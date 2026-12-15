# SPDX-License-Identifier: Apache-2.0
"""Pool derivatives across checkpoints. Freeze one scalar and one joint comparison."""
import json
import numpy as np
from spin_response import FIT, ROOT, freq
from spin_map import STEP

if __name__=="__main__":
    paths = [ROOT/f"response_{s}.npz" for b in FIT for s in FIT[b]]
    arrays = [dict(np.load(path)) for path in paths]
    f,h,c = [np.mean([x[n] for x in arrays],0)*scale
             for n,scale in zip(["force","h","cov"],[1e6,1e6,1])]
    regularized = h+.1*np.diag(h.diagonal())+10*c
    assert np.linalg.eigvalsh(regularized).min()>0
    joint = -np.linalg.solve(regularized,f)
    old = np.zeros(16)
    old[8:10] = [STEP,-2*STEP]
    simple = old.copy()
    simple[0] = joint[0]
    params = dict(previous=old,simple=simple,joint=joint)
    report = dict(train=FIT,test={310052:[975431,975432],685120:[975435,975436]},
                  force=f.tolist(),hessian=h.tolist(),cov=c.tolist(),models={})
    for key,d in params.items():
        sd = float(np.sqrt(d@c@d))
        bound = abs(d[8:])@freq
        assert sd<.32 and bound<.25
        report["models"][key] = dict(params=d.tolist(),sd=sd,bound=bound,predicted=float(d@f+.5*d@h@d))
    (ROOT/"fit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report["models"])
