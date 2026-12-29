"""Check the original 2D production engine against the independent compiler build."""
import json
from pathlib import Path
import sys
import numpy as np

from precision import engine, sha


def main(before,after,instance,weights,*runs):
    for f in ('state.py','train/engine.cpp'):
        assert sha(before/f)==sha(after/f)
    inst = json.loads(instance.read_text())
    p = dict(np.load(weights,allow_pickle=False))
    old = engine(before,'old')(inst,p,'double')
    new = engine(after,'new')(inst,p,'double')
    out=[]
    for k,path in enumerate(runs):
        z = np.load(path,allow_pickle=False)
        assert z['seed']==7511301+k and z['rows'].shape==(512,7,128)
        x = np.concatenate([z['x'],z['checks']])
        expected = np.concatenate([z['rows'][-1,0],[z['rows'][64*j,0,13*j] for j in range(8)]])
        a,la,sa,*_ = old.energy(p,x)
        b,lb,sb,*_ = new.energy(p,x)
        u,su,gu,_=old.run(p,x,1)
        v,sv,gv,_=new.run(p,x,1)
        for sign in (sb,su,sv):
            np.testing.assert_array_equal(sa,sign)
        np.testing.assert_allclose(a*1e6/113,expected,rtol=0,atol=1e-7)
        diff = (a-b)*1e6/113
        np.testing.assert_allclose(diff,0,rtol=0,atol=1e-4)
        np.testing.assert_allclose(u,v,rtol=0,atol=1e-6)
        np.testing.assert_allclose(gu,gv,rtol=0,atol=1e-6)
        out.append(dict(seed=int(z['seed']),n=len(x),max_log=max(abs(u-v)),max_log_energy=max(abs(la-lb)),
                        max_grad=np.max(abs(gu-gv)),sign_mismatches=0,max_energy=max(abs(diff)),bias=diff.mean()))
    print(json.dumps(out,indent=2,allow_nan=False,default=float))


if __name__=='__main__':
    main(*(Path(a).resolve() for a in sys.argv[1:]))
