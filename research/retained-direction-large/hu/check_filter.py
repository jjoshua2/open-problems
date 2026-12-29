"""Export a frozen Hubbard trial, then check actual signed nearest-neighbor sums."""
import shutil, sys,json,hashlib
from pathlib import Path
import numpy as np
from filter_state import build
u=int(sys.argv[1])
fit=json.load(open(f'../diag-{u}.json'))
parent=dict(np.load(f'{u}/state.npz'))
names=fit['train'][0]['names']
dest=Path(f'filter{u}')
dest.mkdir(exist_ok=True)
for name in ('gradient.py','filter_state.py'):
    shutil.copyfile(name,dest/name)
for name in ('host_state.py','host.cpp','prf.cpp','cbf.cpp'):
    shutil.copyfile(Path(str(u))/name,dest/name)
sys.path.insert(0,str(dest.resolve()))
import importlib.util
spec=importlib.util.spec_from_file_location('exported',dest/'filter_state.py')
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
out={}
for kind in ('freeH_half','history_half'):
    c=np.array(fit['fits'][kind][-1]['coef'])
    file=dest/(kind+'.npz')
    np.savez(file,**parent,response_coef=c,response_names=np.array(names))
    apply=mod.build(str(file))
    results=[]
    for seed in [15911,15912]:
        z=np.load(f'diag{u}-{seed}.npz')
        idx=np.r_[np.arange(6)*len(z['x'])//6,np.argsort(abs(z['el']-np.median(z['el'])))[-2:]]
        x=z['x'][idx]
        x=np.column_stack([x>>1,x&1]).astype(np.int8)
        want=(c[0]*z['el'][idx]+z['h'][idx]@c[1:])/(c[0]+z['f'][idx]@c[1:])
        observed=[]
        for row in x:
            xs=[row]
            signs=[]
            for i in np.flatnonzero(row):
                for t in parent['nn'][i%64]:
                    j=t+(64 if i>=64 else 0)
                    if row[j]:continue
                    p=row.copy()
                    p[i],p[j]=0,1
                    xs.append(p)
                    lo,hi=sorted((i,j))
                    signs.append(-1. if row[lo+1:hi].sum()%2==0 else 1.)
            y=apply(np.asarray(xs))
            e=u*int(row[:64]@row[64:])+signs@np.exp(y[1:]-y[0])
            observed.append(e)
        err=float(np.max(abs(observed-want))/64)
        print(u,kind,seed,'max error/site',err,flush=True)
        assert err<1.e-7
        results.append(dict(seed=seed,indices=idx.tolist(),max_error_per_site=err))
    out[kind]=dict(checks=results,sha256=hashlib.sha256(file.read_bytes()).hexdigest())
(dest/'parity.json').write_text(json.dumps(out,indent=2)+'\n')
