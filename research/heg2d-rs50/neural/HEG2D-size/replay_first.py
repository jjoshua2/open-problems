# SPDX-License-Identifier: Apache-2.0
from first_summary import *
import first_score as fs,first_repeat as fr,first_map as fm,first_long as fl
import first_follow as ff,first_combo as fc,first_edge as fe
from replay_residual import same
def trained():
    for name in ['prior','add','plasma','plus','warm','pure','shift']+[k+'2' for k in fr.arms[1:]]:
        d=np.load(folder/(name+'.npz'))
        init=int(d['init'])
        key=name.rstrip('2')
        state=fr.balanced(key,init) if key in ['pure','shift'] else fs.setup(key,init)
        assert int(d['seed'])==(1794000 if init==881 else 1797000)
        assert d['path'].shape==(25,958)
        same(fs.vector(state),d['path'][0])
        same(d['final'],d['path'][-8:].mean(0))
        assert all(np.linalg.norm(v)>0 for v in np.split(d['final']-d['path'][0],[54,118,182,950]))
        hist=read(name)
        assert len(hist)==24 and all(a['pressure']<0 and np.min(np.array(a['rates'])[:,0])>0 for a in hist)
def replay():
    trained()
    same(fe.audit(),read('edge'))
    same(fs.test(),read('starts'))
    assert max(max(a.values()) for a in read('validation').values())<1.e-6
    for k in fs.cases:
        for m in ['native','map']:same(fs.describe(k,m),read(k+'_'+m))
        print(k,'verified',flush=True)
    for k in ['repeat','out']:
        same(fr.result(k),read(k+'_native'))
        same(ff.more(k),read(k+'_extra'))
        print(k,'verified',flush=True)
    for k in fl.runs:
        same(fl.result(k),read(k))
        print(k,'verified',flush=True)
    for k in ['combo50','combo42']:
        same(fc.result(k),read(k))
        print(k,'verified',flush=True)
    same(summary(),read('decisions'))
if __name__=='__main__':replay()
