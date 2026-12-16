# SPDX-License-Identifier: Apache-2.0
"""Replay the size study extension without draws or a new fitting step."""
from replay import same,read
from base import *
import breadth,action,plasma,crossed,action_split
from audit import diag
import normalize_filter as nf,blind35,action_state,spectrum_audit
def aggregate_results():
    d={}
    for name in ['18','58','18new','26new','42','29','37','29pol','37pol','42local','21','26','29x','29s','37s']:
        folder,k=plasma.cases[name]
        z=np.load(Path(folder,k+'_arms.npz'))['z']
        y=np.load(Path('action',name+'.npz'))['z'][:,:,3]
        scores=read('action/'+name)['time_long3']
        d[name]=dict(energy=scores['energy'],vs_filter=scores['value'],vs_base=diag([z[0],y],{0:1,1:-1}),
                     vs_reciprocal=diag([z[5],y],{0:1,1:-1}),flagged=not scores['pass_stats'])
    return d
def replay():
    for k in breadth.keys:
        same(breadth.project(k)[0],dict(np.load(breadth.file(k))))
        same(breadth.report(k),read('breadth')[k])
    for name in crossed.rep:same(crossed.measure(name),read('crossed')[name])
    for name in plasma.dev:same(plasma.compare(name),read('plasma/'+name))
    labels=sorted([*plasma.new,*crossed.cases,'21','26'])
    for name in labels:same(action.score(name),read('action/'+name))
    same(action_split.summarize(labels),read('action_split'))
    same(aggregate_results(),read('action_totals'))
    for key in ['breadth_checks','crossed_checks','filter_checks','cross_filter_checks','adapter_errors']:
        for v in read(key).values():
            assert max(v.get('stress',{'unused':-1}).values())<0
            assert max(abs(t) for j,t in v.items() if j!='stress')<1.e-6
    for key in ['breadth','crossed']:
        for v in read(key).values():assert not v['flags']
    for name in nf.labels:same(nf.report(name),read('normalized')[name])
    same(blind35.report(),read('blind'))
    for key in ['blind_checks','norm_checks']:
        for v in read(key).values():assert max(v['stress'].values())<0
    for key in ['18','26','29','37','42','58']:
        case=plasma.cases[key][1]
        inst,p=action_state.generate(int(key),key in ['29','37'])
        assert inst==read('instances/'+case)
        _,saved,_=crossed.check_action.load(key)
        for j in saved:
            x=saved[j]
            if j=='p':
                x=np.pad(x,(0,8-len(x)))
                if key in ['29','37','42']:x=nf.convention.case(plasma.cases[key][0])[2]['normalized']
            np.testing.assert_allclose(x,p[j],atol=1.e-10)
    print('Verified size and filter summaries, including the saved rejected controls.')
if __name__=='__main__':
    import sys
    if '--write' in sys.argv:save('action_totals.json',aggregate_results())
    else:replay()
