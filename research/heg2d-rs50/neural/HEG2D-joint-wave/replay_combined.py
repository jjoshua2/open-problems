# SPDX-License-Identifier: Apache-2.0
"""Replay estimates without JAX, compiled kernels, or a checkout beyond the three adjacent packages."""
import json,sys
import numpy as np
from pathlib import Path
folder=Path(__file__).resolve().parent
other=folder.parent/'HEG2D-wave-backflow'
if not other.is_dir():other=folder
sys.path.insert(0,str(other))
from replay_triads import combine,stats,sem
from summarize_direct import split
arc=[642831,642832,642891,642892]
fresh=[643021,643022]
out=folder/'combined'
def contrast(data,terms):
    def delta(values):
        vals=[stats(values[n]) for n in terms]
        return [sum(c*r[i] for c,r in zip(terms.values(),vals)) for i in range(3)]
    m,z,jack=delta(data)
    err=max(sem(z.mean(1)),23*sem(jack),*(sem(z.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
    halves=[delta({k:data[k][:,i:i+200] for k in terms})[0] for i in (0,200)]
    return dict(value=[m,err],halves=halves,loo_range=[jack.min(),jack.max()])
def evaluate(s):
    data=dict(np.load(out/f'corr{s}.npz'))
    data.update(dict(np.load(out/f'controls{s}.npz')))
    data['spin8']=np.load((out if s in fresh else other/'flow')/f'bridge{s}.npz')['joint']
    info={}
    for tag in ['previous-base','amplitude-base','separate-previous','conditional-previous','conditional_alone-base','joint_alone-base','joint-previous','joint-conditional','joint-separate','joint-base','joint-spin8','alt-previous']:
        a,b=tag.split('-')
        if a in data:info[tag]=contrast(data,{a:1.,b:-1.})
    info['interaction']=contrast(data,dict(conditional=1.,previous=-1.,conditional_alone=-1.,base=1.))
    info['joint']=contrast(data,dict(joint=1.))
    row=dict(results=info,overlap={k:stats(x)[3] for k,x in data.items()},rhat=dict(energy=split(data['base'][:,:,1]),logw=split(data['joint'][:,:,0])))
    if s in fresh:
        a=np.load(out/f'{s}.npz')
        z=np.exp(2j*np.pi*a['a'][:,:,2:54].reshape(24,400,26,2))
        row['rates']=a['rates'].mean(0).tolist()
        row['rhat']['spin1']=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26)
        row['rhat']['charge1']=split((abs(z.sum(2))**2).sum(-1)/26)
    return row
def main():
    rows={s:evaluate(s) for s in arc+fresh}
    totals={}
    for key in rows[fresh[0]]['results']:
        def mean(ss):
            return combine([rows[s]['results'][key]['value'] for s in ss])
        def pooled(ss):
            return combine([mean(ss[::2]),mean(ss[1::2])])
        report={'fresh':mean(fresh)}
        if key in rows[arc[0]]['results']:
            report.update(archived=pooled(arc),pooled=pooled(arc+fresh))
        totals[key]=report
        print(key, {k:np.round(v,5).tolist() for k,v in report.items()})
    for s,r in rows.items():
        print(s,r['rhat'],r['overlap']['joint'],r['results']['joint-previous']['halves'])
    dest=out/'summary.json'
    value=json.dumps(dict(rows=rows,totals=totals),indent=2,allow_nan=False)
    if dest.exists():
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
        check(json.loads(value),json.loads(dest.read_text()))
        print('All contrasts and diagnostics reproduced.')
    else:dest.write_text(value)
if __name__=='__main__':main()
