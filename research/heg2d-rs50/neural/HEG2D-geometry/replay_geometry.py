# SPDX-License-Identifier: Apache-2.0
"""Reconstruct all paired comparisons from the deposited series."""
import json,sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'HEG2D-wave-backflow'))
from replay_triads import combine,stats,sem
from summarize_direct import split
out=root/'geometry'
archive=[643021,643022]
fresh=[643151,643152]
def contrast(a,b):
    m,z,jack,_=[x-y for x,y in zip(stats(a),stats(b))]
    se=max(sem(z.mean(1)),23*sem(jack),*(sem(z.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
    halves=[stats(a[:,i:i+200])[0]-stats(b[:,i:i+200])[0] for i in (0,200)]
    return dict(value=[m,se],halves=halves,loo_range=[jack.min(),jack.max()])
def row(s):
    a=dict(np.load(out/f'series{s}.npz'))
    b=dict(np.load(out/f'depth{s}.npz'))
    for tag in a.keys()&b.keys():
        np.testing.assert_allclose(a[tag],b[tag],atol=1e-7,rtol=0)
    a.update(b)
    np.testing.assert_allclose(a['unitary'][:,:,0],0.,atol=1e-12)
    result={k+'-joint':contrast(v,a['joint']) for k,v in a.items() if k!='joint'}
    for tag in ['triples-bare','reverse-bare','unitary-bare','linear-reverse','free18-base',
                'scaled18-fixed18','increment18-fixed18','tied18-triples','tied18-scaled18','joint-bare']:
        lhs,rhs=tag.split('-')
        result[tag]=contrast(a[lhs],a[rhs])
    corr={k:np.corrcoef((v[:,:,0]-a['bare'][:,:,0]).ravel(),(a['joint'][:,:,0]-a['bare'][:,:,0]).ravel())[0,1]
          for k,v in a.items() if k in ['reverse','linear','triples','anisotropy']}
    info=dict(contrasts=result,overlap={k:stats(v)[3] for k,v in a.items()},correlation=corr,
              rhat=dict(reference_energy=split(a['base'][:,:,1]),joint_weights=split(a['joint'][:,:,0])))
    if s in fresh:
        raw=np.load(out/f'{s}.npz')
        z=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
        info['rates']=raw['rates'].mean(0).tolist()
        info['rhat']['spin1']=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26)
        info['rhat']['charge1']=split((abs(z.sum(2))**2).sum(-1)/26)
    return info
def main():
    rows={s:row(s) for s in fresh+archive}
    totals={}
    for tag in rows[fresh[0]]['contrasts']:
        u,v,w,t=[rows[s]['contrasts'][tag]['value'] for s in fresh+archive]
        totals[tag]=dict(fresh=combine([u,v]),archived=combine([w,t]),both=combine([combine([u,w]),combine([v,t])]))
        print(f'{tag:25s}',np.round(list(totals[tag].values()),4).ravel())
    for s,d in rows.items():
        print(s,d['rhat'],min(d['overlap'].values()))
    dest=out/'summary.json'
    val=json.dumps(dict(rows=rows,totals=totals),indent=2,allow_nan=False)
    if dest.exists():
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
        check(json.loads(val),json.loads(dest.read_text()))
        print('All contrasts and diagnostics reproduced.')
    else:dest.write_text(val)
if __name__=='__main__':main()
