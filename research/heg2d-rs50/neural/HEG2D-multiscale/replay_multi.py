# SPDX-License-Identifier: Apache-2.0
"""Replay paired estimates, finite-mode tests and sampling diagnostics."""
from pathlib import Path
import numpy as np
import sys,json
from tune_replay import vary
here=Path(__file__).resolve().parent
out=here/'response2'
pkg=here.parent/'HEG2D-spin-charge'
sys.path.insert(0,str(pkg))
import replay_signed as old
from replay_signed import contrast,combine,stats,split
archive=[643151,643152,643021,643022,642831,642832,642891,642892,643271,643272,643391,643392]
fresh=[643511,643512,643631,643632]
final=[643751,643752]
allseeds=archive+fresh+final
def earlier(s):
    if s in old.test+old.hold:return old.out
    package,folder=(('HEG2D-geometry','geometry') if s in archive[:2] else ('HEG2D-joint-wave','combined')
                    if s in archive[2:4] else ('HEG2D-wave-backflow','flow'))
    loc=here.parent/package/folder
    return loc if loc.is_dir() else here/folder
def analyze(s):
    d=dict(np.load(out/f'scores{s}.npz'))
    means=d.pop('means')
    d.update(dict(np.load(out/f'confirm{s}.npz')))
    d.update(dict(np.load(out/f'gauss{s}.npz')))
    d['tuned']=vary(d,json.loads((out/'tune.json').read_text())['scale'])
    if s in archive:
        ref=np.load(old.out/f'power{s}.npz')
        np.testing.assert_allclose(d['previous'],ref['both'],rtol=0,atol=1e-7)
        np.testing.assert_allclose(d['base'],ref['base'],rtol=0,atol=1e-7)
    d['spin8']=np.load((earlier(s) if s in archive else out)/f'bridge{s}.npz')['joint']
    assert all(z.shape==(24,400,2) and np.isfinite(z).all() for z in d.values())
    pairs=[k+'-previous' for k in d if k not in ('previous','spin8','base')]
    for k in ('simple','rounded','smooth','linear','match','energy','free','previous','gauss','strong','tuned'):
        pairs.extend([k+'-base',k+'-spin8'])
    pairs.extend(['linear-static','match-linear','energy-match','energy-free','wide-linear','refreshed-linear',
                  'smooth-free','simple-smooth','smooth-energy','mixed-smooth','one-linear','rounded-simple','one-static'])
    pairs.extend(['gauss-rounded','gauss-simple','gauss-smooth','strong-gauss','soft-gauss','gauss2-gauss','gauss4-gauss','gauss5-gauss','gauss-energy','gauss-linear','gauss-static','gauss-free','smooth-refreshed','simple-free','linear-free','linear-twice'])
    pairs.extend(['tuned-gauss','tuned-smooth','tuned-simple','tuned-energy','tuned-strong','tuned-free','tuned-linear'])
    results={}
    for key in pairs:
        a,b=key.split('-')
        results[key]=contrast(d,{a:1,b:-1})
    for key in ['previous','smooth','simple','rounded','linear','match','energy','free','mixed','gauss','strong','tuned']:
        results[key]=contrast(d,{key:1})
    rhat={}
    for name in ['simple','smooth','linear','energy','free','gauss','strong','tuned']:
        z=stats(d[name])[1]-stats(d['previous'])[1]
        rhat[name]=dict(weight=split(d[name][:,:,0]),energy=split(d[name][:,:,1]),influence=split(z))
    res=dict(results=results,overlap={k:stats(z)[3] for k,z in d.items()},rhat=rhat,
             powers={k:float(np.max(abs(r/means[0]-1))) for k,r in zip(('linear','match','energy'),means[1:])})
    if s not in archive:
        raw=np.load(out/f'{s}.npz')
        assert int(raw['base'])==(310052 if s%2 else 685120)
        z=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
        res['acceptance']=raw['rates'].mean(0).tolist()
        rhat['raw']=dict(spin=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26),
                         charge=split((abs(z.sum(2))**2).sum(-1)/26),
                         charge3=split((abs((z**3).sum(2))**2).sum(-1)/26))
    return res
def run():
    rows={s:analyze(s) for s in allseeds}
    estimates={}
    for k in rows[fresh[0]]['results']:
        def mean(ss):return combine([rows[s]['results'][k]['value'] for s in ss])
        def pool(ss):return combine([mean(ss[::2]),mean(ss[1::2])])
        r=dict(archive=pool(archive),first=pool(fresh),confirmation=mean(final),new=pool(fresh+final),
               all=pool(allseeds),base310052=mean(allseeds[::2]),base685120=mean(allseeds[1::2]))
        estimates[k]=r
        print(k,' '.join(f'{a:.4f}({b:.4f})' for a,b in r.values()))
    result=json.dumps(dict(estimates=estimates,rows=rows),indent=2,allow_nan=False)
    dest=out/'summary.json'
    if dest.exists():
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for key in a:check(a[key],b[key])
            else:np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
        check(json.loads(result),json.loads(dest.read_text()))
        print('All differences and diagnostics verified.')
    else:dest.write_text(result)
if __name__=='__main__':run()
