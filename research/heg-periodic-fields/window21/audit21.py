# SPDX-License-Identifier: Apache-2.0
"""Offline checks of this six-pair archive. No sampler, JAX, git or private data."""
import hashlib
import json
import math
from pathlib import Path

D=Path(__file__).resolve().parent/'data'
R='9d3ac1701450cee06016a8e7cb9c863ca7537dc0'
F='c33ce403b20e71c6776f03eab727efa4cd9f1f0a'
U='83528b6fd8fe40032b6ff8f5d33c30b8a3db42be'
PAIRS={'pair38':(None,2026122701,R),'pairrounds':('rounds',9122903,R),
       'pairregular':('regular',9122911,R),'pairstar':('star',9122931,R),
       'upstreamstar':('star',9122941,U),'pairstarFine':('starFine',9122951,F)}

def read(p):
    return json.loads(p.read_bytes())

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def check(d,name):
    key,seed,rev=PAIRS[name]
    p=d/name
    a=read(p/'audit.json')
    assert a['resourceEnd']['code']==0 and not a['resourceEnd']['RSSlimitStop']
    files={'entry','plan','summary','first','second'}
    assert a['hashes']=={f+'.json':digest(p/(f+'.json')) for f in files}
    plan=read(p/'plan.json')
    r=plan['provenance']
    summary=read(p/'summary.json')
    entry=read(p/'entry.json')
    assert r['verifier_commit']==rev and r['kernel_sha256'] is None
    instance=read(d/'instance30.json')
    canonical=json.dumps(instance,sort_keys=True,separators=(',',':')).encode()
    assert hashlib.sha256(canonical).hexdigest()==r['instance_sha256']
    assert plan['mode']==summary['mode']==('local upstream' if rev==U else 'research')
    assert plan['seeds']==[seed,seed+1] and summary['passed'] and not summary['problems']
    assert entry['verified'] and entry['second_sampler'] and len(entry['measurements'])==2
    if key:
        assert digest(d/(key+'.npz'))==r['checkpoint_sha256']
        assert digest(d/(key+'ref.npz'))==plan['reference_sha256']
        assert r['state_file_sha256']=='8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'
        assert json.loads(a['logs']['logpsi.log'])['pass']
    else:
        # The #38 inputs live on their published branch. Compare to the recorded identity.
        assert r['checkpoint_sha256']=='197f11496c7b29db6b1ce499db988120b8cc73a3ad6916aca1d8c516d0380d9c'
        assert r['state_file_sha256']=='53a5f086c406b0bd32dddf56378bb3418fea70375cc744c60e9c55b19fbd202e'
    vals=[]
    ids=set()
    for i,(tag,move,burn) in enumerate([('first','all',2000),('second','one',42000)]):
        c=read(p/(tag+'.json'))
        assert c['instance_id']==entry['instance_id']==instance['instance_id']=='HEG2D/square_21_P_21_0_30'
        assert (c['seed'],c['variant'],c['moves'],c['n_burn'])==(seed+i,tag,move,burn)
        assert (c['n_chains'],c['n_steps'],c['n_samples'],c['budget_samples'])==(128,512,65536,65536)
        assert c['qualified'] and len(c['physics_gates'])==9 and all(g['pass'] for g in c['physics_gates'])
        assert all(c[k]==v for k,v in entry['measurements'][i].items())
        ids.add(c['state_hash'])
        if rev!=U:
            assert c['research']==r and c['heg_workers']==3 and c['full_budget']
        else:
            assert 'research' not in c and 'heg_workers' not in c
        v=c['values']
        err=max(v[k] for k in ('sigma_chain_means','sigma_blocking','sigma_iat'))
        assert math.isclose(c['sigma_per_site'],err/21,rel_tol=1.e-10)
        assert math.isclose(c['energy_per_site'],c['energy_total']/21,rel_tol=1.e-12)
        vals.append((c['energy_per_site'],c['sigma_per_site']))
    assert len(ids)==1
    w=sum(s**-2 for _,s in vals)
    e=sum(x/s**2 for x,s in vals)/w
    se=w**-.5
    assert abs(e-summary['energy_per_site'])<1.e-14 and abs(se-summary['sigma_per_site'])<1.e-14
    unreliable=summary['unreliable_sigma_seeds']
    assert unreliable==([seed,seed+1] if key=='regular' else [])
    print(name,'%.6f ± %.6f'%(e*1.e6,se*1.e6),summary['warnings'],'unreliable',unreliable)
    return (e*1.e6,se*1.e6)

def audit(d=D):
    assert len({s+i for k,s,r in PAIRS.values() for i in range(2)})==12
    scores={k:check(d,k) for k in PAIRS}
    for key,seed in [('starFine',9122971),('star',9122972)]:
        c=read(d/(key+'crowding210.json'))
        assert c['checkpoint_sha256']==digest(d/(key+'.npz'))
        assert c['seed']==seed and c['dissolved']==c['chains']==128
        assert c['verdict']=='clear' and c['moves']==4000 and c['uniform']['apart']==0
    (x,s),(y,t)=scores['pair38'],scores['pairstar']
    print('Matched research gain over #38 (µHa/e) %.6f ± %.6f'%(x-y,math.hypot(s,t)))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    audit()
