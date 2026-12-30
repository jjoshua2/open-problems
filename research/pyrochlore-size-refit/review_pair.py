"""Reconcile public GitHub artifact files against the score, plan and archived inputs."""
from pathlib import Path
import hashlib,json,sys,zipfile,math
import numpy as np
from qrec_verify import research as R

def check(n):
    folder=Path("evidence",str(n))
    def read(x):return json.loads((folder/x).read_text())
    def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
    archive=folder.with_suffix('.zip')
    with zipfile.ZipFile(archive) as z:
        for name in z.namelist():
            assert len(Path(name).parts)==1
            raw=z.read(name)
            p=folder/name
            if p.exists():assert p.read_bytes()==raw
            else:
                assert p.suffix=='.log'
                p.write_bytes(raw)
    plan,summary,entry=[read(k+'.json') for k in ('plan','summary','entry')]
    launch=json.load(open("measure-20261230.json"))
    ref=next(s for s in launch['sites'] if s['n']==n)
    assert plan['seeds']==ref['seeds']
    P=entry['research']
    assert P['verifier_commit']==ref['pin'] and P['checkpoint_sha256']==digest(f'state{n}.dat')
    assert P['spin_guide_sha256']==digest(f'{n}.npz')
    assert plan['reference_sha256']==digest(f'ref{n}.npz')
    assert read("logpsi.log")['pass']
    assert summary['mode']=='research' and not summary['problems'] and summary['passed']
    assert not any(summary['nonfinite_fields_by_sampler']) and not summary['burn_cap_seeds']
    assert not summary['unreliable_sigma_seeds'] and not entry['unreliable_sigma_seeds']
    assert entry['verified'] and entry['claim_ready'] and entry['new_record']
    inst=json.load(open(next(Path('.').glob(f'pyrochlore-*_{n}_P.json'))))
    cards=[]
    report=[]
    for i,label in enumerate(['first','second']):
        a=read(label+'.json')
        errors=R.audit_card(inst,a,label)
        assert not errors,errors
        d=read(label+'.diagnostics.json')
        assert a['seed']==d['seed']==plan['seeds'][i] and a['variant']==d['variant']==label
        assert a['n_samples']==65536 and a['n_burn']==4112 and a['qualified']
        assert a['research']['checkpoint_sha256']==P['checkpoint_sha256']
        assert a['research']['verifier_commit']==ref['pin']
        assert d['status']=='finished' and not d['aborted']
        assert a['state_hash']==entry['measurements'][i]['state_hash']
        t=d['tail_stability']
        report.append(dict(seed=a['seed'],variant=label,wall=a['wall_s'],energy=a['energy_per_site'],
          sigma=a['sigma_per_site'],warnings=[g for g in a['gates'] if g['status']!='pass'],
          advisories=a['spin_advisories'],tail_flags=t['warnings'],concentration=t['concentration'],
          guided_replays=a['guided_burn']['replays'],final_error=a['guided_burn']['max_final_error'],
          min_changes=a['guided_burn']['min_physical_changes']))
        cards.append(a)
    assert cards[0]['state_hash']==cards[1]['state_hash']
    e=np.array([a['energy_per_site'] for a in cards])
    s=np.array([a['sigma_per_site'] for a in cards])
    w=s**-2
    pooled=e@w/w.sum()
    err=1/math.sqrt(w.sum())
    assert abs(pooled-entry['energy_per_site'])<1e-12 and abs(err-entry['sigma_per_site'])<1e-12
    se=math.hypot(*s)
    assert abs(abs(e[0]-e[1])/se-summary['agreement_sigmas'])<1e-8
    old,sd=json.load(open(f'result{n}.json'))['reference']
    screening=json.load(open(f'result{n}.json'))['pooled']['energy']['extended']
    obj=dict(archive_sha256=digest(archive),mode=ref['role'],commit=ref['pin'],reports=report,
        energy=pooled,sigma=err,queue_delta=pooled-old,queue_error=math.hypot(err,sd),
        screen_gap_z=(pooled-screening['value'])/math.hypot(err,screening['se']))
    print(n,pooled,err,obj['queue_delta'],obj['queue_error'],obj['screen_gap_z'])
    json.dump(obj,open(folder/'audit.json','w'),indent=1)
if __name__=='__main__':
    for n in sys.argv[1:]: check(int(n))
