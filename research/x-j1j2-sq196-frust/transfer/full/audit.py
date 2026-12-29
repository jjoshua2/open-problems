"""Audit archived runs offline, without executing the host or touching a scorer."""
from pathlib import Path
import hashlib,json,math,sys

if not __debug__:
    raise RuntimeError('Audit requires assertions. Omit -O and PYTHONOPTIMIZE.')

def read(path):
    return json.loads(Path(path).read_text())

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def assess(n):
    root=Path(str(n))
    d=root/'pair'
    p=read(d/'plan.json')
    meta=p['provenance']
    parity=read('parity.json')
    assert p['mode']=='local upstream' and p['max_hours']==4
    assert meta['verifier_commit']=='83528b6fd8fe40032b6ff8f5d33c30b8a3db42be'
    assert meta['framework']=='c' and meta['state_file_sha256']==parity['library_sha256']
    assert not meta['kernel_sha256'] and parity['source_sha256']==digest('host.cpp')
    cell=p['instance_id'].split('/')[-1].removesuffix('_P')
    match,=[r for r in parity['results'] if r['cell']==cell]
    assert meta['checkpoint_sha256']==digest(root/'state.dat')==match['packed']
    assert match['checkpoint']==digest('../checks/c-'+cell+'-70219-weights.npz')
    assert set(match['groups'])=={'production_controls','random','smallest_singular'}
    for g in match['groups'].values():
        assert g['batch_order_exact'] and g['phase_mismatches']==0
        assert g['n']>0 and 0<=g['max_relative_log']<1e-6
    canonical=json.dumps(read(p['instance_file']),sort_keys=True,separators=(',',':'),allow_nan=False)
    assert meta['instance_sha256']==hashlib.sha256(canonical.encode()).hexdigest()
    assert p['reference_sha256']==digest(p['reference_file'])
    assert len(set(p['seeds']))==2
    assert read(d/'logpsi.log')['pass']
    s=read(d/'summary.json')
    assert s['passed'] and not s['problems']
    entry=read(d/'entry.json')
    assert entry['verified'] and entry['claim_ready'] and entry['second_sampler']
    cards=[read(d/(k+'.json')) for k in ['first','second']]+[read(root/'warm.json')]
    assert cards[0]['state_hash']==cards[1]['state_hash']==cards[2]['state_hash']
    assert len(entry['measurements'])==2 and entry['instance_id']==p['instance_id']
    for card,row in zip(cards[:2],entry['measurements']):
        for key in ('seed','energy_per_site','sigma_per_site','status','qualified',
                    'n_samples','state_hash','variant','verifier'):
            assert row[key]==card[key],key
    assert [c['seed'] for c in cards[:2]]==p['seeds']
    assert len({c['seed'] for c in cards})==3
    for i,c in enumerate(cards):
        assert c['instance_id']==p['instance_id'] and c['state']==str(root/'state.dat')
        assert c['qualified'] and c['status'] in ('pass','warn')
        assert c['n_steps']*c['n_chains']==c['n_samples']
        assert c['dof']==n and c['n_burn']==4096
        assert c['wall_s']<=3600*p['max_hours']
        assert c['sigma_per_site']>0 and math.isfinite(c['sigma_per_site'])
        assert c['gates'] and all(g['status'] in ('pass','warn') for g in c['gates'])
        assert c['n_samples']==c['budget_samples']==[65536,65536,16384][i]
        assert c['stop']=='budget' and c['n_chains']==[256,1024,16][i]
        assert c['variant']==('first' if i==0 else 'second')
        assert c['repeat_check']['pass'] and c['repeat_check']['n']>0
        assert c['kernel_checks'] and all(g['pass'] and g['n']>0 for g in c['kernel_checks'])
        proposed=4096*n*c['n_chains']*(16 if i==0 else 1)
        actual=c['host_calls']['configurations']
        # A host call is made for every proposal. The total also includes
        # production, local energies and checks, making this a lower-bound test.
        if i==2:
            assert c['research']['checkpoint_sha256']==meta['checkpoint_sha256']
            assert c['research']['state_file_sha256']==meta['state_file_sha256']
            assert c['research']['verifier_commit']=='9d3ac1701450cee06016a8e7cb9c863ca7537dc0'
            assert c['research']['instance_sha256']==meta['instance_sha256']
            assert c['evidence']=='screen' and not c['full_budget']
            assert c['netket']=='3.23.0' and actual>=proposed
        else:
            assert c['netket']==meta['dependencies']['netket']=='3.22.4'
            assert c['verifier']==entry['verifier']=='op-verify 1 (qrec_verify v1.14.3)'
            assert s['warnings'][i]==[g['name'] for g in c['gates'] if g['status']=='warn']
            # Reproduce the documented short warm-up on these archived cards.
            assert 0<actual<proposed
        print(n,i,c['energy_per_site'],c['sigma_per_site'],c['values']['alpha'],
              'total host rows',actual,'full burn alone requires',proposed)
    a,b=cards[:2]
    t=a['sigma_per_site']**2+b['sigma_per_site']**2
    e=(a['energy_per_site']*b['sigma_per_site']**2+b['energy_per_site']*a['sigma_per_site']**2)/t
    se=a['sigma_per_site']*b['sigma_per_site']/math.sqrt(t)
    disagreement=abs(a['energy_per_site']-b['energy_per_site'])/math.sqrt(t)
    for src in s,entry:
        assert abs(src['agreement_sigmas']-disagreement)<1e-12
        assert abs(src['energy_per_site']-e)<1e-12 and abs(src['sigma_per_site']-se)<1e-12
    warm=cards[2]
    print(n,'pair',e,se,'warm check difference, combined SE',
          (e-warm['energy_per_site'])/math.hypot(se,warm['sigma_per_site']))

if __name__=='__main__':
    for n in list(map(int,sys.argv[1:])) or [64,96]:
        assess(n)
