# SPDX-License-Identifier: Apache-2.0
"""Independent card arithmetic for the 21P recheck. Run from research/heg-periodic-fields."""
from pathlib import Path
from math import isclose,hypot,sqrt
from hashlib import sha256
import json
import argparse

OUT=Path('finepairs/data')
OLD=Path('window21/data')
TRIAL='193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125'
STATE='8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'
UP='83528b6fd8fe40032b6ff8f5d33c30b8a3db42be'
TARGET='HEG2D/square_21_P_21_0_30'
PINS={'plain':'248067cfa4da20afa2d92c50c1670c1254aa2b9b','upstream':UP,
      'oldFine':'c33ce403b20e71c6776f03eab727efa4cd9f1f0a','star':UP}
FIRST=dict(plain=9122961,upstream=9122963,oldFine=9122951,star=9122941)

def sha(path):
    return sha256(path.read_bytes()).hexdigest()

def energy(d):
    return [1.e6*d[f+'_per_site'] for f in ('energy','sigma')]

def difference(a,b):
    e,s=a[0]-b[0],hypot(a[1],b[1])
    return dict(delta=e,se=s,z=e/s)

def pair(label,path,seen,pin=None,first=None,wrapper_pin=None):
    pin=pin or PINS[label]
    first=first or FIRST[label]
    def doc(k):
        return json.loads((path/(k+'.json')).read_bytes())
    plan,entry,summary,audit=[doc(k) for k in ('plan','entry','summary','audit')]
    assert entry['instance_id']==TARGET and entry['verified'] and entry['second_sampler']
    assert summary['passed'] and not summary['problems'] and not summary['unreliable_sigma_seeds']
    assert not any(summary['nonfinite_fields_by_sampler'])
    assert summary['mode']==plan['mode']==('local upstream' if label in ('upstream','star') else 'research')
    provenance=plan['provenance']
    assert provenance['verifier_commit']==pin
    assert provenance['state_file_sha256']==STATE and provenance['kernel_sha256'] is None
    assert provenance['checkpoint_sha256']==(sha(OLD/'star.npz') if label=='star' else TRIAL)
    for f,digest in audit['hashes'].items():
        assert sha(path/f)==digest
    assert audit['resourceEnd']['code']==0 and not audit['resourceEnd']['RSSlimitStop']
    if label in ('plain','upstream'):
        for row in (path/'input.sha256').read_text().splitlines():
            h,f=row.split()
            if wrapper_pin and f in ('window21/verify.sh','window21/receipt.py'):
                raw=Path(f).read_bytes()
                assert raw.count(PINS['plain'].encode())==1 and pin==wrapper_pin
                assert sha256(raw.replace(PINS['plain'].encode(),pin.encode())).hexdigest()==h
            else:
                assert (STATE if f=='work/window21/rounds/state.py' else sha(Path(f)))==h
    cards=[]
    bands=[]
    ids=set()
    for i,tag in enumerate(('first','second')):
        c=doc(tag)
        assert all(c[k]==v for k,v in entry['measurements'][i].items())
        assert c['instance_id']==TARGET and 'CPU' in c['device']
        assert c['variant']==tag and c['qualified'] and c['seed']==plan['seeds'][i]==first+i
        assert c['seed'] not in seen
        seen.add(c['seed'])
        assert (c['n_samples'],c['n_steps'],c['n_chains'])==(65536,512,128)
        assert c['n_burn']>=[2000,42000][i]
        ids.add(c['state_hash'])
        e,s=energy(c)
        assert s>0 and isclose(c['energy_total']*1.e6/21,e,abs_tol=1.e-8)
        gates={g['name']:g for g in c['physics_gates']}
        assert len(gates)==9+(label=='plain') and all(g['pass'] for g in gates.values())
        v=c['values']
        obj=dict(seed=c['seed'],energy=[e,s],burn=c['n_burn'],wall=c['wall_s'],
                 variance=c['variance_total']*1.e12/21**2,kineticZ=gates['kinetic_estimators']['value'],
                 maxRhat=max(v['e_rhat'],v['logabs_rhat']),essBulk=v['ess_bulk'],essTail=v['ess_tail'],
                 essPerSecond=v['ess_bulk']/c['wall_s'],alpha=v['alpha'],iat=v['iat'],halvesZ=v['halves_z'],
                 warnings=[g['name'] for g in c['gates'] if g['status']!='pass'])
        if label=='plain':
            assert c['full_budget'] and c['research']==provenance
            assert provenance['speedups']=='off' and 'heg_workers' not in provenance
            assert entry['claim_ready'] and not entry.get('accelerated_pair')
            assert not c.get('heg_kernel') and c.get('heg_workers',1)==1
            assert '--plain' in audit['resourceStart']['argv'] and '--heg-residuals' in audit['resourceStart']['argv']
            crowd=c['heg_crowding']
            assert gates['crowded_starts']['verdict']==crowd['verdict']==summary['crowded_starts'][i]['verdict']
            obj.update(crowding={k:crowd[k] for k in ('verdict','dissolved','chains','wall_s')})
            dg=c['heg_diagnostics']
            obj['kinetic']=dg['kinetic']['comparisons']['recorded_vs_independent']
            assert dg['bands']['test_chains']==dg['bands']['train_chains']==64
            bands.append(dg['bands']['gradients'])
        if label in ('upstream','star'):
            assert 'research' not in c
        cards.append(obj)
    assert len(ids)==1
    (a,s),(b,t)=[c['energy'] for c in cards]
    calc=[(a*t*t+b*s*s)/(s*s+t*t),s*t/hypot(s,t)]
    assert all(isclose(x,y,abs_tol=1.e-9) for x,y in zip(calc,energy(summary)))
    z=abs(a-b)/hypot(s,t)
    assert isclose(z,summary['agreement_sigmas'],abs_tol=1.e-8)
    data=dict(value=calc,mode=summary['mode'],scorer=pin,cards=cards,stateHash=ids.pop(),
              wall=audit['resourceEnd'],agreement=z,warnings=summary['warnings'])
    if bands:
        assert bands[0].keys()==bands[1].keys()
        tests={}
        for k in bands[0]:
            x,y=[[r[k]['test'],r[k]['test_chain_se']] for r in bands]
            tests[k]=dict(first=x,second=y,diff=difference(x,y),
                          independent3=bool(x[0]*y[0]>0 and min(abs(x[0]/x[1]),abs(y[0]/y[1]))>3))
        data['heldOutBands']=tests
    return data

def run(plain):
    assert sha(OLD/'starFine.npz')==TRIAL
    seen=set()
    dirs=dict(star=OLD/'upstreamstar',oldFine=OLD/'pairstarFine',plain=OUT/'plain')
    if not plain:
        dirs['upstream']=OUT/'upstream'
    out={k:pair(k,v,seen) for k,v in dirs.items()}
    for k in out:
        if k in ('upstream','plain'):
            print(k,out[k]['value'],out[k]['warnings'])
    contrasts={}
    for a,b in [('star','upstream'),('oldFine','plain'),('oldFine','upstream'),('plain','upstream')]:
        if b in out:
            z=difference(out[a]['value'],out[b]['value'])
            contrasts[a+'Minus'+b]=z
            print(a,b,z)
    print('consistent held-out bands >3 SE', [k for k,v in out['plain']['heldOutBands'].items() if v['independent3']])
    return dict(pairs=out,contrasts=contrasts)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--plain-only',action='store_true')
    ap.add_argument('--save',action='store_true')
    opt=ap.parse_args()
    ans=run(opt.plain_only)
    if not opt.plain_only:
        target=OUT/'compare.json'
        if opt.save:
            with target.open('x') as f:
                json.dump(ans,f,allow_nan=False,indent=1)
                f.write('\n')
        else:
            assert json.loads(target.read_text())==ans
