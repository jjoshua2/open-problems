"""Verify the archive against published hashes and retain all warnings, without scoring again."""
import base64, hashlib, json, math, sys, zipfile, pathlib
from pathlib import Path

p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='82c434f7cd90306f9470f57f86b70d0c6caecd934aee06fb5a2b2c70bb2be141'
allowed={'logpsi.log','first.log','second.log','first.json','second.json','first.diagnostics.json','second.diagnostics.json','entry.json','plan.json','summary.json','variance-ref96.npz','reference.json'}
with zipfile.ZipFile(p) as z:
    assert set(z.namelist())==allowed
    files={k:z.read(k) for k in allowed}
d={k:json.loads(v) for k,v in files.items() if k.endswith('.json') or k=='logpsi.log'}
a,b=d['first.json'],d['second.json']
entry,plan,summary=d['entry.json'],d['plan.json'],d['summary.json']
assert plan['seeds']==[8909601,8909602]
assert d['logpsi.log']['pass']
assert d['reference.json']['checkpoint']==hashlib.sha256(Path('variance96.dat').read_bytes()).hexdigest()
assert summary['mode']=='research' and summary['passed'] and not summary['problems']
assert summary['unreliable_sigma_seeds']==entry['unreliable_sigma_seeds']
assert not any(summary['nonfinite_fields_by_sampler']) and not summary['burn_cap_seeds']
assert a['state_hash']==b['state_hash']
reports=[]
for i,(c,kind) in enumerate([(a,'first'),(b,'second')]):
    diag=d[kind+'.diagnostics.json']
    assert c['qualified'] and c['seed']==plan['seeds'][i] and c['variant']==diag['variant']==kind
    assert c['n_samples']==65536 and c['n_burn']==4112 and not diag['aborted'] and diag['status']=='finished'
    prov=c['research']
    assert prov['verifier_commit']=='986670bb285847f33a3fe917b9f64bea7a374723'
    assert prov['checkpoint_sha256']==hashlib.sha256(Path('variance96.dat').read_bytes()).hexdigest()
    assert prov['spin_guide_sha256']==hashlib.sha256(Path('96.npz').read_bytes()).hexdigest()
    assert prov['instance_sha256']==entry['research']['instance_sha256']
    assert plan['reference_sha256']==hashlib.sha256(files['variance-ref96.npz']).hexdigest()
    t=diag['tail_stability']
    reports.append(dict(seed=c['seed'],variant=kind,wall=c['wall_s'],variance_per_site=c['variance_total']/(16*96),energy=c['energy_per_site'],sigma=c['sigma_per_site'],
        warnings=[g for g in c['gates'] if g['status']!='pass'],advisories=c['spin_advisories'],tail_flags=t['warnings'],
        concentration=t['concentration'],guided_replays=c['guided_burn']['replays'],final_error=c['guided_burn']['max_final_error'],
        physical_changes_min=c['guided_burn']['min_physical_changes'],energy_rhat=c['values']['e_rhat'],logabs_rhat=c['values']['logabs_rhat']))
w=[x['sigma_per_site']**-2 for x in (a,b)]
e=sum(x['energy_per_site']*t for x,t in zip((a,b),w))/sum(w)
s=1/math.sqrt(sum(w))
assert abs(e-entry['energy_per_site'])<1e-12 and abs(s-entry['sigma_per_site'])<1e-12
obj=dict(caution='Check warnings and the unreliability flag before using nominal uncertainties.',reports=reports,
         nominal_energy=e,nominal_sigma=s,nominal_shift_from_queue=e+.49718378,summary=summary)
files['audit.json']=json.dumps(obj,indent=1).encode()
for name,data in sorted(files.items()):
    print('CHECK',name,hashlib.sha256(data).hexdigest())
    if name.endswith('.log') or name in ('audit.json','variance-ref96.npz','reference.json'):
        text=base64.b64encode(data).decode()
        for k in range(0,len(text),3000):print('PUBLIC',name,k,text[k:k+3000])
text=base64.b64encode(p.read_bytes()).decode()
for i in range(0,len(text),3000):print('ZIP96',i,text[i:i+3000])
