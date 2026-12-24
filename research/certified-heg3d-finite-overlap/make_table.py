"""Filter independently replayed certificate log by pinned official instance metadata."""
import json
from fractions import Fraction as Q
from pathlib import Path
m=json.load(open('metadata.json')); md={r['instance_id']:r for r in m['instances']}
diagnostics={}; results={}
for l in open('run.log'):
    if not l.startswith('{'):continue
    d=json.loads(l)
    if d.get('diagnostics'):
        diagnostics[d['N']]=d;continue
    results[d['id']]=d
accepted=[];excluded=[]
for id,r in sorted(md.items(),key=lambda x:(x[1]['n_sites'],Q(str(x[1]['params']['rs'])))):
    assert r['model']=='HEG3D' and r['lattice']=='sc' and r['boundary']=='P'
    assert r['params']['twist']=='Gamma' and r['params']['N_up']==r['params']['N_dn']==r['n_sites']//2
    if id not in results:
        excluded.append({'instance_id':id,'reason':'not screened'});continue
    d=results[id].copy()
    assert Q(d['rs'])==Q(str(r['params']['rs'])) and d['N']==r['n_sites']
    floor=Q(d['lower_rational'])
    if floor<=Q.from_float(d['kinetic_electrostatic_comparison_upper']):
        excluded.append({'instance_id':id,'reason':'not stronger than elementary finite lower','result':d});continue
    assert diagnostics[d['N']]['row_norm_upper']<1
    d['lower_total_Ha_rational']=str(floor*d['N'])
    d['official_metadata_blob_sha']=r['sha']
    d['official_best_listed_VMC_Ha_per_e']=min(r['vmc'])/r['n_sites'] if r['vmc'] else None
    d['finite_norm_and_tail']=diagnostics[d['N']]
    accepted.append(d)
out={'metadata_commit':m['commit'],'rules_blob_sha':m['rules_blob_sha'],'unit':'Hartree/electron','count':len(accepted),'certificates':accepted,'excluded_official':excluded,'excluded_unlisted':sorted(set(results)-set(md))}
Path('registry.json').write_text(json.dumps(out,indent=2)+'\n')
table=['# Finite HEG3D certified lower bounds','',f'{len(accepted)} useful official rows. Values are Hartree/electron (total rational in registry.json). Elementary lower is not an official leaderboard row; listed VMC is a stochastic reference estimate, not a certified upper.','', '| Instance | Exact lower rational | Lower Ha/e | Elementary finite lower (approx.) | Lower-bound gain > | Listed best VMC |','|---|---:|---:|---:|---:|---:|']
for d in accepted:
    v=d['official_best_listed_VMC_Ha_per_e']
    table.append(f"| {d['id']} | {d['lower_rational']} | {float(Q(d['lower_rational'])):.5f} | {d['kinetic_electrostatic_comparison_upper']:.6f} | {d['improvement_lower']:.6f} | {v:.6f} |" if v is not None else f"| {d['id']} | {d['lower_rational']} | {float(Q(d['lower_rational'])):.5f} | {d['kinetic_electrostatic_comparison_upper']:.6f} | {d['improvement_lower']:.6f} | n/a |")
table+=['','## Official rows screened but excluded','']+[f"- {d['instance_id']}: {d['reason']}" for d in excluded]
Path('TABLE.md').write_text('\n'.join(table)+'\n')
print(len(accepted),'accepted; official excluded',len(excluded),'; unlisted excluded',len(out['excluded_unlisted']))
