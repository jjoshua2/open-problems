"""Select exact certified gains over the prior shell-smear lower."""
import json
from fractions import Fraction as Q
from pathlib import Path
m=json.load(open('metadata.json'));md={r['instance_id']:r for r in m['instances']}
prior={d['id']:d for d in json.load(open('prior.json'))['certificates']}
diagnostics={};results={};cases=[]
for f in ['pilot.log','screen.log','transfer.log']:
    for l in open(f):
        if not l.startswith('{'):continue
        d=json.loads(l)
        key=(d['N'],d['Nup'],d['stretch'],d['split'])
        if d.get('diagnostics'):
            diagnostics[key]=d
            if key not in cases:cases.append(key)
            continue
        if d['id'] not in results or (Q(d['lower_rational']),d['lower_endpoint'])>(Q(results[d['id']]['lower_rational']),results[d['id']]['lower_endpoint']):
            results[d['id']]=d
Path('cases.json').write_text(json.dumps(cases,indent=2)+'\n')
accepted=[];excluded=[]
for id,r in sorted(md.items(),key=lambda x:(x[1]['lattice'],x[1]['n_sites'],Q(str(x[1]['params']['rs'])))):
    assert r['model']=='HEG2D' and r['boundary']=='P' and r['params']['twist']=='Gamma'
    if r['lattice']=='triangular':
        assert id not in results
        excluded.append({'instance_id':id,'reason':'triangular not screened by square CAR; prior smear remains'})
        continue
    assert r['lattice']=='square' and id in results
    d=results[id].copy();old=Q(prior[id]['lower_rational'])
    assert Q(d['prior_smear_lower_rational'])==old
    assert Q(d['rs'])==Q(str(r['params']['rs'])) and d['N']==r['n_sites']
    assert d['Nup']==r['params']['N_up'] and d['Ndn']==r['params']['N_dn']
    floor=Q(d['lower_rational'])
    if floor<=old:
        excluded.append({'instance_id':id,'reason':'CAR not stronger than prior exact shell-smear lower','best_result':d});continue
    diag=diagnostics[(d['N'],d['Nup'],d['stretch'],d['split'])]
    assert diag['row_norm_upper']<1
    d['lower_total_Ha_rational']=str(floor*d['N'])
    d['gain_over_prior_exact']=str(floor-old)
    d['official_metadata_blob_sha']=r['sha']
    d['official_best_listed_VMC_Ha_per_e']=min(r['vmc'])/r['n_sites'] if r['vmc'] else None
    d['finite_norm_and_tail']=diag
    accepted.append(d)
out={'metadata_commit':m['commit'],'rules_blob_sha':m['rules_blob_sha'],'unit':'Hartree/electron','count':len(accepted),'cases':len(cases),'certificates':accepted,'excluded_official':excluded}
Path('registry.json').write_text(json.dumps(out,indent=2)+'\n')
table=['# Dimension-specific finite 2D square CAR lower bounds','',f'{len(accepted)} official exact floors strengthen the independent prior shell-smear lower. Units Hartree/electron (total rational in registry.json). Listed VMC is a stochastic reference estimate, not a certified upper.','', '| Instance | Exact lower rational | Lower Ha/e | Prior shell-smear lower | Strict gain | Listed best VMC |','|---|---:|---:|---:|---:|---:|']
for d in accepted:
    v=d['official_best_listed_VMC_Ha_per_e'];vs=f'{v:.6f}' if v is not None else 'n/a'
    table.append(f"| {d['id']} | {d['lower_rational']} | {float(Q(d['lower_rational'])):.6f} | {float(Q(d['prior_smear_lower_rational'])):.6f} | {float(Q(d['gain_over_prior_exact'])):.6f} | {vs} |")
table+=['','## Official rows retaining prior shell-smear floor','']+[f"- {d['instance_id']}: {d['reason']}" for d in excluded]
Path('TABLE.md').write_text('\n'.join(table)+'\n')
print(len(accepted),'stronger floors; official excluded',len(excluded),'; unique cases',len(cases))
